#!/usr/bin/env python3
"""STARMAP Gi/Gi* scoring, LOWESS size fit, and mutation-density normalization.

Run each subcommand with --help for its original flags. For a full dataset:

1. Run score --write-gene-list, then score --task-index for each scoring chunk.
   Enable output.emit_legacy_scores_csv in the scoring parameter YAML.
2. Run fit --fit (or --reproduce). Point the fit config to the scoring label
   directory and frozen gene list.
3. Point the normalization config to the fit's protein_size_adjustments.csv
   and the mutation-counts CSV. Optionally supply lowess_size_curve.csv.
   Run normalize --prepare, each --task-index, then --collect for that label.

Use the existing YAML configuration files and set their paths for each stage.
Existing scoring and normalization manifests pin script hashes. Finish any
in-progress labels with their original scripts, or start new labels here.
"""
from __future__ import annotations

from collections import Counter
from importlib.metadata import version as pkg_version
from pathlib import Path
import argparse
import ast
import glob
import json
import os
import re
import tempfile
import time
import traceback
import warnings

import numpy as np
import pandas as pd
import yaml


# Gi/Gi* scoring

SCORING_VERSION = "1.0.0"
NMF_SUFFIX = "_nmfinfo_final.csv"
CCLE_COLS = ("gene", "position", "Tumor_Sample_Barcode")
FLAT_COLS = ("res", "x_axis", "y_axis", "clust")
SCORING_REQUIRED_KEYS = ("gistar_nmf_dir", "gistar_ccle_csv", "gistar_out_dir", "runs_dir")
COORD_ATOL = 1e-9


class VerifyError(RuntimeError):
    pass


# --------------------------------------------------------------------------- config
def load_scoring_yaml(path: Path, what: str) -> dict:
    if not path.is_file():
        raise FileNotFoundError(f"{what} not found: {path}")
    d = yaml.safe_load(path.read_text())
    if not isinstance(d, dict):
        raise ValueError(f"{what} is not a mapping: {path}")
    return d


def parse_star(value):
    """true / false / a positive number. Anything else, VERIFY included, is refused."""
    if isinstance(value, bool):
        return value
    if isinstance(value, str):
        v = value.strip().lower()
        if v in ("true", "false"):
            return v == "true"
        try:
            value = float(v)
        except ValueError:
            raise ValueError(f"statistic.star is {value!r}; set true, false or a positive "
                             f"self-weight in gistar.yaml (or pass --star)") from None
    if isinstance(value, (int, float)) and np.isfinite(value) and value > 0:
        return float(value)
    raise ValueError(f"statistic.star must be true, false or a positive number; got {value!r}")


def resolve_params(params: dict, star_override, label_override) -> dict:
    st = params.get("statistic") or {}
    out = params.get("output") or {}
    rt = params.get("roundtrip") or {}
    star = parse_star(star_override if star_override is not None else st.get("star"))
    transform = str(st.get("transform", "")).strip()
    if transform.lower() not in ("r", "b"):
        raise ValueError(f"statistic.transform must be R or B; got {transform!r}")
    mode = rt.get("mode", "fast")
    if mode != "fast":
        raise ValueError(f"roundtrip.mode {mode!r} is not implemented; use 'fast' (and --verify "
                         f"for the strict comparison)")
    emit = out.get("emit_legacy_scores_csv")
    if not isinstance(emit, bool):
        raise ValueError("output.emit_legacy_scores_csv must be true or false")
    label = label_override or out.get("label")
    if not label:
        label = "star_" + (str(star).lower() if isinstance(star, bool) else f"{star:g}")
    if any(c in label for c in "/\\") or label.startswith("."):
        raise ValueError(f"label must be a plain folder name; got {label!r}")
    return {"star": star, "transform": transform, "island_weight": st.get("island_weight", 0),
            "emit_legacy_scores_csv": emit,
            "parquet_compression": str(out.get("parquet_compression", "zstd")),
            "roundtrip_mode": mode, "label": label}


def write_scoring_text(path: Path, text: str) -> None:
    tmp = path.with_name(path.name + f".tmp{os.getpid()}")
    tmp.write_text(text)
    os.replace(tmp, path)


def shard(gene: str) -> str:
    return gene[0].upper()


# --------------------------------------------------------------------------- gene list
def write_gene_list(nmf_dir: Path, out_path: Path, overwrite: bool, rr) -> None:
    from starmap.run_report import sha256_file

    if out_path.exists() and not overwrite:
        raise FileExistsError(f"{out_path} exists; pass --overwrite to rebuild it")
    rows, seen = [], {}
    for sub in sorted(p for p in nmf_dir.iterdir() if p.is_dir() and not p.name.startswith(".")):
        for f in sorted(sub.glob("*" + NMF_SUFFIX)):
            if f.name.startswith(".") or not f.is_file():
                continue
            gene = f.name[: -len(NMF_SUFFIX)]
            if gene in seen:
                raise ValueError(f"gene {gene} appears twice: {seen[gene]} and {f}")
            seen[gene] = f
            rows.append((gene, str(f.relative_to(nmf_dir)), sha256_file(f), f.stat().st_size))
    if not rows:
        raise FileNotFoundError(f"no *{NMF_SUFFIX} under {nmf_dir}/<letter>/")
    gl = pd.DataFrame(rows, columns=["gene", "nmf_relpath", "sha256", "bytes"])
    gl = gl.sort_values("gene", kind="mergesort").reset_index(drop=True)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    write_scoring_text(out_path, gl.to_csv(sep="\t", index=False))
    misplaced = int(sum(shard(g) != Path(p).parts[0] for g, p in zip(gl.gene, gl.nmf_relpath)))
    rr.add_output(out_path, data=gl, description="frozen gene list with stage-1 file hashes")
    rr.add_metrics({"genes": len(gl), "genes_mixed_case": int((gl.gene != gl.gene.str.upper()).sum()),
                    "files_in_unexpected_letter_folder": misplaced,
                    "zero_byte_files": int((gl.bytes == 0).sum())})
    print(f"wrote {out_path}: {len(gl)} genes")


def load_scoring_gene_list(path: Path) -> pd.DataFrame:
    if not path.is_file():
        raise FileNotFoundError(f"{path} not found; run --write-gene-list first")
    gl = pd.read_csv(path, sep="\t", dtype={"gene": str, "nmf_relpath": str, "sha256": str})
    missing = {"gene", "nmf_relpath", "sha256"} - set(gl.columns)
    if missing:
        raise ValueError(f"{path} lacks columns {sorted(missing)}")
    if gl.gene.duplicated().any():
        raise ValueError(f"{path} has duplicate genes")
    return gl


# --------------------------------------------------------------------------- label manifest
def check_label_manifest(label_dir: Path, content: dict) -> str:
    """Create the label manifest, or require the existing one to match exactly."""
    label_dir.mkdir(parents=True, exist_ok=True)
    path = label_dir / "label_manifest.json"
    text = json.dumps(content, indent=2, sort_keys=True)
    if not path.exists():
        tmp = label_dir / f".label_manifest.tmp{os.getpid()}"
        tmp.write_text(text)
        try:
            os.link(tmp, path)
            return "created"
        except FileExistsError:
            pass
        finally:
            tmp.unlink(missing_ok=True)
    existing = json.loads(path.read_text())
    if existing != content:
        diff = sorted(k for k in set(existing) | set(content) if existing.get(k) != content.get(k))
        raise ValueError(f"{path} differs from this run in {diff}. Outputs under one label must "
                         f"come from one configuration; use a new --label.")
    return "matched"


# --------------------------------------------------------------------------- per gene
def read_flatmap(path: Path) -> pd.DataFrame:
    flat = pd.read_csv(path).reset_index()                       # as gistar.py
    missing = [c for c in FLAT_COLS if c not in flat.columns]
    if missing:
        raise ValueError(f"{path}: missing columns {missing}")
    if flat.empty:
        raise ValueError(f"{path}: no rows")
    res = pd.to_numeric(flat["res"], errors="raise")
    if not np.all(np.isfinite(res)) or not np.all(res % 1 == 0):
        raise ValueError(f"{path}: non-integer res values")
    flat["res"] = res.astype(int)
    if flat["res"].duplicated().any():
        raise ValueError(f"{path}: duplicate res values")
    return flat


def write_points_geojson(flat: pd.DataFrame, path: Path, values: np.ndarray | None = None) -> None:
    """gistar.py turn_to_map: one Point per flatmap row, in row order; res rides along as
    the order assertion. values (n_res x k) become properties gsea0..gsea{k-1}."""
    from shapely.geometry import Point, mapping

    feats = []
    for i, (x, y, r) in enumerate(zip(flat["x_axis"], flat["y_axis"], flat["res"])):
        props = {}
        if values is not None:
            props = {f"gsea{j}": float(values[i, j]) for j in range(values.shape[1])}
        props["res"] = int(r)
        feats.append({"type": "Feature", "geometry": mapping(Point(x, y)), "properties": props})
    with open(path, "w") as fh:
        json.dump({"type": "FeatureCollection", "features": feats}, fh)


def read_back(path: Path, flat: pd.DataFrame) -> gpd.GeoDataFrame:
    import geopandas as gpd

    gdf = gpd.read_file(path)
    if len(gdf) != len(flat):
        raise AssertionError(f"GeoJSON round trip changed row count: {len(flat)} -> {len(gdf)}")
    if not np.array_equal(gdf["res"].astype(int).to_numpy(), flat["res"].to_numpy()):
        raise AssertionError("GeoJSON round trip reordered features; positional assignment unsafe")
    if not (np.allclose(gdf.geometry.x.to_numpy(), flat["x_axis"].to_numpy(), atol=COORD_ATOL, rtol=0)
            and np.allclose(gdf.geometry.y.to_numpy(), flat["y_axis"].to_numpy(), atol=COORD_ATOL, rtol=0)):
        raise AssertionError("GeoJSON round trip changed coordinates")
    return gdf


def gi_columns(V: np.ndarray, w, star, transform: str, counts: Counter, fresh_from=None) -> np.ndarray:

    from esda.getisord import G_Local
    from libpysal.weights import Queen

    Z = np.empty_like(V, dtype="float64")
    for j in range(V.shape[1]):
        wj = Queen.from_dataframe(fresh_from, use_index=False) if fresh_from is not None else w
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            g = G_Local(V[:, j], wj, transform=transform, permutations=0, star=star, n_jobs=1)
        for c in caught:
            counts[c.category.__name__] += 1
        Z[:, j] = g.Zs
    return Z


def score_gene(gene: str, nmf_path: Path, ccle: pd.DataFrame, readout: pd.DataFrame,
               p: dict, verify: bool, tmpdir: Path) -> dict:
    from libpysal.weights import Queen

    t0 = time.perf_counter()
    rec = {"gene": gene, "status": "", "ccle_match": "", "n_res": 0, "n_records": 0,
           "n_records_bad_position": 0, "trns_scored": 0, "trns_skipped": 0, "skipped": {},
           "k_max": 0, "z_nan": 0, "z_inf": 0, "gisum_nan": 0, "gisum_inf": 0,
           "warnings": {}, "verify_checked": 0, "seconds": 0.0, "detail": ""}

    rows = ccle[ccle["gene"] == gene]
    rec["ccle_match"] = "exact"
    if rows.empty:
        rows = ccle[ccle["gene_uc"] == gene.upper()]
        spellings = sorted(rows["gene"].unique())
        if len(spellings) > 1:
            rec.update(status="ccle_gene_ambiguous", ccle_match="ambiguous",
                       detail=";".join(spellings))
            return rec
        rec["ccle_match"] = "case_insensitive" if len(spellings) == 1 else "none"
    if rows.empty:
        rec["status"] = "no_mutation_records"
        return rec
    rec["n_records"] = len(rows)

    flat = read_flatmap(nmf_path)
    n_res = len(flat)
    rec["n_res"] = n_res
    row_of = {int(r): i for i, r in enumerate(flat["res"])}

    pos = pd.to_numeric(rows["position"], errors="coerce").to_numpy(dtype="float64")
    good = np.isfinite(pos) & (np.mod(pos, 1) == 0)
    rec["n_records_bad_position"] = int((~good).sum())
    rowidx = np.array([row_of.get(int(p_), -1) if ok else -1 for p_, ok in zip(pos, good)])
    on_structure = rowidx >= 0

    vals = readout.reindex(rows["barcode_norm"]).to_numpy(dtype="float64")   # records x TRNs
    trns = list(readout.columns)

    geo = tmpdir / f"{gene}.geojson"
    write_points_geojson(flat, geo)
    gdf = read_back(geo, flat)
    w = Queen.from_dataframe(gdf, use_index=False)
    clust = flat["clust"].to_numpy()

    wcount: Counter = Counter()
    parts, legacy = [], []
    for t, trn in enumerate(trns):
        v = vals[:, t]
        has = ~np.isnan(v) & (v != 0)
        if not has.any():
            rec["skipped"][trn] = "no_readout_for_gene"
            continue
        keep = has & on_structure
        if not keep.any():
            rec["skipped"][trn] = "no_readout_on_structure"
            continue

        kr = rowidx[keep]
        kv = v[keep]
        col = pd.Series(kr).groupby(kr).cumcount().to_numpy()
        k = int(col.max()) + 1
        V = np.zeros((n_res, k), dtype="float64")
        V[kr, col] = kv
        n_obs = np.bincount(kr, minlength=n_res)

        Z = gi_columns(V, w, p["star"], p["transform"], wcount)
        gisum = pd.DataFrame(Z).sum(axis=1, min_count=1).to_numpy()

        if verify:
            sgeo = tmpdir / f"{gene}__{t}.geojson"
            write_points_geojson(flat, sgeo, V)
            sg = read_back(sgeo, flat)
            Vb = sg[[f"gsea{j}" for j in range(k)]].to_numpy(dtype="float64")
            if not np.array_equal(Vb, V):
                raise VerifyError(f"{gene}/{trn}: values changed in the GeoJSON round trip")
            Zs = gi_columns(Vb, None, p["star"], p["transform"], Counter(), fresh_from=sg)
            if not np.array_equal(Zs, Z, equal_nan=True):
                d = np.nanmax(np.abs(Zs - Z))
                raise VerifyError(f"{gene}/{trn}: strict z-scores differ from fast (max |diff| {d})")
            sgeo.unlink()
            rec["verify_checked"] += 1


        cl = pd.DataFrame({"clust": clust, "Gi_sum": gisum})
        scores = cl.groupby("clust")["Gi_sum"].mean().tolist()
        counts = cl.groupby("clust")["Gi_sum"].apply(lambda x: (x > 0).sum()).tolist()
        legacy.append({"scores": scores, "counts": counts, "gene": gene, "trn": trn,
                       "pathway_file": f"{trn}_GSEA.csv"})
        parts.append(pd.DataFrame({"trn": trn, "res": flat["res"].to_numpy(), "clust": clust,
                                   "gi_sum": gisum, "n_obs": n_obs, "n_cols": k}))
        rec["k_max"] = max(rec["k_max"], k)
        rec["z_nan"] += int(np.isnan(Z).sum())
        rec["z_inf"] += int(np.isinf(Z).sum())
        rec["gisum_nan"] += int(np.isnan(gisum).sum())
        rec["gisum_inf"] += int(np.isinf(gisum).sum())
    geo.unlink(missing_ok=True)

    rec["trns_scored"] = len(parts)
    rec["trns_skipped"] = len(rec["skipped"])
    rec["warnings"] = dict(wcount)
    rec["status"] = "done" if parts else "no_trn_scored"
    rec["_parts"], rec["_legacy"] = parts, legacy
    rec["seconds"] = round(time.perf_counter() - t0, 3)
    return rec


def write_gene_outputs(rec: dict, label_dir: Path, p: dict) -> list:

    gene, written = rec["gene"], []
    res_dir = label_dir / "residue" / shard(gene)
    res_dir.mkdir(parents=True, exist_ok=True)
    df = pd.concat(rec["_parts"], ignore_index=True)
    df.insert(0, "gene", gene)
    df = df.astype({"res": "int32", "clust": "int32", "n_obs": "int16", "n_cols": "int16"})
    df = df.sort_values(["trn", "res"], kind="mergesort").reset_index(drop=True)
    out = res_dir / f"{gene}.parquet"
    tmp = res_dir / f".{gene}.parquet.tmp{os.getpid()}"
    df.to_parquet(tmp, index=False, compression=p["parquet_compression"])
    os.replace(tmp, out)
    written.append(out)
    if p["emit_legacy_scores_csv"]:
        sc_dir = label_dir / "scores" / shard(gene)
        sc_dir.mkdir(parents=True, exist_ok=True)
        out2 = sc_dir / f"{gene}_scores_all_trns.csv"
        tmp2 = sc_dir / f".{gene}_scores_all_trns.csv.tmp{os.getpid()}"
        pd.DataFrame(rec["_legacy"], columns=["scores", "counts", "gene", "trn", "pathway_file"]
                     ).to_csv(tmp2, index=False)
        os.replace(tmp2, out2)
        written.append(out2)
    return written


def scoring_outputs_exist(gene: str, label_dir: Path, p: dict) -> bool:
    ok = (label_dir / "residue" / shard(gene) / f"{gene}.parquet").is_file()
    if p["emit_legacy_scores_csv"]:
        ok = ok and (label_dir / "scores" / shard(gene) / f"{gene}_scores_all_trns.csv").is_file()
    return ok


def read_status(path: Path) -> dict:
    done = {}
    if path.is_file():
        for line in path.read_text().splitlines():
            if line.strip():
                r = json.loads(line)
                done[r["gene"]] = r
    return done


# --------------------------------------------------------------------------- main
def configure_score_parser(ap: argparse.ArgumentParser) -> None:
    ap.add_argument("--config", required=True, type=Path, help="shared/config/paths.yaml")
    ap.add_argument("--params", required=True, type=Path, help="shared/config/gistar.yaml")
    mode = ap.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write-gene-list", action="store_true",
                      help="freeze <gistar_out_dir>/gene_list.tsv from gistar_nmf_dir")
    mode.add_argument("--task-index", type=int, help="score chunk i of the gene list")
    mode.add_argument("--gene", action="append", help="score this gene (repeatable)")
    ap.add_argument("--chunk-size", type=int, help="genes per chunk (with --task-index)")
    ap.add_argument("--genes-file", type=Path, default=None,
                    help="optional list (one gene per line) to chunk instead of gene_list.tsv; "
                         "every gene must be in gene_list.tsv")
    ap.add_argument("--star", default=None, help="override statistic.star (true, false, number)")
    ap.add_argument("--label", default=None, help="override output.label")
    ap.add_argument("--verify", action="store_true",
                    help="also run the strict path and require identical values and z-scores")
    ap.add_argument("--overwrite", action="store_true",
                    help="recompute genes with outputs; with --write-gene-list, rebuild the list")


def run_scoring(args: argparse.Namespace) -> None:
    from starmap.run_report import RunReport, sha256_file


    cfg = load_scoring_yaml(args.config, "config")
    missing = [k for k in SCORING_REQUIRED_KEYS if not cfg.get(k)]
    if missing:
        raise KeyError(f"config {args.config} lacks required keys: {missing}")
    nmf_dir, ccle_csv = Path(cfg["gistar_nmf_dir"]), Path(cfg["gistar_ccle_csv"])
    out_root = Path(cfg["gistar_out_dir"])
    gene_list_path = out_root / "gene_list.tsv"
    run_name = ("gistar_gene_list" if args.write_gene_list else
                f"gistar_fixed_chunk{args.task_index:05d}" if args.task_index is not None else
                "gistar_fixed_genes")

    with RunReport(project="shared", run_name=run_name, params=args, seed=None,
                   runs_dir=cfg["runs_dir"], snapshot_files=[args.config, args.params],
                   description="gistar v2 rerun: corrected Gi/Gi*") as rr:
        if not nmf_dir.is_dir():
            raise NotADirectoryError(f"gistar_nmf_dir is not a directory: {nmf_dir}")

        if args.write_gene_list:
            write_gene_list(nmf_dir, gene_list_path, args.overwrite, rr)
            return

        p = resolve_params(load_scoring_yaml(args.params, "params"), args.star, args.label)
        rr.set_params({"resolved": p})
        gl = load_scoring_gene_list(gene_list_path)
        rr.add_input(gene_list_path, data=gl, description="frozen gene list")

        # genes for this run
        if args.task_index is not None:
            if not args.chunk_size or args.chunk_size < 1:
                raise ValueError("--task-index needs --chunk-size >= 1")
            if args.task_index < 0:
                raise ValueError("--task-index must be >= 0")
            if args.genes_file:
                pool = [g.strip() for g in args.genes_file.read_text().splitlines() if g.strip()]
                rr.add_input(args.genes_file, n_rows=len(pool), description="gene subset to chunk")
            else:
                pool = gl.gene.tolist()
            lo = args.task_index * args.chunk_size
            if lo >= len(pool):
                raise IndexError(f"task {args.task_index} x chunk {args.chunk_size} is past the "
                                 f"end of the list ({len(pool)} genes)")
            genes = pool[lo: lo + args.chunk_size]
        else:
            if args.genes_file or args.chunk_size:
                raise ValueError("--genes-file and --chunk-size go with --task-index")
            genes = list(dict.fromkeys(args.gene))
        unknown = sorted(set(genes) - set(gl.gene))
        if unknown:
            raise KeyError(f"not in gene_list.tsv (spelling must match the stage-1 file name): "
                           f"{unknown[:10]}")
        meta = gl.set_index("gene").loc[genes]

        # shared inputs
        mat_path = out_root / "readout_matrix.parquet"
        exc_path = out_root / "readout_excluded.parquet"
        for f in (mat_path, exc_path, ccle_csv):
            if not f.is_file():
                raise FileNotFoundError(f"input not found: {f}")
        readout = pd.read_parquet(mat_path)
        readout.index = readout.index.astype(str).str.strip()
        if readout.index.duplicated().any() or readout.empty:
            raise ValueError(f"{mat_path}: empty or duplicate cell lines")
        # gistar.py loops over sorted(glob("*_GSEA.csv")): order TRNs by their file name
        readout = readout[sorted(readout.columns, key=lambda t: f"{t}_GSEA.csv")]
        rr.add_input(mat_path, data=readout, description="cell-line x TRN readout")
        excluded = pd.read_parquet(exc_path)
        rr.add_input(exc_path, data=excluded, description="TRNs not scored")
        ccle = pd.read_csv(ccle_csv, dtype={"Tumor_Sample_Barcode": "string"})
        missing = [c for c in CCLE_COLS if c not in ccle.columns]
        if missing:
            raise ValueError(f"{ccle_csv}: missing columns {missing}")
        rr.add_input(ccle_csv, data=ccle, description="CCLE mutation positions")
        barcode_dtype = str(ccle["Tumor_Sample_Barcode"].dtype)
        ccle = ccle.dropna(subset=["gene", "Tumor_Sample_Barcode"]).copy()
        ccle["gene"] = ccle["gene"].astype(str)
        ccle["gene_uc"] = ccle["gene"].str.upper()
        ccle["barcode_norm"] = ccle["Tumor_Sample_Barcode"].str.strip()

        manifest = {
            "label": p["label"], "script": Path(__file__).name, "script_version": SCORING_VERSION,
            "script_sha256": sha256_file(__file__), "params": p,
            "readout_matrix_sha256": sha256_file(mat_path), "gene_list_sha256": sha256_file(gene_list_path),
            "ccle_sha256": sha256_file(ccle_csv), "nmf_dir": str(nmf_dir),
            "nmf_dir_resolved": str(nmf_dir.resolve()),
        }
        label_dir = out_root / p["label"]
        state = check_label_manifest(label_dir, manifest)
        rr.add_note(f"label {p['label']}: manifest {state}; star={p['star']!r} "
                    f"transform={p['transform']}; ccle barcode dtype as read: {barcode_dtype}")

        if args.task_index is not None:
            book = label_dir / "chunks" / f"chunk-{args.task_index:05d}"
            if (book / "done.json").is_file() and not args.overwrite:
                rr.add_note(f"{book}/done.json exists; nothing to do")
                rr.add_metrics({"genes_in_chunk": len(genes), "chunk_already_done": True})
                return
        else:
            book = Path(rr.run_dir)
        book.mkdir(parents=True, exist_ok=True)
        status_path = book / "genes.jsonl"
        if args.overwrite and status_path.exists():
            status_path.unlink()
        prior = read_status(status_path)

        totals, skip_reasons, warn_tot, errors = Counter(), Counter(), Counter(), []
        seconds = []
        with tempfile.TemporaryDirectory(prefix="gistar_") as td:
            for gene in genes:
                nmf_path = nmf_dir / meta.at[gene, "nmf_relpath"]
                if (not args.overwrite and gene in prior and prior[gene]["status"] != "error"
                        and (prior[gene]["status"] != "done" or scoring_outputs_exist(gene, label_dir, p))):
                    totals["skipped_existing"] += 1
                    continue
                if args.task_index is None and not args.overwrite and scoring_outputs_exist(gene, label_dir, p):
                    totals["skipped_existing"] += 1                 # --gene mode never overwrites
                    rr.add_note(f"{gene}: outputs exist under {p['label']}; not recomputed "
                                f"(pass --overwrite to replace)")
                    continue
                try:
                    if sha256_file(nmf_path) != meta.at[gene, "sha256"]:
                        raise ValueError(f"{nmf_path} changed since gene_list.tsv was written")
                    rec = score_gene(gene, nmf_path, ccle, readout, p, args.verify, Path(td))
                    if rec["status"] == "done":
                        write_gene_outputs(rec, label_dir, p)
                except Exception as exc:
                    if isinstance(exc, VerifyError):
                        raise
                    rec = {"gene": gene, "status": "error",
                           "detail": f"{type(exc).__name__}: {exc}",
                           "traceback": traceback.format_exc()[-2000:]}
                    errors.append(gene)
                rec.pop("_parts", None)
                rec.pop("_legacy", None)
                rec["nmf_sha256"] = meta.at[gene, "sha256"]
                with open(status_path, "a") as fh:
                    fh.write(json.dumps(rec) + "\n")
                    fh.flush()
                    os.fsync(fh.fileno())
                totals[rec["status"]] += 1
                totals["trns_scored"] += rec.get("trns_scored", 0)
                totals["ccle_" + rec.get("ccle_match", "none")] += 1
                totals["verify_checked"] += rec.get("verify_checked", 0)
                for k in ("z_nan", "z_inf", "gisum_nan", "gisum_inf"):
                    totals[k] += rec.get(k, 0)
                totals["k_max"] = max(totals["k_max"], rec.get("k_max", 0))
                skip_reasons.update(rec.get("skipped", {}).values())
                warn_tot.update(rec.get("warnings", {}))
                if rec.get("seconds"):
                    seconds.append(rec["seconds"])

        allrec = read_status(status_path)
        cols = ["gene", "status", "ccle_match", "n_res", "n_records", "n_records_bad_position",
                "trns_scored", "trns_skipped", "k_max", "z_nan", "z_inf", "gisum_nan",
                "gisum_inf", "verify_checked", "seconds", "nmf_sha256", "detail"]
        tab = pd.DataFrame([{c: r.get(c, "") for c in cols} for r in allrec.values()], columns=cols)
        write_scoring_text(book / "genes.tsv", tab.to_csv(sep="\t", index=False))
        rr.add_output(book / "genes.tsv", data=tab, description="per-gene status")
        rr.add_output(status_path, description="per-gene status lines (JSON), skipped TRNs with reasons")

        rr.add_metrics({
            "genes_requested": len(genes),
            "genes_done": totals["done"],
            "genes_skipped_existing": totals["skipped_existing"],
            "genes_no_mutation_records": totals["no_mutation_records"],
            "genes_no_trn_scored": totals["no_trn_scored"],
            "genes_ccle_ambiguous": totals["ccle_gene_ambiguous"],
            "genes_error": totals["error"],
            "ccle_match_exact": totals["ccle_exact"],
            "ccle_match_case_insensitive": totals["ccle_case_insensitive"],
            "trns_usable_global": int(readout.shape[1]),
            "trns_scored": totals["trns_scored"],
            "trns_skipped_by_reason": dict(skip_reasons),
            "k_max": totals["k_max"],
            "z_nan": totals["z_nan"], "z_inf": totals["z_inf"],
            "gisum_nan": totals["gisum_nan"], "gisum_inf": totals["gisum_inf"],
            "warnings_by_category": dict(warn_tot),
            "seconds_per_gene_mean": round(float(np.mean(seconds)), 3) if seconds else None,
            "seconds_per_gene_max": round(float(np.max(seconds)), 3) if seconds else None,
            "verify": bool(args.verify),
            "verify_gene_trns_identical": totals["verify_checked"],
        })
        if errors:
            raise RuntimeError(f"{len(errors)} gene(s) failed: {errors[:10]}; details in {status_path}")
        if args.task_index is not None:
            write_scoring_text(book / "done.json", json.dumps({
                "chunk": args.task_index, "chunk_size": args.chunk_size, "genes": genes,
                "script_version": SCORING_VERSION, "label": p["label"],
                "finished": time.strftime("%Y-%m-%dT%H:%M:%S%z")}, indent=2))
            rr.add_output(book / "done.json", description="chunk completion marker")


# LOWESS size adjustment

LOWESS_VERSION = "1.0.0"
LOWESS_FRAC = 0.25            # her constant
LOWESS_IT = 3                 # her constant
REQUIRED = ("runs_dir", "fit_source_label_dir", "fit_gene_list", "fit_nmf_dir", "fit_out_dir",
            "fit_frac", "fit_it", "write_protected_roots")
REQUIRED_REPRO = ("fit_reference_csv", "fit_reference_curve_csv", "fit_reproduce_tol")
OUT_FILES = ("protein_size_adjustments.csv", "lowess_size_curve.csv", "protein_list.txt",
             "fit_manifest.json", "reproduction_per_gene.tsv", "reproduction_summary.json",
             "reproduction_summary.md")
FIT_COLUMNS = ["gene", "protein_length", "max_gi", "score_file", "log_length", "expected_gi",
               "size_adjusted_max_gi"]


# --------------------------------------------------------------------------- config, safety
def load_config(path: Path, reproduce: bool) -> dict:
    if not path.is_file():
        raise FileNotFoundError(f"config not found: {path}")
    cfg = yaml.safe_load(path.read_text())
    if not isinstance(cfg, dict):
        raise ValueError(f"config is not a mapping: {path}")
    need = REQUIRED + (REQUIRED_REPRO if reproduce else ())
    missing = [k for k in need if cfg.get(k) in (None, "")]
    if missing:
        raise KeyError(f"config {path} lacks required keys: {missing}")
    if float(cfg["fit_frac"]) != LOWESS_FRAC or int(cfg["fit_it"]) != LOWESS_IT:
        raise ValueError(f"fit_frac and fit_it must be her constants {LOWESS_FRAC} and {LOWESS_IT}")
    if not isinstance(cfg["write_protected_roots"], list):
        raise ValueError("write_protected_roots must be a list")
    if reproduce:
        tol = cfg["fit_reproduce_tol"]
        if isinstance(tol, bool) or not isinstance(tol, (int, float)) or not 0 < float(tol) < 1e-6:
            raise ValueError("fit_reproduce_tol must be a number in (0, 1e-6)")
    return cfg


# --------------------------------------------------------------------------- kriti's helpers (ported)
def get_gene(path):
    name = Path(path).name
    for suffix in ("_scores_all_trns.csv", "_scores.csv"):
        if name.endswith(suffix):
            return name[:-len(suffix)]
    return None


def get_score_columns(df):
    return [c for c in df.columns if c in ("score", "scores") or re.fullmatch(r"score_\d+", c)]


def parse_scores(value):
    if isinstance(value, (list, tuple, np.ndarray)):
        values = value
    elif pd.isna(value):
        return []
    elif isinstance(value, str):
        value = value.strip()
        if value.startswith("["):
            try:
                values = ast.literal_eval(value)
            except (ValueError, SyntaxError):
                return []
        else:
            values = [value]
    else:
        values = [value]
    if not isinstance(values, (list, tuple, np.ndarray)):
        values = [values]
    result = []
    for v in values:
        try:
            number = float(v)
            result.append(number if np.isfinite(number) else np.nan)
        except (TypeError, ValueError):
            result.append(np.nan)
    return result


def get_max_score(df):
    maximum = -np.inf
    for col in get_score_columns(df):
        for value in df[col]:
            finite = [v for v in parse_scores(value) if np.isfinite(v)]
            if finite:
                maximum = max(maximum, max(finite))
    if not np.isfinite(maximum):
        return np.nan
    return maximum


# --------------------------------------------------------------------------- inputs
def load_fit_gene_list(path: Path) -> pd.DataFrame:
    if not path.is_file():
        raise FileNotFoundError(f"gene list not found: {path}")
    gl = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    if not {"gene", "nmf_relpath", "sha256"}.issubset(gl.columns) or gl.empty:
        raise ValueError(f"{path}: needs gene, nmf_relpath, sha256 and rows")
    if gl["gene"].duplicated().any():
        raise ValueError(f"{path}: duplicate genes")
    return gl.set_index("gene")


def protein_length(path: Path):
    df = pd.read_csv(path, usecols=["res"])
    residues = pd.to_numeric(df["res"], errors="coerce").dropna()
    return int(residues.nunique()) if not residues.empty else None


def read_done_genes(label_dir: Path) -> tuple[set, int]:
    files = sorted((label_dir / "chunks").glob("chunk-*/genes.jsonl"))
    if not files:
        raise FileNotFoundError(f"no chunk status files under {label_dir / 'chunks'}")
    status = {}
    for f in files:
        for line in f.read_text().splitlines():
            if line.strip():
                r = json.loads(line)
                status[r["gene"]] = r.get("status", "")
    return {g for g, s in status.items() if s == "done"}, len(status)


# --------------------------------------------------------------------------- fit
def fit(cfg: dict, rr) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    from starmap.run_report import sha256_file
    from scipy.stats import spearmanr
    from statsmodels.nonparametric.smoothers_lowess import lowess

    label_dir = Path(cfg["fit_source_label_dir"])
    scores_dir = label_dir / "scores"
    nmf_dir = Path(cfg["fit_nmf_dir"])
    if not scores_dir.is_dir():
        raise NotADirectoryError(f"no scores folder: {scores_dir}")
    if not (label_dir / "label_manifest.json").is_file():
        raise FileNotFoundError(f"source label manifest not found under {label_dir}")
    gl = load_fit_gene_list(Path(cfg["fit_gene_list"]))
    rr.add_input(Path(cfg["fit_gene_list"]), data=gl.reset_index(), description="gene list with flatmap hashes")
    rr.add_input(label_dir / "label_manifest.json", description="source Gi* label manifest")

    paths = sorted(glob.glob(os.path.join(str(scores_dir), "**", "*.csv"), recursive=True))
    files = [p for p in paths if get_gene(p) is not None]
    if not files:
        raise FileNotFoundError(f"no score files under {scores_dir}")
    done, n_status = read_done_genes(label_dir)

    records, no_length, no_finite, not_in_gene_list, length_cache = [], [], [], [], {}
    t0 = time.perf_counter()
    for i, path in enumerate(files, 1):
        gene = get_gene(path)
        if gene not in gl.index:
            not_in_gene_list.append(gene)
            continue
        if gene not in length_cache:
            fpath = nmf_dir / gl.at[gene, "nmf_relpath"]
            if sha256_file(fpath) != gl.at[gene, "sha256"]:
                raise ValueError(f"{fpath} does not match its sha256 in the gene list")
            length_cache[gene] = protein_length(fpath)
        L = length_cache[gene]
        if L is None:
            no_length.append(gene)
            continue
        maximum = get_max_score(pd.read_csv(path))
        if np.isfinite(maximum):
            records.append({"gene": gene, "protein_length": L, "max_gi": maximum, "score_file": path})
        else:
            no_finite.append(gene)
        if i % 2000 == 0:
            print(f"[fit_lowess_size] scores {i}/{len(files)} ({time.perf_counter() - t0:.0f} s)", flush=True)

    summary = pd.DataFrame(records, columns=["gene", "protein_length", "max_gi", "score_file"])
    if summary.empty:
        raise RuntimeError("no usable score files")
    n_dup = int(summary["gene"].duplicated().sum())
    summary = summary.drop_duplicates("gene")
    summary = summary[summary["protein_length"] > 0].copy()
    summary["log_length"] = np.log10(summary["protein_length"])

    curve = lowess(summary["max_gi"], summary["log_length"], frac=LOWESS_FRAC, it=LOWESS_IT,
                   return_sorted=True)
    curve_df = (pd.DataFrame(curve, columns=["log_length", "expected_gi"])
                .groupby("log_length", as_index=False).mean().sort_values("log_length"))
    summary["expected_gi"] = np.interp(summary["log_length"], curve_df["log_length"], curve_df["expected_gi"])
    summary["size_adjusted_max_gi"] = summary["max_gi"] - summary["expected_gi"]
    summary = summary[FIT_COLUMNS]

    rho_before, _ = spearmanr(summary["protein_length"], summary["max_gi"])
    rho_after, _ = spearmanr(summary["protein_length"], summary["size_adjusted_max_gi"])
    fit_genes = set(summary["gene"])
    info = {
        "score_files": len(files), "genes_with_status": n_status, "genes_done": len(done),
        "fit_proteins": int(len(summary)), "duplicate_gene_files": n_dup,
        "skipped_no_length": len(no_length), "skipped_no_finite_max": len(no_finite),
        "skipped_not_in_gene_list": len(not_in_gene_list),
        "done_not_in_fit": len(done - fit_genes), "fit_not_done": len(fit_genes - done),
        "curve_rows": int(len(curve_df)),
        "expected_gi_min": float(summary["expected_gi"].min()),
        "expected_gi_max": float(summary["expected_gi"].max()),
        "expected_gi_nonpositive": int((summary["expected_gi"] <= 0).sum()),
        "rho_length_vs_max_gi": float(rho_before), "rho_length_vs_size_adjusted": float(rho_after),
        "seconds": round(time.perf_counter() - t0, 1),
        "examples": {"no_finite_max": no_finite[:10], "no_length": no_length[:10],
                     "done_not_in_fit": sorted(done - fit_genes)[:10],
                     "fit_not_done": sorted(fit_genes - done)[:10]},
    }
    return summary, curve_df, info


# --------------------------------------------------------------------------- reproduction gate
def reproduce(summary: pd.DataFrame, curve_df: pd.DataFrame, cfg: dict, rr) -> tuple[bool, dict, pd.DataFrame]:
    from starmap.run_report import sha256_file

    tol = float(cfg["fit_reproduce_tol"])
    ref_path, refc_path = Path(cfg["fit_reference_csv"]), Path(cfg["fit_reference_curve_csv"])
    ref = pd.read_csv(ref_path, dtype={"gene": str, "score_file": str}, keep_default_na=False,
                      na_values=[""], float_precision="round_trip")
    refc = pd.read_csv(refc_path, float_precision="round_trip")
    rr.add_input(ref_path, data=ref, description="reference fit (Kriti, frozen)")
    rr.add_input(refc_path, data=refc, description="reference curve (Kriti, frozen)")
    if list(ref.columns) != FIT_COLUMNS:
        raise ValueError(f"{ref_path}: columns {list(ref.columns)}, expected {FIT_COLUMNS}")
    ours = summary.set_index("gene")
    theirs = ref.set_index("gene")
    only_ours, only_ref = sorted(set(ours.index) - set(theirs.index)), sorted(set(theirs.index) - set(ours.index))
    common = [g for g in summary["gene"] if g in theirs.index]
    per = pd.DataFrame({"gene": common})
    checks = {}
    for c in ("max_gi", "log_length", "expected_gi", "size_adjusted_max_gi"):
        d = np.abs(ours.loc[common, c].to_numpy(dtype="float64") - theirs.loc[common, c].to_numpy(dtype="float64"))
        per[f"{c}_abs_diff"] = d
        checks[f"{c}_max_abs_diff"] = float(d.max()) if d.size else 0.0
        checks[f"{c}_bitwise_equal"] = int((d == 0).sum())
    len_diff = int((ours.loc[common, "protein_length"].to_numpy() != theirs.loc[common, "protein_length"].to_numpy()).sum())
    per["protein_length_equal"] = ours.loc[common, "protein_length"].to_numpy() == theirs.loc[common, "protein_length"].to_numpy()
    path_diff = int((ours.loc[common, "score_file"].to_numpy() != theirs.loc[common, "score_file"].to_numpy()).sum())
    same_order = summary["gene"].tolist() == ref["gene"].tolist()
    curve_rows_equal = len(curve_df) == len(refc)
    if curve_rows_equal:
        cl = float(np.max(np.abs(curve_df["log_length"].to_numpy() - refc["log_length"].to_numpy())))
        ce = float(np.max(np.abs(curve_df["expected_gi"].to_numpy() - refc["expected_gi"].to_numpy())))
    else:
        cl = ce = float("inf")
    gate = {
        "same_gene_set": not only_ours and not only_ref,
        "protein_length_equal": len_diff == 0,
        "max_gi_within_tol": checks["max_gi_max_abs_diff"] <= tol,
        "log_length_within_tol": checks["log_length_max_abs_diff"] <= tol,
        "expected_gi_within_tol": checks["expected_gi_max_abs_diff"] <= tol,
        "size_adjusted_within_tol": checks["size_adjusted_max_gi_max_abs_diff"] <= tol,
        "curve_rows_equal": curve_rows_equal,
        "curve_log_length_within_tol": cl <= tol,
        "curve_expected_gi_within_tol": ce <= tol,
    }
    summ = {"tolerance": tol, "gate": gate, "PASS": all(gate.values()),
            "genes_ours": int(len(ours)), "genes_reference": int(len(theirs)),
            "only_ours": only_ours[:20], "n_only_ours": len(only_ours),
            "only_reference": only_ref[:20], "n_only_reference": len(only_ref),
            "protein_length_mismatches": len_diff, **checks,
            "curve_rows_ours": int(len(curve_df)), "curve_rows_reference": int(len(refc)),
            "curve_log_length_max_abs_diff": cl, "curve_expected_gi_max_abs_diff": ce,
            "reported_score_file_paths_differ": path_diff, "reported_same_row_order": same_order,
            "reference_sha256": sha256_file(ref_path), "reference_curve_sha256": sha256_file(refc_path)}
    return summ["PASS"], summ, per


# --------------------------------------------------------------------------- main
def configure_fit_parser(ap: argparse.ArgumentParser) -> None:
    ap.add_argument("--config", required=True, type=Path, help="step config (the last --config wins)")
    mode = ap.add_mutually_exclusive_group(required=True)
    mode.add_argument("--fit", action="store_true", help="fit and write the fit files")
    mode.add_argument("--reproduce", action="store_true", help="fit, then compare with the reference (gate)")


def run_lowess(args: argparse.Namespace) -> None:
    from starmap.run_report import RunReport, sha256_file

    cfg = load_config(args.config, args.reproduce)
    out = Path(cfg["fit_out_dir"])
    label_dir = Path(cfg["fit_source_label_dir"])
    protected = list(cfg["write_protected_roots"]) + [str(label_dir.parent), cfg["fit_nmf_dir"],
                                                      str(Path(cfg["fit_gene_list"]).parent)]
    if args.reproduce:
        protected += [str(Path(cfg["fit_reference_csv"]).parent), str(Path(cfg["fit_reference_curve_csv"]).parent)]
    assert_not_protected(out, protected)
    existing = [n for n in OUT_FILES if (out / n).exists()]
    if existing:
        raise FileExistsError(f"{out} already holds {existing}; the LOWESS fit never overwrites")

    mode_name = "reproduce" if args.reproduce else "fit"
    with RunReport(project="shared", run_name=f"lowess_fit_{mode_name}", params=args, seed=None,
                   runs_dir=cfg["runs_dir"], snapshot_files=[args.config],
                   description=f"LOWESS size fit ({mode_name}) on {label_dir.name}, port of Kriti's --mode fit") as rr:
        summary, curve_df, info = fit(cfg, rr)
        out.mkdir(parents=True, exist_ok=True)
        fit_path, curve_path = out / "protein_size_adjustments.csv", out / "lowess_size_curve.csv"
        summary.to_csv(fit_path, index=False)
        curve_df.to_csv(curve_path, index=False)
        (out / "protein_list.txt").write_text("".join(g + "\n" for g in sorted(summary["gene"].unique())))
        back = pd.read_csv(fit_path, dtype={"gene": str, "score_file": str}, keep_default_na=False,
                           na_values=[""], float_precision="round_trip")
        if back["gene"].tolist() != summary["gene"].tolist() or \
                not np.array_equal(back["expected_gi"].to_numpy(), summary["expected_gi"].to_numpy()):
            raise AssertionError(f"read-back of {fit_path} differs from the fit in memory")
        versions = {p: pkg_version(p) for p in ("statsmodels", "numpy", "pandas", "scipy")}
        manifest = {"script": Path(__file__).name, "version": LOWESS_VERSION, "mode": mode_name,
                    "source_label_dir": str(label_dir), "source_label": label_dir.name,
                    "source_label_manifest_sha256": sha256_file(label_dir / "label_manifest.json"),
                    "gene_list_sha256": sha256_file(Path(cfg["fit_gene_list"])),
                    "nmf_dir": str(cfg["fit_nmf_dir"]), "frac": LOWESS_FRAC, "it": LOWESS_IT,
                    "rule": "max over every finite cluster score of every TRN row (Kriti's get_max_score)",
                    "packages": versions, "script_sha256": sha256_file(Path(__file__)),
                    "fit_sha256": sha256_file(fit_path), "curve_sha256": sha256_file(curve_path),
                    "created": time.strftime("%Y-%m-%dT%H:%M:%S%z"), **{k: v for k, v in info.items() if k != "examples"}}
        (out / "fit_manifest.json").write_text(json.dumps(manifest, indent=2))
        rr.add_output(fit_path, data=summary, description="per-protein fit (her layout)")
        rr.add_output(curve_path, data=curve_df, description="LOWESS curve (her layout)")
        rr.add_output(out / "fit_manifest.json", description="inputs, versions, counts")
        rr.add_metrics({k: v for k, v in info.items() if k != "examples"})
        rr.add_metrics({f"pkg_{k}": v for k, v in versions.items()})
        rr.add_note(f"examples: {json.dumps(info['examples'])}")
        print(json.dumps({k: v for k, v in info.items()}, indent=1, default=str), flush=True)

        if args.reproduce:
            ok, summ, per = reproduce(summary, curve_df, cfg, rr)
            per.to_csv(out / "reproduction_per_gene.tsv", sep="\t", index=False)
            (out / "reproduction_summary.json").write_text(json.dumps(summ, indent=2, default=str))
            (out / "reproduction_summary.md").write_text(
                f"# LOWESS fit reproduction ({Path(__file__).name} fit {LOWESS_VERSION}): {'PASS' if ok else 'FAIL'}\n\n"
                f"```\n{json.dumps(summ, indent=1, default=str)}\n```\n")
            rr.add_output(out / "reproduction_per_gene.tsv", data=per, description="per-gene differences")
            rr.add_output(out / "reproduction_summary.md", description="gate result to paste")
            rr.add_metrics({"reproduce_PASS": ok, **{f"gate_{k}": v for k, v in summ["gate"].items()},
                            "max_gi_max_abs_diff": summ["max_gi_max_abs_diff"],
                            "expected_gi_max_abs_diff": summ["expected_gi_max_abs_diff"],
                            "curve_expected_gi_max_abs_diff": summ["curve_expected_gi_max_abs_diff"]})
            print((out / "reproduction_summary.md").read_text(), flush=True)
            if not ok:
                raise RuntimeError(f"reproduction gate FAILED: {[k for k, v in summ['gate'].items() if not v]}; "
                                   f"stop (D9). Details in {out / 'reproduction_summary.md'}")


# Size and mutation-density normalization

NORMALIZATION_VERSION = "1.1.0"

NORMALIZATION_REQUIRED_KEYS = ("gistar_out_dir", "gistar_norm_size_adjustments_csv",
                 "gistar_norm_mutation_counts_csv", "gistar_norm_out_dir", "runs_dir",
                 "write_protected_roots")
SCORE_COLS = ("scores", "counts", "gene", "trn", "pathway_file")      # gistar_fixed.py legacy CSV
RESIDUE_COLS = ("gene", "trn", "res", "clust", "gi_sum", "n_obs", "n_cols")
FORMULA = "final = raw * ((unique_protein_changes / protein_length) / expected_gi)"
CLUSTER_ATOL = 1e-10      # cluster score vs mean residue gi_sum (summation order differs)
FIT_CHECK_TOL = 1e-9      # fit file internal consistency (log_length, curve interpolation)
FIT_MAX_TOL = 1e-12       # recomputed max vs the fit's max_gi (recorded, not enforced)
LABEL_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.\-]*$")
NUM_RE = re.compile(r"^[+-]?(\d+(\.\d*)?|\.\d+)([eE][+-]?\d+)?$")
NONFINITE_TOKENS = {"nan", "inf", "-inf"}

NEW_RESIDUE_COLS = ("gi_sum_mutation_density_normalized", "protein_length",
                    "expected_max_gi_for_size", "unique_protein_changes", "mutation_density",
                    "size_density_multiplier")
NEW_SCORE_COLS = ("scores_mutation_density_normalized", "mutation_density_score_max",
                  "protein_length", "expected_max_gi_for_size", "unique_protein_changes",
                  "mutation_density", "size_density_multiplier")


class ProteinCheckError(RuntimeError):
    pass


# --------------------------------------------------------------------------- small helpers
def load_normalization_yaml(path: Path) -> dict:
    if not path.is_file():
        raise FileNotFoundError(f"config not found: {path}")
    data = yaml.safe_load(path.read_text())
    if not isinstance(data, dict):
        raise ValueError(f"{path}: expected a mapping at the top level")
    return data


def atomic_write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.tmp{os.getpid()}")
    tmp.write_text(text)
    os.replace(tmp, path)


def atomic_to_csv(df: pd.DataFrame, path: Path, **kw) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.tmp{os.getpid()}")
    df.to_csv(tmp, index=False, **kw)
    os.replace(tmp, path)


def atomic_to_parquet(df: pd.DataFrame, path: Path, compression: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.tmp{os.getpid()}")
    df.to_parquet(tmp, index=False, compression=compression)
    os.replace(tmp, path)


def real(p) -> str:
    return os.path.realpath(str(p))


def assert_not_protected(target: Path, protected: list) -> None:
    """Refuse to write at or below any protected root (infrastructure.md rule 9)."""
    t = real(target)
    for root in protected:
        r = real(root)
        if t == r or t.startswith(r.rstrip(os.sep) + os.sep):
            raise PermissionError(f"refusing to write under protected root {root}: {target}")


def parse_score_list(text: str) -> np.ndarray:
    """Parse one cluster-score cell written by gistar_fixed.py (str(list) of floats).
    Accepts nan, inf, -inf, which ast.literal_eval rejects."""
    t = text.strip()
    if len(t) < 2 or t[0] != "[" or t[-1] != "]":
        raise ValueError(f"not a list literal: {text[:80]!r}")
    inner = t[1:-1].strip()
    if not inner:
        return np.empty(0, dtype="float64")
    vals = []
    for tok in inner.split(","):
        tok = tok.strip()
        if tok not in NONFINITE_TOKENS and not NUM_RE.match(tok):
            raise ValueError(f"unexpected token {tok!r} in {text[:80]!r}")
        vals.append(float(tok))
    return np.asarray(vals, dtype="float64")


def finite_max(a: np.ndarray) -> float:
    f = a[np.isfinite(a)]
    return float(f.max()) if f.size else float("nan")


# --------------------------------------------------------------------------- inputs
def read_gene_list(path: Path) -> pd.DataFrame:
    if not path.is_file():
        raise FileNotFoundError(f"gene list not found: {path}")
    gl = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    if "gene" not in gl.columns or gl.empty:
        raise ValueError(f"{path}: no 'gene' column or empty")
    if gl["gene"].duplicated().any():
        raise ValueError(f"{path}: duplicate genes")
    return gl


def read_source_status(src: Path) -> tuple[dict, int, int]:
    """gene -> final status line (last line wins within a file, as gistar_fixed.py reads it).
    A gene in two chunk files is an error."""
    files = sorted((src / "chunks").glob("chunk-*/genes.jsonl"))
    if not files:
        raise FileNotFoundError(f"no chunk status files under {src / 'chunks'}")
    status, where = {}, {}
    for f in files:
        local = {}
        for line in f.read_text().splitlines():
            if line.strip():
                r = json.loads(line)
                local[r["gene"]] = r
        for g, r in local.items():
            if g in where:
                raise ValueError(f"gene {g} has status lines in {where[g]} and {f}")
            where[g] = f
            status[g] = r
    n_done_json = len(list((src / "chunks").glob("chunk-*/done.json")))
    return status, len(files), n_done_json


def read_fit(path: Path) -> pd.DataFrame:
    """Kriti's protein_size_adjustments.csv. Parsed with pandas' default float converter,
    as her final step read it."""
    if not path.is_file():
        raise FileNotFoundError(f"LOWESS fit file not found: {path}")
    fit = pd.read_csv(path, dtype={"gene": str}, keep_default_na=False, na_values=[""])
    need = {"gene", "protein_length", "expected_gi"}
    if not need.issubset(fit.columns):
        raise ValueError(f"{path}: missing columns {sorted(need - set(fit.columns))}")
    if fit.empty:
        raise ValueError(f"{path}: empty")
    if fit["gene"].duplicated().any():
        dup = fit.loc[fit["gene"].duplicated(), "gene"].tolist()[:10]
        raise ValueError(f"{path}: duplicate genes {dup}")
    for c in ("protein_length", "expected_gi", "log_length", "max_gi"):
        if c in fit.columns:
            fit[c] = pd.to_numeric(fit[c], errors="coerce")
    return fit.set_index("gene")


def read_counts(path: Path) -> pd.DataFrame:
    if not path.is_file():
        raise FileNotFoundError(f"mutation-count file not found: {path}")
    mc = pd.read_csv(path, dtype={"gene": str}, keep_default_na=False, na_values=[""])
    need = {"gene", "unique_protein_changes"}
    if not need.issubset(mc.columns):
        raise ValueError(f"{path}: missing columns {sorted(need - set(mc.columns))}")
    if mc.empty:
        raise ValueError(f"{path}: empty")
    if mc["gene"].duplicated().any():
        dup = mc.loc[mc["gene"].duplicated(), "gene"].tolist()[:10]
        raise ValueError(f"{path}: duplicate genes {dup}")
    mc["unique_protein_changes"] = pd.to_numeric(mc["unique_protein_changes"], errors="coerce")
    return mc.set_index("gene")


def check_fit_consistency(fit: pd.DataFrame, curve_path) -> dict:
    out = {}
    ok = np.isfinite(fit["protein_length"]) & (fit["protein_length"] > 0)
    if "log_length" in fit.columns:
        d = np.abs(fit.loc[ok, "log_length"] - np.log10(fit.loc[ok, "protein_length"]))
        out["fit_log_length_max_abs_diff"] = float(d.max()) if len(d) else 0.0
        if out["fit_log_length_max_abs_diff"] > FIT_CHECK_TOL:
            raise ValueError("fit file: log_length != log10(protein_length) "
                             f"(max |diff| {out['fit_log_length_max_abs_diff']})")
    if curve_path is not None:
        curve = pd.read_csv(curve_path)
        if not {"log_length", "expected_gi"}.issubset(curve.columns) or curve.empty:
            raise ValueError(f"{curve_path}: needs log_length and expected_gi, not empty")
        curve = curve.sort_values("log_length")
        interp = np.interp(np.log10(fit.loc[ok, "protein_length"].to_numpy(dtype="float64")),
                           curve["log_length"].to_numpy(dtype="float64"),
                           curve["expected_gi"].to_numpy(dtype="float64"))
        d = np.abs(interp - fit.loc[ok, "expected_gi"].to_numpy(dtype="float64"))
        out["fit_curve_interp_max_abs_diff"] = float(np.nanmax(d)) if d.size else 0.0
        if out["fit_curve_interp_max_abs_diff"] > FIT_CHECK_TOL:
            raise ValueError("fit file: expected_gi is not np.interp of the curve file at "
                             f"log10(protein_length) (max |diff| "
                             f"{out['fit_curve_interp_max_abs_diff']})")
    return out


def build_protein_table(gl: pd.DataFrame, status: dict, fit: pd.DataFrame,
                        mc: pd.DataFrame, n_tasks: int) -> pd.DataFrame:
    """One row per gene of gene_list.tsv. Factors are computed here and only here."""
    counts_uc = {}
    for g in mc.index:
        counts_uc.setdefault(g.upper(), []).append(g)
    rows = []
    for gene in gl["gene"]:
        st = status.get(gene, {}).get("status", "")
        r = {"gene": gene, "gistar_status": st, "in_fit": gene in fit.index,
             "in_counts": gene in mc.index, "counts_other_case": "",
             "protein_length": np.nan, "expected_gi": np.nan, "fit_max_gi": np.nan,
             "unique_protein_changes": np.nan, "mutation_density": np.nan,
             "size_density_multiplier": np.nan, "include": False, "drop_reason": "",
             "zero_density": False, "task": -1}
        if r["in_fit"]:
            r["protein_length"] = float(fit.at[gene, "protein_length"])
            r["expected_gi"] = float(fit.at[gene, "expected_gi"])
            if "max_gi" in fit.columns:
                r["fit_max_gi"] = float(fit.at[gene, "max_gi"])
        if r["in_counts"]:
            r["unique_protein_changes"] = float(mc.at[gene, "unique_protein_changes"])
        else:
            others = [g for g in counts_uc.get(gene.upper(), []) if g != gene]
            r["counts_other_case"] = ";".join(others)

        L, E, U = r["protein_length"], r["expected_gi"], r["unique_protein_changes"]
        if st != "done":
            r["drop_reason"] = f"gistar_status:{st or 'missing'}"
        elif not r["in_fit"]:
            r["drop_reason"] = "not_in_lowess_fit"
        elif not r["in_counts"]:
            r["drop_reason"] = ("no_mutation_counts_case_mismatch" if r["counts_other_case"]
                                else "no_mutation_counts")
        elif not (np.isfinite(L) and L > 0 and float(L).is_integer()
                  and np.isfinite(E) and E > 0 and np.isfinite(U) and U >= 0):
            r["drop_reason"] = "invalid_factors"
        else:
            r["include"] = True
            r["mutation_density"] = U / L
            r["size_density_multiplier"] = r["mutation_density"] / E
            r["zero_density"] = bool(U == 0)
        rows.append(r)
    tab = pd.DataFrame(rows)
    inc = sorted(tab.loc[tab["include"], "gene"].tolist())
    task_of = {g: i % n_tasks for i, g in enumerate(inc)}
    tab["task"] = tab["gene"].map(task_of).fillna(-1).astype("int64")
    return tab


# --------------------------------------------------------------------------- one protein
def normalize_protein(gene: str, factors: dict, src: Path, out: Path, compression: str) -> dict:
    t0 = time.perf_counter()
    L = factors["protein_length"]
    E = factors["expected_gi"]
    U = factors["unique_protein_changes"]
    density = U / L
    mult = density / E
    rec = {"gene": gene, "status": "", "multiplier": mult}

    sc_path = src / "scores" / shard(gene) / f"{gene}_scores_all_trns.csv"
    rs_path = src / "residue" / shard(gene) / f"{gene}.parquet"
    for p in (sc_path, rs_path):
        if not p.is_file():
            raise FileNotFoundError(f"source file missing: {p}")

    # ---- cluster-level CSV, every source column kept as text
    sc = pd.read_csv(sc_path, dtype=str, keep_default_na=False)
    miss = [c for c in SCORE_COLS if c not in sc.columns]
    if miss:
        raise ProteinCheckError(f"{sc_path}: missing columns {miss}")
    if sc.empty:
        raise ProteinCheckError(f"{sc_path}: empty")
    if not (sc["gene"] == gene).all():
        raise ProteinCheckError(f"{sc_path}: gene column names another gene")
    if sc["trn"].duplicated().any():
        raise ProteinCheckError(f"{sc_path}: duplicate TRN rows")
    raw_lists = [parse_score_list(s) for s in sc["scores"]]

    # ---- residue parquet
    rs = pd.read_parquet(rs_path)
    miss = [c for c in RESIDUE_COLS if c not in rs.columns]
    if miss:
        raise ProteinCheckError(f"{rs_path}: missing columns {miss}")
    if rs.empty:
        raise ProteinCheckError(f"{rs_path}: empty")
    clash = [c for c in NEW_RESIDUE_COLS if c in rs.columns]
    if clash:
        raise ProteinCheckError(f"{rs_path}: already has output columns {clash}")
    if not (rs["gene"].astype(str) == gene).all():
        raise ProteinCheckError(f"{rs_path}: gene column names another gene")
    n_res = int(rs["res"].nunique())
    if n_res != int(L):
        raise ProteinCheckError(f"length mismatch: parquet has {n_res} residues, "
                                f"fit protein_length is {int(L)}")
    if set(rs["trn"].astype(str)) != set(sc["trn"]):
        raise ProteinCheckError("TRN sets differ between the score CSV and the residue parquet")

    # every cluster score == mean residue gi_sum of that (TRN, cluster), clusters sorted
    gi = pd.to_numeric(rs["gi_sum"], errors="raise").astype("float64")
    means = (pd.DataFrame({"trn": rs["trn"].astype(str), "clust": rs["clust"], "gi": gi})
             .groupby(["trn", "clust"], sort=True)["gi"].mean())
    worst = 0.0
    for trn, arr in zip(sc["trn"], raw_lists):
        m = means.loc[trn].to_numpy(dtype="float64")
        if m.shape != arr.shape:
            raise ProteinCheckError(f"{trn}: {arr.size} cluster scores, {m.size} clusters in parquet")
        if not np.array_equal(np.isnan(m), np.isnan(arr)):
            raise ProteinCheckError(f"{trn}: NaN positions differ between CSV and parquet")
        both = np.isfinite(m) & np.isfinite(arr)
        if both.any():
            worst = max(worst, float(np.max(np.abs(m[both] - arr[both]))))
    if worst > CLUSTER_ATOL:
        raise ProteinCheckError(f"cluster scores differ from mean residue gi_sum "
                                f"(max |diff| {worst})")

    # ---- max Gi*, recomputed two ways (Kriti's rule skips rows holding nan or inf)
    allfinite = [a for a in raw_lists if np.isfinite(a).all()]
    max_kriti = max((float(a.max()) for a in allfinite if a.size), default=float("nan"))
    rec["max_gi_kriti_rule"] = max_kriti
    rec["max_gi_all_finite"] = finite_max(np.concatenate(raw_lists)) if raw_lists else float("nan")
    rec["n_draws_kriti_rule"] = int(sum(a.size for a in allfinite))
    rec["n_cluster_scores"] = int(sum(a.size for a in raw_lists))
    rec["n_cluster_scores_finite"] = int(sum(np.isfinite(a).sum() for a in raw_lists))
    rec["n_trn_rows"] = int(len(sc))
    rec["n_trn_rows_nonfinite"] = int(len(raw_lists) - len(allfinite))
    fmax = factors.get("fit_max_gi", float("nan"))
    rec["fit_max_gi"] = fmax
    rec["fit_max_abs_diff"] = (abs(max_kriti - fmax) if np.isfinite(fmax) and np.isfinite(max_kriti)
                               else float("nan"))
    rec["cluster_check_max_abs_diff"] = worst

    # ---- normalize
    new_lists, new_max = [], []
    for a in raw_lists:
        b = a * mult
        new_lists.append(repr(b.tolist()))
        new_max.append(finite_max(b))
    sc_out = sc.copy()
    sc_out["scores_mutation_density_normalized"] = new_lists
    sc_out["mutation_density_score_max"] = new_max
    sc_out["protein_length"] = int(L)
    sc_out["expected_max_gi_for_size"] = E
    sc_out["unique_protein_changes"] = U
    sc_out["mutation_density"] = density
    sc_out["size_density_multiplier"] = mult

    rs_out = rs.copy()
    rs_out["gi_sum_mutation_density_normalized"] = gi.to_numpy() * mult
    rs_out["protein_length"] = np.int64(int(L))
    rs_out["expected_max_gi_for_size"] = E
    rs_out["unique_protein_changes"] = U
    rs_out["mutation_density"] = density
    rs_out["size_density_multiplier"] = mult

    atomic_to_parquet(rs_out, out / "residue" / shard(gene) / f"{gene}.parquet", compression)
    atomic_to_csv(sc_out, out / "scores" / shard(gene) / f"{gene}_scores_all_trns.csv")

    rec["n_residue_rows"] = int(len(rs))
    rec["n_res"] = n_res
    rec["status"] = "done"
    rec["seconds"] = round(time.perf_counter() - t0, 4)
    return rec


def normalization_outputs_exist(gene: str, out: Path) -> bool:
    return ((out / "residue" / shard(gene) / f"{gene}.parquet").is_file()
            and (out / "scores" / shard(gene) / f"{gene}_scores_all_trns.csv").is_file())


def read_jsonl(path: Path) -> dict:
    done = {}
    if path.is_file():
        for line in path.read_text().splitlines():
            if line.strip():
                r = json.loads(line)
                done[r["gene"]] = r
    return done


# --------------------------------------------------------------------------- manifest
def input_hashes(cfg: dict, src: Path, gene_list_path: Path) -> dict:
    from starmap.run_report import sha256_file

    h = {
        "script_sha256": sha256_file(Path(__file__)),
        "size_adjustments_sha256": sha256_file(Path(cfg["gistar_norm_size_adjustments_csv"])),
        "mutation_counts_sha256": sha256_file(Path(cfg["gistar_norm_mutation_counts_csv"])),
        "gene_list_sha256": sha256_file(gene_list_path),
        "source_label_manifest_sha256": sha256_file(src / "label_manifest.json"),
    }
    if cfg.get("gistar_norm_lowess_curve_csv"):
        h["lowess_curve_sha256"] = sha256_file(Path(cfg["gistar_norm_lowess_curve_csv"]))
    return h


def check_manifest(out: Path, cfg: dict, src: Path, gene_list_path: Path, source_label: str) -> dict:
    from starmap.run_report import sha256_file

    mpath = out / "norm_manifest.json"
    if not mpath.is_file():
        raise FileNotFoundError(f"{mpath} not found: run --prepare for this label first")
    man = json.loads(mpath.read_text())
    if man.get("source_label") != source_label:
        raise ValueError(f"label was prepared from source {man.get('source_label')!r}, "
                         f"not {source_label!r}")
    now = input_hashes(cfg, src, gene_list_path)
    changed = [k for k, v in now.items() if man["hashes"].get(k) != v]
    changed += [k for k in man["hashes"] if k not in now]
    if changed:
        raise ValueError(f"inputs or script changed since --prepare: {changed}. "
                         f"Use a new --out-label.")
    if sha256_file(out / "proteins.tsv") != man["proteins_tsv_sha256"]:
        raise ValueError(f"{out / 'proteins.tsv'} changed since --prepare")
    return man


# --------------------------------------------------------------------------- main
def configure_normalize_parser(ap: argparse.ArgumentParser) -> None:
    ap.add_argument("--config", required=True, type=Path, help="shared/config/paths.yaml")
    mode = ap.add_mutually_exclusive_group(required=True)
    mode.add_argument("--prepare", action="store_true", help="freeze the protein table")
    mode.add_argument("--task-index", type=int, help="normalize the proteins of task i")
    mode.add_argument("--collect", action="store_true", help="check completion, merge status")
    ap.add_argument("--source-label", required=True, help="gistar_v2 label to read, e.g. star_true")
    ap.add_argument("--out-label", required=True, help="output folder under gistar_norm_out_dir")
    ap.add_argument("--n-tasks", type=int, default=30,
                    help="array size, fixed at --prepare (default 30)")
    ap.add_argument("--compression", default="zstd", help="parquet compression (default zstd)")
    ap.add_argument("--overwrite", action="store_true",
                    help="task mode: recompute proteins whose outputs exist")


def run_normalization(args: argparse.Namespace) -> None:
    from starmap.run_report import RunReport


    cfg = load_normalization_yaml(args.config)
    missing = [k for k in NORMALIZATION_REQUIRED_KEYS if cfg.get(k) in (None, "")]
    if missing:
        raise KeyError(f"config {args.config} lacks required keys: {missing}")
    if not isinstance(cfg["write_protected_roots"], list):
        raise ValueError("write_protected_roots must be a list")
    for lab in (args.source_label, args.out_label):
        if not LABEL_RE.match(lab):
            raise ValueError(f"label {lab!r}: letters, digits, _ . - only")

    src_root = Path(cfg["gistar_out_dir"])
    src = src_root / args.source_label
    gene_list_path = src_root / "gene_list.tsv"
    out = Path(cfg["gistar_norm_out_dir"]) / args.out_label
    curve_path = Path(cfg["gistar_norm_lowess_curve_csv"]) if cfg.get("gistar_norm_lowess_curve_csv") else None

    protected = list(cfg["write_protected_roots"]) + [str(src_root)]
    if cfg.get("gistar_norm_reference_dir"):
        protected.append(cfg["gistar_norm_reference_dir"])
    for k in ("gistar_norm_size_adjustments_csv", "gistar_norm_mutation_counts_csv"):
        protected.append(str(Path(cfg[k]).parent))
    if curve_path is not None:
        protected.append(str(curve_path.parent))
    assert_not_protected(out, protected)

    if not (src / "label_manifest.json").is_file():
        raise FileNotFoundError(f"source label manifest not found: {src / 'label_manifest.json'}")

    run_name = ("gistar_norm_prepare" if args.prepare else
                "gistar_norm_collect" if args.collect else
                f"gistar_norm_task{args.task_index:05d}")
    snap = [args.config]
    with RunReport(project="shared", run_name=run_name, params=args, seed=None,
                   runs_dir=cfg["runs_dir"], snapshot_files=snap,
                   description="gistar v2: raw x density / expected_gi") as rr:
        rr.add_note(f"formula: {FORMULA}; LOWESS fit read from {cfg['gistar_norm_size_adjustments_csv']} "
                    f"(not fitted here); "
                    f"source {src}; output {out}")
        src_manifest = json.loads((src / "label_manifest.json").read_text())
        rr.add_input(src / "label_manifest.json",
                     description=f"source label manifest (gistar_fixed {src_manifest.get('script_version')}, "
                                 f"star={src_manifest.get('params', {}).get('star')!r})")

        if args.prepare:
            run_prepare(args, cfg, src, gene_list_path, out, curve_path, rr)
        elif args.collect:
            run_collect(args, cfg, src, gene_list_path, out, rr)
        else:
            run_task(args, cfg, src, gene_list_path, out, rr)


def load_factor_inputs(cfg: dict, rr) -> tuple[pd.DataFrame, pd.DataFrame]:
    fit_path = Path(cfg["gistar_norm_size_adjustments_csv"])
    mc_path = Path(cfg["gistar_norm_mutation_counts_csv"])
    fit = read_fit(fit_path)
    mc = read_counts(mc_path)
    rr.add_input(fit_path, data=fit, description="LOWESS fit file (protein_size_adjustments.csv layout)")
    rr.add_input(mc_path, data=mc, description="mutation counts (unique_protein_changes)")
    return fit, mc


def run_prepare(args, cfg, src, gene_list_path, out, curve_path, rr) -> None:
    from starmap.run_report import sha256_file

    if args.n_tasks < 1:
        raise ValueError("--n-tasks must be >= 1")
    gl = read_gene_list(gene_list_path)
    rr.add_input(gene_list_path, data=gl, description="frozen gistar gene list")
    status, n_status_files, n_done_json = read_source_status(src)
    no_status = [g for g in gl["gene"] if g not in status]
    if no_status:
        raise RuntimeError(f"source label incomplete: {len(no_status)} genes of gene_list.tsv "
                           f"have no status line (first: {no_status[:10]}); finish the gistar "
                           f"array first (project_state G1)")
    extra = sorted(set(status) - set(gl["gene"]))
    if extra:
        raise RuntimeError(f"status lines for genes not in gene_list.tsv: {extra[:10]}")
    done = {g for g, r in status.items() if r.get("status") == "done"}
    for g in done:
        if not normalization_outputs_exist(g, src):
            raise FileNotFoundError(f"{g}: status done but source outputs missing under {src}")

    fit, mc = load_factor_inputs(cfg, rr)
    if curve_path is not None:
        rr.add_input(curve_path, description="LOWESS curve file (lowess_size_curve.csv layout)")
    fit_checks = check_fit_consistency(fit, curve_path)
    not_done = sorted(set(fit.index) - done)
    if not_done:
        raise RuntimeError(f"the fit names {len(not_done)} genes the source label did not finish "
                           f"(first: {not_done[:10]}); the fit was not built from this source")

    tab = build_protein_table(gl, status, fit, mc, args.n_tasks)
    inc = tab[tab["include"]]

    mpath = out / "norm_manifest.json"
    hashes = input_hashes(cfg, src, gene_list_path)
    if mpath.is_file():
        old = json.loads(mpath.read_text())
        if old.get("hashes") != hashes or old.get("n_tasks") != args.n_tasks \
                or old.get("source_label") != args.source_label:
            raise RuntimeError(f"{out} was prepared with other inputs, script or n_tasks; "
                               f"use a new --out-label")
        rr.add_note(f"{mpath} exists with identical inputs; table not rewritten")
    else:
        out.mkdir(parents=True, exist_ok=True)
        atomic_to_csv(tab, out / "proteins.tsv", sep="\t")
        atomic_to_csv(tab[~tab["include"]], out / "dropped_proteins.tsv", sep="\t")
        atomic_write_text(mpath, json.dumps({
            "script": Path(__file__).name, "script_version": NORMALIZATION_VERSION,
            "formula": FORMULA, "source_label": args.source_label, "source_dir": str(src),
            "n_tasks": args.n_tasks, "compression": args.compression, "hashes": hashes,
            "proteins_tsv_sha256": sha256_file(out / "proteins.tsv"),
            "created": time.strftime("%Y-%m-%dT%H:%M:%S%z")}, indent=2))
    rr.add_output(out / "proteins.tsv", data=tab, description="every gene: factors, include, drop reason, task")
    rr.add_output(out / "dropped_proteins.tsv", description="genes not normalized, with reason")
    rr.add_output(mpath, description="input and script hashes; n_tasks")

    reasons = Counter(tab.loc[~tab["include"], "drop_reason"])
    fit_in_source = fit.loc[fit.index.isin(list(done))]
    rr.add_metrics({
        "genes_in_gene_list": int(len(gl)),
        "source_status_files": n_status_files,
        "source_done_json": n_done_json,
        "source_genes_by_status": dict(Counter(r.get("status", "") for r in status.values())),
        "fit_rows": int(len(fit)),
        "count_rows": int(len(mc)),
        "proteins_included": int(len(inc)),
        "proteins_dropped_by_reason": dict(reasons),
        "dropped_from_fit_set": int(len(tab[tab["in_fit"] & ~tab["include"]])),
        "proteins_zero_density": int(inc["zero_density"].sum()),
        "counts_non_integer": int((~np.isclose(mc["unique_protein_changes"].dropna() % 1, 0)).sum()),
        "fit_expected_gi_min": float(fit_in_source["expected_gi"].min()),
        "fit_expected_gi_max": float(fit_in_source["expected_gi"].max()),
        "fit_expected_gi_nonpositive": int((fit_in_source["expected_gi"] <= 0).sum()),
        "included_expected_gi_min": float(inc["expected_gi"].min()) if len(inc) else None,
        "included_expected_gi_max": float(inc["expected_gi"].max()) if len(inc) else None,
        "multiplier_min": float(inc["size_density_multiplier"].min()) if len(inc) else None,
        "multiplier_max": float(inc["size_density_multiplier"].max()) if len(inc) else None,
        "n_tasks": args.n_tasks,
        **fit_checks,
    })
    if reasons.get("no_mutation_counts_case_mismatch"):
        rr.add_note(f"{reasons['no_mutation_counts_case_mismatch']} genes lack counts only "
                    f"because of letter case (column counts_other_case); kept as drops to "
                    f"match Kriti's exact matching")


def run_task(args, cfg, src, gene_list_path, out, rr) -> None:
    man = check_manifest(out, cfg, src, gene_list_path, args.source_label)
    n_tasks = int(man["n_tasks"])
    if not 0 <= args.task_index < n_tasks:
        raise IndexError(f"--task-index must be in 0..{n_tasks - 1}")
    # factors recomputed from the hash-checked inputs with the same function as --prepare
    gl = read_gene_list(gene_list_path)
    status, _, _ = read_source_status(src)
    fit, mc = load_factor_inputs(cfg, rr)
    tab = build_protein_table(gl, status, fit, mc, n_tasks)
    frozen = pd.read_csv(out / "proteins.tsv", sep="\t", dtype={"gene": str},
                         keep_default_na=False)
    if tab["gene"].tolist() != frozen["gene"].tolist() or \
            tab["include"].tolist() != frozen["include"].astype(str).eq("True").tolist() or \
            tab["task"].tolist() != frozen["task"].astype(int).tolist():
        raise RuntimeError("protein table recomputed now differs from proteins.tsv")
    mine = tab[tab["include"] & (tab["task"] == args.task_index)].set_index("gene")

    book = out / "tasks" / f"task-{args.task_index:05d}"
    if (book / "done.json").is_file() and not args.overwrite:
        rr.add_note(f"{book}/done.json exists; nothing to do")
        rr.add_metrics({"proteins_assigned": int(len(mine)), "task_already_done": True})
        return
    book.mkdir(parents=True, exist_ok=True)
    status_path = book / "proteins.jsonl"
    if args.overwrite and status_path.exists():
        status_path.unlink()
    prior = read_jsonl(status_path)

    totals, errors, secs = Counter(), [], []
    worst = {"fit_max_abs_diff": 0.0, "cluster_check_max_abs_diff": 0.0}
    for gene, row in mine.iterrows():
        if (not args.overwrite and prior.get(gene, {}).get("status") == "done"
                and normalization_outputs_exist(gene, out)):
            totals["skipped_existing"] += 1
            continue
        try:
            rec = normalize_protein(gene, row.to_dict(), src, out, man["compression"])
        except Exception as exc:                                   # noqa: BLE001
            rec = {"gene": gene, "status": "error", "detail": f"{type(exc).__name__}: {exc}",
                   "traceback": traceback.format_exc()[-1500:]}
            errors.append(gene)
        with open(status_path, "a") as fh:
            fh.write(json.dumps(rec) + "\n")
            fh.flush()
            os.fsync(fh.fileno())
        totals[rec["status"]] += 1
        if rec["status"] == "done":
            secs.append(rec["seconds"])
            totals["residue_rows"] += rec["n_residue_rows"]
            totals["trn_rows"] += rec["n_trn_rows"]
            totals["proteins_with_nonfinite_trn_rows"] += int(rec["n_trn_rows_nonfinite"] > 0)
            for k in worst:
                if np.isfinite(rec[k]):
                    worst[k] = max(worst[k], rec[k])
            totals["fit_max_mismatch"] += int(np.isfinite(rec["fit_max_abs_diff"])
                                              and rec["fit_max_abs_diff"] > FIT_MAX_TOL)

    allrec = read_jsonl(status_path)
    stab = pd.DataFrame([{k: v for k, v in r.items() if k != "traceback"} for r in allrec.values()])
    atomic_to_csv(stab, book / "proteins.tsv", sep="\t")
    rr.add_output(book / "proteins.tsv", data=stab, description="per-protein status for this task")
    rr.add_output(status_path, description="per-protein status lines (JSON)")
    rr.add_metrics({
        "proteins_assigned": int(len(mine)),
        "proteins_done": totals["done"],
        "proteins_skipped_existing": totals["skipped_existing"],
        "proteins_error": totals["error"],
        "residue_rows": totals["residue_rows"],
        "trn_rows": totals["trn_rows"],
        "proteins_with_nonfinite_trn_rows": totals["proteins_with_nonfinite_trn_rows"],
        "fit_max_mismatch_gt_1e-12": totals["fit_max_mismatch"],
        "fit_max_abs_diff_max": worst["fit_max_abs_diff"],
        "cluster_check_max_abs_diff": worst["cluster_check_max_abs_diff"],
        "seconds_per_protein_mean": round(float(np.mean(secs)), 4) if secs else None,
        "seconds_per_protein_max": round(float(np.max(secs)), 4) if secs else None,
    })
    if errors:
        raise RuntimeError(f"{len(errors)} protein(s) failed: {errors[:10]}; details in {status_path}")
    atomic_write_text(book / "done.json", json.dumps({
        "task": args.task_index, "n_tasks": n_tasks, "proteins": mine.index.tolist(),
        "script_version": NORMALIZATION_VERSION, "finished": time.strftime("%Y-%m-%dT%H:%M:%S%z")}, indent=2))
    rr.add_output(book / "done.json", description="task completion marker")


def run_collect(args, cfg, src, gene_list_path, out, rr) -> None:
    man = check_manifest(out, cfg, src, gene_list_path, args.source_label)
    n_tasks = int(man["n_tasks"])
    tab = pd.read_csv(out / "proteins.tsv", sep="\t", dtype={"gene": str},
                      keep_default_na=False, float_precision="round_trip")
    tab["include"] = tab["include"].astype(str).eq("True")
    rr.add_input(out / "proteins.tsv", data=tab, description="frozen protein table")
    recs = {}
    for t in range(n_tasks):
        recs.update(read_jsonl(out / "tasks" / f"task-{t:05d}" / "proteins.jsonl"))
    inc = tab.loc[tab["include"], "gene"].tolist()
    not_done = [g for g in inc if recs.get(g, {}).get("status") != "done"]
    missing_files = [g for g in inc if not normalization_outputs_exist(g, out)]
    n_done_json = sum((out / "tasks" / f"task-{t:05d}" / "done.json").is_file() for t in range(n_tasks))

    cols = ["n_res", "n_residue_rows", "n_trn_rows", "n_trn_rows_nonfinite", "n_cluster_scores",
            "n_cluster_scores_finite", "n_draws_kriti_rule", "max_gi_kriti_rule",
            "max_gi_all_finite", "fit_max_abs_diff", "cluster_check_max_abs_diff", "status"]
    st = pd.DataFrame([{"gene": g, **{c: recs.get(g, {}).get(c) for c in cols}} for g in tab["gene"]])
    st = st.rename(columns={"status": "task_status"})
    for c in ("n_res", "n_residue_rows", "n_trn_rows", "n_trn_rows_nonfinite", "n_cluster_scores",
              "n_cluster_scores_finite", "n_draws_kriti_rule"):
        st[c] = pd.to_numeric(st[c]).astype("Int64")
    merged = tab.merge(st, on="gene", how="left", validate="one_to_one")
    atomic_to_csv(merged, out / "protein_status.tsv", sep="\t")
    rr.add_output(out / "protein_status.tsv", data=merged,
                  description="every gene: factors, drop reason, task result")

    done = merged[merged["task_status"] == "done"]
    fmd = pd.to_numeric(done["fit_max_abs_diff"], errors="coerce")
    inc_e = pd.to_numeric(tab.loc[tab["include"], "expected_gi"], errors="coerce")
    inc_m = pd.to_numeric(tab.loc[tab["include"], "size_density_multiplier"], errors="coerce")
    rr.add_metrics({
        "proteins_included": int(len(inc)),
        "proteins_done": int(len(done)),
        "proteins_not_done": int(len(not_done)),
        "proteins_missing_output_files": int(len(missing_files)),
        "tasks_done_json": int(n_done_json),
        "n_tasks": n_tasks,
        "proteins_dropped_by_reason": dict(Counter(tab.loc[~tab["include"], "drop_reason"])),
        "proteins_zero_density": int(tab.loc[tab["include"], "zero_density"].astype(str).eq("True").sum()),
        "proteins_with_nonfinite_trn_rows": int((pd.to_numeric(done["n_trn_rows_nonfinite"]) > 0).sum()),
        "fit_max_mismatch_gt_1e-12": int((fmd > FIT_MAX_TOL).sum()),
        "fit_max_abs_diff_max": float(fmd.max()) if fmd.notna().any() else None,
        "cluster_check_max_abs_diff": float(pd.to_numeric(done["cluster_check_max_abs_diff"]).max())
        if len(done) else None,
        "expected_gi_min_included": float(inc_e.min()) if inc else None,
        "expected_gi_max_included": float(inc_e.max()) if inc else None,
        "multiplier_min": float(inc_m.min()) if inc else None,
        "multiplier_max": float(inc_m.max()) if inc else None,
        "residue_rows_total": int(pd.to_numeric(done["n_residue_rows"]).sum()),
    })
    rr.add_note("proteins_with_nonfinite_trn_rows: proteins whose source score CSV has a TRN row "
                "with nan or inf; Kriti's final step cannot parse those rows (ast.literal_eval)")
    if not_done or missing_files:
        raise RuntimeError(f"{len(not_done)} included proteins not done (first: {not_done[:10]}); "
                           f"{len(missing_files)} without output files")


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(
        description="Score Gi/Gi*, fit LOWESS size adjustment, and normalize by mutation density."
    )
    commands = parser.add_subparsers(dest="stage", required=True)
    configure_score_parser(commands.add_parser("score", help="freeze the gene list or score genes"))
    configure_fit_parser(commands.add_parser("fit", help="fit or reproduce the LOWESS size curve"))
    configure_normalize_parser(commands.add_parser("normalize", help="prepare, run, or collect normalization"))
    args = parser.parse_args(argv)
    runner = {"score": run_scoring, "fit": run_lowess, "normalize": run_normalization}
    runner[args.stage](args)


if __name__ == "__main__":
    main()

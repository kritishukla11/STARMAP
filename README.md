![STARMAP](figures/starmaplogo.png)

# STARMAP: Structural Transcriptomic Analysis of Residue-level Mutation-Associated Pathways

Installable Python package for the STARMAP analysis workflow. Please note that some analyses from the paper are highly dependent on folder structure, and are included as legacy scripts for users to run and modify on their own.

The original scripts are preserved in `src/starmap/legacy/` for reference. The main package code lives in `src/starmap/stages/`.

## License

This project is released under a custom restricted use license.

### Summary
- Free for non-commercial academic and research use  
- Modification and redistribution allowed for academic purposes  
- Commercial use is strictly prohibited without explicit permission  

For commercial licensing or other inquiries, please contact elizabeth_brunk@med.unc.edu.


## Install

From the repository root:

```bash
pip install -e .
```

For the full workflow, including MLP and Gi* dependencies:

```bash
pip install -e ".[all]"
```

For Longleaf, install inside your conda environment.

## Pipeline overview

```text
3D coordinates
  -> NMF flatmap and clusters
  -> Gi* TRN scoring, LOWESS size adjustment, and mutation-density normalization
  -> AlphaFold distance features
  -> CTRP sensitivity and cluster annotation
  -> MLP drug response models
  -> cluster-level drug log2 odds ratios
  -> Tahoe/Perturb-seq empirical confidence
```

## Command-line usage

### 1. NMF flatmap

```bash
starmap nmf TP53 \
  --coord-csv data/3Dcoord_allgenes.csv \
  --output-dir output/nmf
```

Output:

```text
output/nmf/T/TP53_nmfinfo_final.csv
```

Function:

```python
from starmap.stages.nmf import run_nmf_for_gene

run_nmf_for_gene(
    gene="TP53",
    coord_csv="data/3Dcoord_allgenes.csv",
    output_dir="output/nmf",
    min_components=3,
    max_components=6,
    random_state=0,
)
```

Expected coordinate columns:

```text
gene, x_coord, y_coord, z_coord, res
```

Returned output is the saved CSV path.

### 2. AlphaFold distance features

```bash
starmap distances P04637 \
  --input-csv data/ParsedMutations_Plus_Sites_Filtered.csv \
  --output-dir output/dist_files
```

Use a local PDB instead of downloading AlphaFold:

```bash
starmap distances P04637 \
  --input-csv data/ParsedMutations_Plus_Sites_Filtered.csv \
  --output-dir output/dist_files \
  --pdb-path data/P04637.pdb
```

Output:

```text
output/dist_files/P04637/P04637_Distances.csv
```

Function:

```python
from starmap.stages.distances import run_distance_generation

run_distance_generation(
    uniprot_id="P04637",
    input_csv="data/ParsedMutations_Plus_Sites_Filtered.csv",
    output_dir="output/dist_files",
    alphafold_id_col="AlphaFold_IDs",
    pdb_path=None,
)
```

Expected mutation columns include:

```text
AlphaFold_IDs, AA_POS, ID, CELL_LINE, SIFT, LIKELY_LOF, protein_change,
ActiveSitePositions, BindingSites
```

### 3. Add sensitivity labels and cluster IDs

```bash
starmap annotate P04637 \
  --ccle-csv data/CCLE_cell_line_drugsensitivity_10072023.csv \
  --dist-dir output/dist_files \
  --map-csv data/gene_uniprot_res_clust.csv
```

Output:

```text
output/dist_files/P04637/P04637_Distances_Labeled.parquet
```

Function:

```python
from starmap.stages.annotate import run_annotate_auc_cluster

run_annotate_auc_cluster(
    uniprot_id="P04637",
    ccle_csv="data/CCLE_cell_line_drugsensitivity_10072023.csv",
    dist_dir="output/dist_files",
    map_csv="data/gene_uniprot_res_clust.csv",
    output_suffix="_Distances_Labeled.parquet",
    sensitivity_quantile=0.25,
)
```

Expected CCLE columns:

```text
cell_line, drug, AUC_CTRP
```

Expected cluster-map columns can use common variants of:

```text
uniprot_ID or uniprot_id, res or residue_position, clust or cluster_id
```

### 4. Train MLP drug-response models

```bash
starmap mlp P04637 \
  --dist-root output/dist_files \
  --output-root output/MLP_outputs
```

Run one drug only:

```bash
starmap mlp P04637 \
  --dist-root output/dist_files \
  --output-root output/MLP_outputs \
  --drug paclitaxel
```

Output per protein and drug:

```text
output/MLP_outputs/P04637/<drug>/mlp_predictions.csv
output/MLP_outputs/P04637/<drug>/mlp_model.joblib
output/MLP_outputs/P04637/<drug>/mlp_report.txt
```

Function:

```python
from starmap.stages.mlp import run_mlp_for_uniprot

run_mlp_for_uniprot(
    uniprot_id="P04637",
    dist_root="output/dist_files",
    output_root="output/MLP_outputs",
    drug=None,
    use_clust=True,
    max_epochs=200,
)
```

Input is the labeled distance table from the annotation stage.

### 5. Cluster-level drug log-odds

```bash
starmap logodds P04637 \
  --mlp-root output/MLP_outputs \
  --nmf-root output/nmf \
  --mapping-csv data/uniprot_gene_map.csv \
  --output-root output/logodds_results
```

Outputs:

```text
output/logodds_results/TP53/TP53_<drug>_logodds.csv
output/logodds_results/TP53/sorted_mlp.csv
```

Function:

```python
from starmap.stages.logodds import run_logodds_for_uniprot

run_logodds_for_uniprot(
    uniprot_id="P04637",
    mlp_root="output/MLP_outputs",
    nmf_root="output/nmf",
    mapping_csv="data/uniprot_gene_map.csv",
    output_root="output/logodds_results",
    models=["mlp"],
)
```

Expected mapping columns:

```text
uniprot_id, gene
```

### 6. Manuscript TRN scoring

Install the scoring dependencies with `pip install -e ".[gistar]"`. The
[manuscript pipeline](https://github.com/kritishukla11/STARMAP_paper/tree/main/pipeline/2_gi_star)
maps cell-line ssGSEA scores onto the NMF flatmaps and calculates Gi* Z-scores.
LOWESS fits each protein's maximum finite raw cluster score against
`log10(protein_length)` using `frac=0.25` and `it=3`. Each raw residue or
cluster score is multiplied by
`(unique_protein_changes / protein_length) / expected_gi`. The maximum finite
adjusted cluster score is written per protein–TRN pair as
`mutation_density_score_max`. The manuscript cutoff `score > 0.077367082`
applies to its dataset. The pipeline retains the full scores for analysis.

Example `paths.yaml` for running all three stages from the project root:

```yaml
runs_dir: output/runs
gistar_nmf_dir: output/nmf
gistar_ccle_csv: data/ccle_gene_position_cellline.csv
gistar_out_dir: output/gistar
fit_source_label_dir: output/gistar/star_true
fit_gene_list: output/gistar/gene_list.tsv
fit_nmf_dir: output/nmf
fit_out_dir: output/lowess
fit_frac: 0.25
fit_it: 3
gistar_norm_size_adjustments_csv: output/lowess/protein_size_adjustments.csv
gistar_norm_lowess_curve_csv: output/lowess/lowess_size_curve.csv
gistar_norm_mutation_counts_csv: data/mutation_counts.csv
gistar_norm_out_dir: output/normalized
write_protected_roots: [data]
```

Example `gistar.yaml`:

```yaml
statistic:
  star: true
  transform: R
output:
  label: star_true
  emit_legacy_scores_csv: true
```

The scoring stage expects `readout_matrix.parquet` and
`readout_excluded.parquet` in `gistar_out_dir`. The matrix contains one row
per cell line and one numeric column per TRN. Its index must match
`Tumor_Sample_Barcode` in the mutation CSV after leading and trailing
whitespace is removed. The mutation CSV also needs `gene` and `position`.
The mutation-count CSV needs `gene` and `unique_protein_changes`.

```bash
starmap trn score --config paths.yaml --params gistar.yaml --write-gene-list
starmap trn score --config paths.yaml --params gistar.yaml --task-index 0 --chunk-size 100
# Repeat score for every remaining chunk before fitting.
starmap trn fit --config paths.yaml --fit

normalize=(--config paths.yaml --source-label star_true --out-label star_true_normalized --n-tasks 1)
starmap trn normalize "${normalize[@]}" --prepare
starmap trn normalize "${normalize[@]}" --task-index 0
starmap trn normalize "${normalize[@]}" --collect
```

For a parallel normalization run, set `--n-tasks` when preparing and run
every task index before collecting. Normalized scores and residue tables are
written to the `scores/` and `residue/` subdirectories of the output label.

#### Single-gene raw Gi scoring

```bash
starmap gistar TP53 \
  --gsea-dir data/GSEA_files \
  --position-cellline-csv data/ccle_gene_position_cellline.csv \
  --nmf-root output/nmf \
  --output-root output/gistar
```

Outputs:

```text
output/gistar/scores/T/TP53_scores_all_trns.csv
output/gistar/3D_files/T/TP53_<TRN>_gdf.csv.gz
```

Function:

```python
from starmap.stages.gistar import run_gistar_for_gene

run_gistar_for_gene(
    gene="TP53",
    gsea_dir="data/GSEA_files",
    position_cellline_csv="data/ccle_gene_position_cellline.csv",
    nmf_root="output/nmf",
    output_root="output/gistar",
)
```

### 7. Tahoe empirical confidence

```bash
starmap tahoe-confidence TP53 \
  --sorted-logodds-csv output/logodds_results/TP53/sorted_mlp.csv \
  --perdrug-dir output/TP53_mut_v_other_perdrug \
  --output-dir output/emp_files
```

Output:

```text
output/emp_files/TP53_emp.csv
```

Function:

```python
from starmap.stages.tahoe import run_tahoe_confidence

run_tahoe_confidence(
    gene="TP53",
    sorted_logodds_csv="output/logodds_results/TP53/sorted_mlp.csv",
    perdrug_dir="output/TP53_mut_v_other_perdrug",
    output_dir="output/emp_files",
)
```

## Legacy commands

Some Perturb-seq and Tahoe expression scripts are still available as legacy wrappers because they depend strongly on large local file layout assumptions:

```bash
starmap download-perturbseq TP53
starmap preprocess-perturbseq TP53
starmap perturbseq-gene-output TP53
starmap perturbseq-confidence TP53
starmap tahoe-expression-legacy TP53
```

Use these only if your directory structure matches the original scripts.

## Recommended repository layout

```text
project/
  data/
  output/
  src/starmap/
  examples/
  slurm/
  pyproject.toml
  README.md
```


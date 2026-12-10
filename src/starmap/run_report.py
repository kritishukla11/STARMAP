"""Record inputs, outputs, and metrics for manuscript workflow runs."""

from __future__ import annotations

import hashlib
import json
import shutil
import tempfile
from pathlib import Path


def sha256_file(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as source:
        for chunk in iter(lambda: source.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


class RunReport:
    def __init__(self, *, project, run_name, params, seed, runs_dir,
                 snapshot_files, description):
        root = Path(runs_dir) / project
        root.mkdir(parents=True, exist_ok=True)
        self.run_dir = Path(tempfile.mkdtemp(prefix=f"{run_name}-", dir=root))
        self.report = {
            "description": description,
            "params": vars(params).copy(),
            "seed": seed,
            "inputs": [],
            "outputs": [],
            "metrics": {},
            "notes": [],
        }
        for index, path in enumerate(snapshot_files):
            shutil.copyfile(path, self.run_dir / f"config-{index}-{Path(path).name}")

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc, traceback):
        self.report["error"] = str(exc) if exc is not None else None
        (self.run_dir / "report.json").write_text(
            json.dumps(self.report, indent=2, default=str) + "\n"
        )

    def set_params(self, params):
        self.report["params"].update(params)

    def add_metrics(self, metrics):
        self.report["metrics"].update(metrics)

    def add_note(self, note):
        self.report["notes"].append(note)

    def add_input(self, path, *, description, data=None, n_rows=None):
        self._add_file("inputs", path, description, data, n_rows)

    def add_output(self, path, *, description, data=None):
        self._add_file("outputs", path, description, data, None)

    def _add_file(self, key, path, description, data, n_rows):
        item = {"path": str(path), "description": description}
        if data is not None or n_rows is not None:
            item["rows"] = len(data) if data is not None else n_rows
        self.report[key].append(item)

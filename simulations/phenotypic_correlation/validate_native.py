"""Independent Parquet readback and simACE table checks on synthetic pilot outputs."""
import argparse
import csv
import hashlib
from importlib.metadata import version
import json
from pathlib import Path
import platform
import subprocess

import numpy as np
import polars as pl
import pyarrow.parquet as pq
import yaml

from simace.analysis.stats.tetrachoric import tetrachoric_from_table
from simace_adapter import transfer


def read_tsv(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def write_tsv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys(), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def verify_parquet(work, scratch):
    rows = read_tsv(scratch / "readback.tsv")
    onsets = []
    for row in rows:
        native = pq.read_table(work / f"r{int(row['replicate']):03}" / (row["stem"] + ".parquet"))
        assert native.column_names == row["columns"].split(",") and native.num_rows == int(row["n"])
        digest = hashlib.md5()
        for name, column in zip(native.column_names, native.columns, strict=True):
            values = np.asarray(column.to_numpy(), dtype="<f8")
            missing = np.isnan(values)
            digest.update(missing.tobytes())
            digest.update(np.where(missing, 0.0, values).tobytes())
            if name in ("t1", "t2"):
                onsets.append(dict(phenotype=row["stem"], trait=name, rows=len(values),
                                   null_onsets=column.null_count, finite_cap=int((values == 1e6).sum())))
        if digest.hexdigest() != row["r_digest"]:
            raise ValueError(f"R readback differs from Parquet: replicate {row['replicate']}, {row['stem']}")
    write_tsv(scratch / "onsets.tsv", onsets)
    return len(rows)


def verify_tables(scratch):
    checked = []
    for row in read_tsv(scratch / "joint_tables.tsv"):
        n, a, b, joint = (int(row[k]) for k in ("n", "cases1", "cases2", "joint"))
        cells = joint, a - joint, b - joint, n - a - b + joint
        r, _ = tetrachoric_from_table(*cells)
        nordic = np.nan if row["nordic"] == "NA" else float(row["nordic"])
        interior = min(cells) > 0
        if interior and not abs(r - nordic) < 1e-10:
            raise ValueError(f"Interior table disagreement: {row}")
        checked.append(dict(sample=row["sample"], interior=int(interior),
                            nordic=nordic, simace=r, absolute_difference=abs(r - nordic)))
    write_tsv(scratch / "table_check.tsv", checked)


def write_null_fixture(scratch):
    # This age rounds to day 101 in float64, and to day 100 after the native
    # float32 stage. Ship it together with both no-onset representations.
    raw_age = 0.27515400420224156
    assert round(raw_age * 365.25) == 101
    fixture = pl.DataFrame({"id": [0, 1, 2], "t1": [None, 1e6, raw_age],
                            "t2": [np.nan, raw_age, 1e6]})
    stored = transfer(fixture, scratch / "null_fixture", ["t1", "t2"])
    assert stored["t1"].null_count() == 1 and stored["t2"].null_count() == 1


def verify_environment(scratch):
    repo = Path(__file__).resolve().parents[2]
    workspace = repo.parent
    rows = []

    def check(name, actual, expected):
        if actual != expected:
            raise ValueError(f"{name}: found {actual}, expected {expected}")
        rows.append(dict(component=name, version_or_sha=actual))

    check("Python (simACE)", platform.python_version(), "3.14.8")
    for name, pin in {"simace": "0.3.0", "numpy": "2.5.4", "scipy": "1.18.1", "numba": "0.67.0",
                      "llvmlite": "0.49.0", "polars": "1.44.2", "pyarrow": "25.0.0",
                      "pyyaml": "6.0.3", "pedigree-graph": "0.15.0", "pg-phenotype": "0.6.1"}.items():
        check(name, version(name), pin)
    simace = workspace / "simACE"
    phase = "291f44ec318a758235b80b082993412033be7084"
    source = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=simace, text=True).strip()
    check("simACE checkout", source, "b623cffa54de014e425fb1f9a3aaa92e3b3c3a2b")
    subprocess.run(["git", "diff", "--quiet", "HEAD"], cwd=simace, check=True)
    subprocess.run(["git", "merge-base", "--is-ancestor", phase, "HEAD"], cwd=repo, check=True)
    subprocess.run(["git", "diff", "--quiet", phase, "--", ".", ":(exclude)simulations/phenotypic_correlation"],
                   cwd=repo, check=True)
    rows.append(dict(component="Nordic reviewed base", version_or_sha=phase))
    for folder in (repo, workspace / "simace-win"):
        records = folder / ".pixi/envs/default/conda-meta"
        meta = json.loads((records / "pixi").read_text(encoding="utf-8"))
        check(folder.name + " installed Pixi", meta["pixi_version"], "0.84.1")
        check(folder.name + " installed platform", meta["resolved_platform"]["subdir"], "win-64")
        lock = yaml.safe_load((folder / "pixi.lock").read_text(encoding="utf-8"))
        packages = lock["environments"]["default"]["packages"]["win-64"]
        wanted = {p["conda"] for p in packages if "conda" in p}
        installed = [json.loads(p.read_text(encoding="utf-8")) for p in records.glob("*.json")]
        if {p["url"] for p in installed if "name" in p} != wanted:
            raise ValueError(f"{folder.name}: installed conda builds differ from the Windows lock")
        rows.append(dict(component=folder.name + " matched conda builds", version_or_sha=len(wanted)))
    for folder, expected in ((repo, "7262b8dfc63fcce6e41afa2a79bec20efc3e05ac973c2d5574b178b093bdb5e2"),
                             (workspace / "simace-win", "48549541d0292ff56816579ab1399d6651f288522817d46540499471c806a0b9"),
                             (simace, "b2bf4147f562c6dc60e561cd28534f350e6e8ae93b10bc4f431164ef367b4229")):
        check(folder.name + " pixi.lock SHA-256", hashlib.sha256((folder / "pixi.lock").read_bytes()).hexdigest(),
              expected)
    write_tsv(scratch / "environment.tsv", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("scratch", type=Path)
    args = parser.parse_args()
    verify_environment(args.scratch)
    count = verify_parquet(args.work, args.scratch)
    verify_tables(args.scratch)
    write_null_fixture(args.scratch)
    print(f"Matched every R field and null mask in {count} normalized Parquet files.")

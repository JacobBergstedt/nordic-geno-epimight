"""Generate synthetic populations with the two public simACE stage functions."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
import polars as pl

from simace.core.parquet import load_parquet, save_parquet
from simace.phenotype.runner import run_phenotype
from simace.simulation.simulate import run_simulation


def transfer(frame, stem, float32_columns):
    # Use the native stage boundary. The R handoff is a little-endian column
    # stream with explicit widths, avoiding decimal parsing of float64 values.
    parquet = stem.with_suffix(".parquet")
    save_parquet(frame, parquet)
    stored = load_parquet(parquet)
    for col in float32_columns:
        assert stored.schema[col] == pl.Float32
    for col in ("liability1", "liability2"):
        if col in stored.columns:
            assert stored.schema[col] == pl.Float64
    types = {pl.Int32: ("integer", "<i4"), pl.Int8: ("integer", "<i4"),
             pl.Float32: ("numeric", "<f4"), pl.Float64: ("numeric", "<f8")}
    with stem.with_suffix(".bin").open("wb") as stream, stem.with_suffix(".schema.tsv").open(
        "w", encoding="ascii", newline=""
    ) as schema:
        writer = csv.writer(schema, delimiter="\t")
        writer.writerow(("column", "storage", "width", "rows"))
        for col, dtype in stored.schema.items():
            storage, wire_dtype = types[dtype]
            values = np.asarray(stored[col].to_numpy(), dtype=wire_dtype)
            values.tofile(stream)
            writer.writerow((col, storage, values.itemsize, len(values)))
    return stored


def generate_pedigree(cfg, population, seed):
    s = cfg["simulation"]
    pop = cfg["populations"][population]
    args = {k: s[k] for k in ("N", "G_sim", "G_ped", "mating_lambda", "p_mztwin", "rC", "rE")}
    for j, name in enumerate(pop["traits"], 1):
        trait = cfg["traits"][name]
        variances = pop.get("common_ACE", [trait[k] for k in "ACE"])
        args.update({f"{k}{j}": v for k, v in zip("ACE", variances, strict=True)})
    return run_simulation(seed=seed, rA=pop["rA"], **args)


def phenotype_parameters(cfg, spec, trait):
    model = spec["model"]
    s = cfg["simulation"]
    prevalence = trait["K"]
    if "susceptibility" in spec:
        first = s["G_ped"] - s["G_pheno"]
        prevalence = {first + i: trait["K"] * k for i, k in enumerate(spec["susceptibility"])}
    if model == "adult":
        return dict(method="ltm", prevalence=prevalence, cip_x0=trait["midpoint"], cip_k=trait["slope"])
    family = "cure" if model == "cure_frailty" else "pure"
    params = dict(distribution="weibull", scale=trait[f"{family}_scale"], rho=trait[f"{family}_shape"])
    if model == "cure_frailty":
        params["prevalence"] = prevalence
    return params


def generate(cfg, seed, directory):
    s = cfg["simulation"]
    pedigree_columns = [f"{k}{j}" for k in "ACE" for j in (1, 2)]
    provenance = []
    for pop_name, pop in cfg["populations"].items():
        specs = [(k, v) for k, v in cfg["phenotypes"].items() if v["population"] == pop_name]
        if not specs:
            continue
        stem = directory / pop_name
        ped = transfer(generate_pedigree(cfg, pop_name, seed), stem, pedigree_columns)
        digest = hashlib.sha256(stem.with_suffix(".bin").read_bytes()).hexdigest()
        eligible = ped.filter(pl.col("generation") >= s["G_ped"] - s["G_pheno"])
        assert ped.height == s["N"] * s["G_ped"] and ped["id"].n_unique() == ped.height
        for name, spec in specs:
            kwargs = {}
            for j, trait in enumerate(pop["traits"], 1):
                kwargs[f"phenotype_model{j}"] = spec["model"]
                kwargs[f"phenotype_params{j}"] = phenotype_parameters(cfg, spec, cfg["traits"][trait])
                kwargs[f"beta{j}"] = s["beta"]
                kwargs[f"beta_sex{j}"] = s["beta_sex"]
            raw = run_phenotype(ped, seed=seed, G_pheno=s["G_pheno"],
                                standardize=s["standardize"], **kwargs)
            outcomes = transfer(raw, directory / name, ["t1", "t2"])
            assert outcomes.height == s["N"] * s["G_pheno"]
            assert np.array_equal(outcomes["id"].sort(), eligible["id"].sort())
            provenance.append(dict(phenotype=name, population=pop_name, pedigree_sha256=digest,
                                   pedigree_n=ped.height, phenotyped_n=outcomes.height))
    pl.DataFrame(provenance).write_csv(directory / "transfer.tsv", separator="\t")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config", type=Path)
    parser.add_argument("seed", type=int)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    generate(json.loads(args.config.read_text(encoding="utf-8")), args.seed, args.directory)

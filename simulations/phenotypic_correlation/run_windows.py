"""Start the installed R interpreter with workspace-local temp and cache paths."""
import argparse
import os
from pathlib import Path
import subprocess
import tempfile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("smoke", "pilot", "summarize", "validate", "regression"))
    parser.add_argument("replicates", nargs="*", type=int, help="pilot replicate numbers, 1-10")
    args = parser.parse_args()
    if args.replicates and args.mode != "pilot":
        parser.error("replicate numbers apply to the pilot mode")
    study = Path(__file__).resolve().parent
    repo = study.parents[1]
    workspace = repo.parent
    work = workspace / "windows-pilot-work"
    for subdir in ("tmp", "cache", "numba"):
        (work / subdir).mkdir(exist_ok=True, parents=True)
    nordic = repo / ".pixi/envs/default"
    simace = workspace / "simace-win/.pixi/envs/default"
    r_home = nordic / "lib/R"
    r_bin = r_home / "bin/x64"
    env = os.environ.copy()
    env.update(TEMP=str(work / "tmp"), TMP=str(work / "tmp"), TMPDIR=str(work / "tmp"),
               R_USER=str(work), XDG_CACHE_HOME=str(work / "cache"),
               NUMBA_CACHE_DIR=str(work / "numba"), PYTHONDONTWRITEBYTECODE="1",
               PYTHONNOUSERSITE="1", PYTHONPATH="", LC_ALL="C", R_HOME=str(r_home),
               R_LIBS="", R_LIBS_USER="NULL", R_ENVIRON_USER="NULL", R_PROFILE_USER="NULL",
               PILOT_WORK=str(work), PILOT_PYTHON=str(simace / "python.exe"),
               PILOT_PYTHON_BIN=str(simace / "Library/bin"), CONDA_PREFIX=str(nordic))
    for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "RAYON_NUM_THREADS",
                "NUMBA_NUM_THREADS", "POLARS_MAX_THREADS", "R_DATATABLE_NUM_THREADS"):
        env[key] = "1"
    bins = [r_bin, nordic / "Library/bin", nordic / "Scripts", nordic]
    env["PATH"] = os.pathsep.join([*map(str, bins), env["PATH"]])
    if args.mode == "regression":
        directory = Path(tempfile.mkdtemp(prefix="regression-", dir=work))
        env.update(CI="true", RSTUDIO_PANDOC=str(nordic / "Library/bin"))
        passed = True
        for task in ("unit", "selftest"):
            command = [r_bin / "Rscript.exe", "--vanilla", study / "run_regression.R", task, directory]
            log = directory / (task + ".log")
            with log.open("wb") as stream:
                status = subprocess.run(command, cwd=repo, env=env, stdout=stream, stderr=subprocess.STDOUT)
            print(f"{task} exit {status.returncode} ({log})", flush=True)
            passed = passed and status.returncode == 0
        return 0 if passed else 1
    command = [r_bin / "Rscript.exe", "--vanilla", "run_pilot.R", args.mode, *map(str, args.replicates)]
    return subprocess.run(command, cwd=study, env=env, check=False).returncode


if __name__ == "__main__":
    raise SystemExit(main())

#!/usr/bin/env python3
"""Submit an end-to-end marker-specific workflow to a SLURM cluster."""
import argparse
import datetime as dt
import json
import os
import shlex
import shutil
import subprocess
import sys
from pathlib import Path

SCRIPTS = Path(__file__).resolve().parent / "emu_pipeline" / "scripts"
sys.path.insert(0, str(SCRIPTS))
from common import (load_config, read_metadata, require_files, write_json, write_table,
                    SAFE_ID)


def sbatch_command(c, stage, run, manifest, n=None, dependency=None):
    s = c["slurm"]
    r = s["summary" if stage == "qc_summary" else stage]
    cmd = ["sbatch", "--parsable", "--job-name=emu_" + stage,
           "--cpus-per-task=" + str(r["cpus"]), "--mem=" + r["mem"], "--time=" + r["time"],
           "--chdir=" + str(run), "--export=ALL"]
    for key in ("partition", "account", "qos"):
        if s[key]:
            cmd.append("--" + key + "=" + s[key])
    if s["mail_user"]:
        cmd += ["--mail-user=" + s["mail_user"], "--mail-type=END,FAIL"]
    suffix = "%A_%a" if n is not None else "%j"
    for flag, ext in (("output", "out"), ("error", "err")):
        cmd.append(f"--{flag}={run}/logs/{stage}_{suffix}.{ext}")
    if n is not None:
        cmd.append(f"--array=0-{n-1}%{min(n, s['max_parallel'])}")
    if dependency:
        cmd.append("--dependency=afterok:" + dependency)
        cmd.append("--kill-on-invalid-dep=yes")
    cmd.extend([str(SCRIPTS / "slurm_worker.sh"), sys.executable,
                str(SCRIPTS / "worker.py"), str(manifest), stage])
    return cmd


def check_slurm_partition(c):
    """Catch the common missing-partition error without submitting a job."""
    if c["slurm"]["partition"] or os.environ.get("SBATCH_PARTITION"):
        return
    sinfo = shutil.which("sinfo")
    if not sinfo:
        return  # Offline dry runs and installations without sinfo.
    try:
        result = subprocess.run([sinfo, "--noheader", "--format=%P"],
                                capture_output=True, text=True, timeout=10)
    except (OSError, subprocess.TimeoutExpired):
        print("WARNING: Could not query SLURM partitions; confirm slurm.partition.",
              file=sys.stderr)
        return
    if result.returncode != 0:
        print("WARNING: Could not query SLURM partitions; confirm slurm.partition.",
              file=sys.stderr)
        return
    if not any(name.endswith("*") for name in result.stdout.split()):
        raise ValueError("No default SLURM partition detected. Run 'sinfo -s' and "
                         "set slurm.partition in your configuration file to a partition "
                         "available to your account before submitting jobs.")


def submit(cmd):
    result = subprocess.run(cmd, check=True, stdout=subprocess.PIPE, text=True)
    job = result.stdout.strip().split(";", 1)[0]
    if not job.isdigit():
        raise RuntimeError("Could not parse sbatch job ID: " + result.stdout)
    return job


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--config", default=str(SCRIPTS.parents[1] / "config.json"))
    ap.add_argument("--marker", required=True, help="Select a marker from config (e.g. 16S, ITS)")
    ap.add_argument("--run-id", help="New run name; default is UTC timestamp")
    ap.add_argument("--dry-run", action="store_true", help="Print plan without submitting/creating files")
    ap.add_argument("--qc-only", action="store_true", help="Run QC and enabled Kraken2, without Emu")
    ap.add_argument("--build-kraken", action="store_true", help="Submit one-time organelle DB build only")
    args = ap.parse_args()
    c = load_config(args.config)
    if args.marker not in c["markers"]:
        raise ValueError("Unknown marker: " + args.marker)
    p = c["markers"][args.marker]
    if args.qc_only:
        if args.build_kraken:
            raise ValueError("--qc-only and --build-kraken are mutually exclusive")
        p["emu_enabled"] = False
    run_id = args.run_id or dt.datetime.now(dt.timezone.utc).strftime("%Y%m%dT%H%M%S.%fZ")
    if not SAFE_ID.fullmatch(run_id):
        raise ValueError("Invalid run ID")
    run = Path(c["output_root"]) / args.marker / run_id
    if run.exists():
        raise ValueError(f"Run already exists; use a new --run-id: {run}")
    conda = shutil.which(c["conda"]["executable"])
    if conda:
        c["conda"]["executable"] = conda
    elif not args.dry_run:
        raise ValueError("Conda not found; load it or set conda.executable")
    if not args.dry_run and not shutil.which("sbatch"):
        raise ValueError("sbatch not found; run on the HPC login node")
    check_slurm_partition(c)
    if args.build_kraken:
        if not p["kraken_enabled"]:
            raise ValueError("Kraken2 disabled for this marker")
        db = Path(p["kraken_db"])
        if db.exists() and any(db.iterdir()):
            raise ValueError(f"Refusing to modify existing non-empty database: {db}")
        cols, rows = [], []
        stages = [("db_build", None)]
    else:
        cols, all_rows = read_metadata(c)
        rows = [r for r in all_rows if r["Marker"] == args.marker]
        if not rows:
            raise ValueError("No metadata rows for " + args.marker)
        for r in rows:
            if not Path(r["FASTQ"]).is_file():
                raise ValueError("Missing FASTQ file: " + r["FASTQ"])
        if p["kraken_enabled"]:
            require_files(p["kraken_db"], ["hash.k2d", "opts.k2d", "taxo.k2d"])
        if p["emu_enabled"]:
            require_files(p["emu_db"], ["species_taxid.fasta", "taxonomy.tsv"])
        stages = [("qc", len(rows))]
        if p["kraken_enabled"]:
            stages.append(("kraken", len(rows)))
        if p["emu_enabled"]:
            stages.append(("qc_summary", None))
            stages.append(("emu", len(rows)))
        stages.append(("summary", None))
    manifest = run / "manifest.json"
    snapshot = {"config": c, "marker": args.marker, "profile": p,
                "run_dir": str(run), "samples": rows, "columns": cols}
    print(f"Marker: {args.marker} | Samples: {len(rows)} | Run: {run}")
    print(f"QC: {p['min_length']}–{p['max_length']} bp; Q ≥ {p['min_qscore']}")
    print("Kraken2:", p["kraken_enabled"], "| Emu:", p["emu_enabled"])
    if not args.dry_run:
        run.mkdir(parents=True, exist_ok=False)
        folders = ["logs"]
        if not args.build_kraken:
            folders += ["qc/raw", "qc/filtered", "filtered", "metrics", "tables"]
            if p["kraken_enabled"]:
                folders += ["kraken", "organelle_depleted"]
            if p["emu_enabled"]:
                folders.append("emu")
                if not p["kraken_enabled"]:
                    folders.append("emu_input")
        for folder in folders:
            (run / folder).mkdir(parents=True, exist_ok=True)
        db_info = {}
        if not args.build_kraken:
            for tool, files in (("kraken", ["hash.k2d", "opts.k2d", "taxo.k2d"]),
                                ("emu", ["species_taxid.fasta", "taxonomy.tsv"])):
                if p[tool + "_enabled"]:
                    db = Path(p[tool + "_db"])
                    db_info[tool] = {"id": p[tool + "_db_id"], "path": str(db),
                                     "files": [{"name": name, "size_bytes": (db/name).stat().st_size,
                                                "mtime_ns": (db/name).stat().st_mtime_ns} for name in files]}
                    build = db / "build_provenance.json"
                    if build.is_file():
                        shutil.copy2(build, run / (tool + "_build_provenance.json"))
        write_json(run / "database_provenance.json", db_info)
        write_json(manifest, snapshot)
        shutil.copy2(args.config, run / "config.original.json")
        if rows:
            shutil.copy2(c["metadata"], run / "metadata.original.tsv")
            write_table(run / "metadata.tsv", cols, rows)
        # Keep the exact new worker code alongside the frozen configuration.
        shutil.copytree(SCRIPTS, run / "workflow_code", ignore=shutil.ignore_patterns("__pycache__"))
        try:
            rev = subprocess.check_output(["git", "-C", str(SCRIPTS.parents[1]), "rev-parse", "HEAD"],
                                          stderr=subprocess.DEVNULL, text=True).strip()
        except (OSError, subprocess.CalledProcessError):
            rev = "not available"
        (run / "git_revision.txt").write_text(rev + "\n")
    dep = None
    ids = {}
    try:
        for stage, n in stages:
            cmd = sbatch_command(c, stage, run, manifest, n, dep)
            if not args.dry_run:
                wrapper = cmd.index(str(SCRIPTS / "slurm_worker.sh"))
                cmd[wrapper] = str(run / "workflow_code" / "slurm_worker.sh")
                cmd[wrapper + 2] = str(run / "workflow_code" / "worker.py")
            print(shlex.join(cmd), flush=True)
            if args.dry_run:
                dep = "JOB_" + stage.upper()
            else:
                dep = ids[stage] = submit(cmd)
                write_json(run / "jobs.json", ids)
                print(f"Submitted {stage}: {dep}", flush=True)
    except Exception:
        if ids:
            print("Partial submission. Inspect jobs.json and use scancel if needed.", file=sys.stderr)
        raise
    if args.dry_run:
        print("Dry run only: no files created, no jobs submitted.")
    else:
        print("Monitor with squeue -j " + ",".join(ids.values()))
        print("Jobs submitted; workflow is complete only after the final job succeeds.")


if __name__ == "__main__":
    try:
        main()
    except (KeyError, ValueError, OSError, subprocess.CalledProcessError, RuntimeError) as e:
        sys.exit("ERROR: " + str(e))

#!/usr/bin/env python3
"""SLURM stages: NanoTools QC, Kraken2 depletion, Emu, and final tables."""
import gzip
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path
from common import read_json, write_json, read_count, require_files

NANO_METRICS = {
    "mean_length": "Mean read length", "mean_qscore": "Mean read quality",
    "median_length": "Median read length", "median_qscore": "Median read quality",
    "n50": "Read length N50", "sd_length": "STDEV read length",
    "total_bases": "Total bases", "q10_count": ">Q10", "q10_pct": None,
}


def conda_command(m, env, *args):
    c = m["config"]["conda"]
    return [c["executable"], "run", "--no-capture-output", "-n", c[env], *map(str, args)]


def command(cmd, **kwargs):
    print("Running:", " ".join(map(str, cmd)), flush=True)
    return subprocess.run(cmd, check=True, **kwargs)


def version(m, env, tool, *flags):
    result = command(conda_command(m, env, tool, *flags), stdout=subprocess.PIPE,
                     stderr=subprocess.STDOUT, text=True)
    return result.stdout.strip()


def paths(m, s):
    r = Path(m["run_dir"])
    sid = s["SampleID"]
    return r, sid, r / "filtered" / (sid + ".fastq.gz"), r / "organelle_depleted" / (sid + ".fastq")


def nanoplot(m, source, n, output, cpus):
    output.mkdir(parents=True, exist_ok=True)
    if n == 0:
        (output / "EMPTY_SAMPLE.txt").write_text("No reads at this stage. NanoPlot skipped.\n")
        return {k: None for k in NANO_METRICS}
    # Do not cap raw lengths: the QC must describe all raw reads.
    command(conda_command(m, "nanotools_env", "NanoPlot", "--fastq", source,
                          "--threads", cpus, "--outdir", output, "--plots", "hex", "dot"))
    stats = list(output.glob("*NanoStats.txt"))
    if len(stats) != 1:
        raise ValueError(f"Expected one NanoStats report in {output}, found {len(stats)}")
    text = stats[0].read_text()
    def extract(label):
        result = re.search(r"^\s*" + re.escape(label) + r":\s*([\d,.]+)", text, re.M)
        return float(result.group(1).replace(",", "")) if result else None
    report_n = extract("Number of reads")
    if report_n != n:
        raise ValueError(f"NanoStats read count {report_n} differs from FASTQ count {n}: {source}")
    metrics = {key: extract(label) for key, label in NANO_METRICS.items() if label is not None}
    q10 = re.search(r"^\s*>Q10:.*?\(([\d.]+)%\)", text, re.M)
    metrics["q10_pct"] = float(q10.group(1)) if q10 else None
    return metrics


def qc(m, s, cpus):
    r, sid, filtered, _ = paths(m, s)
    p = m["profile"]
    raw = Path(s["FASTQ"])
    n_raw = read_count(raw)
    raw_metrics = nanoplot(m, raw, n_raw, r / "qc" / "raw" / sid, cpus)
    temp = filtered.with_suffix(".tmp.gz")
    opener = gzip.open if raw.name.endswith(".gz") else open
    if n_raw == 0:
        with gzip.open(temp, "wb"):
            pass
    else:
        filter_reads(m, p, raw, temp, opener, sid)
    temp.replace(filtered)
    n_filtered = read_count(filtered)
    if n_filtered > n_raw:
        raise ValueError("Filtered count exceeds raw count: " + sid)
    filt_metrics = nanoplot(m, filtered, n_filtered, r / "qc" / "filtered" / sid, cpus)
    write_json(r / "metrics" / (sid + ".qc.json"), {
        "raw_reads": n_raw, "filtered_reads": n_filtered,
        "raw_metrics": raw_metrics, "filtered_metrics": filt_metrics,
        "nanoplot_version": version(m, "nanotools_env", "NanoPlot", "--version"),
        "nanofilt_version": version(m, "nanotools_env", "NanoFilt", "--version")
    })


def filter_reads(m, p, raw, temp, opener, sid):
    with opener(raw, "rb") as src, gzip.open(temp, "wb") as dst:
        # gzip handles decompression, and NanoFilt receives the stream via stdin.
        process = subprocess.Popen(conda_command(m, "nanotools_env", "NanoFilt",
                                   "-q", p["min_qscore"], "--length", p["min_length"],
                                   "--maxlength", p["max_length"],
                                   "--logfile", temp.parent.parent / "logs" / (sid + ".nanofilt.log")),
                                   stdin=subprocess.PIPE, stdout=subprocess.PIPE)
        # Use a separate reader thread to avoid pipe deadlocks.
        import threading
        errors = []
        def feed():
            try:
                with process.stdin:
                    shutil.copyfileobj(src, process.stdin)
            except Exception as exc:
                errors.append(exc)
        t = threading.Thread(target=feed)
        t.start()
        try:
            with process.stdout:
                shutil.copyfileobj(process.stdout, dst)
        finally:
            t.join()
            rc = process.wait()
        if rc or errors:
            raise RuntimeError(f"NanoFilt failed for {sid}: rc={rc}, errors={errors}")


def kraken(m, s, cpus):
    r, sid, filtered, depleted = paths(m, s)
    p = m["profile"]
    q = read_json(r / "metrics" / (sid + ".qc.json"))
    n = q["filtered_reads"]
    outputs = r / "kraken" / sid
    outputs.mkdir(parents=True, exist_ok=True)
    classified = outputs / "classified.fastq"
    classifications = outputs / "classifications.tsv"
    report = outputs / "report.tsv"
    if n:
        # With an organelle-ONLY database, every classified read is removed.
        # Kraken2 can write the retained FASTQ directly, avoiding a second ID-matching pass.
        command(conda_command(m, "kraken_env", "kraken2", "--db", p["kraken_db"],
                              "--threads", cpus, "--confidence", p["kraken_confidence"],
                              "--gzip-compressed", "--report", report, "--output", classifications,
                              "--unclassified-out", depleted, "--classified-out", classified, filtered))
        kept, removed = read_count(depleted), read_count(classified)
        flags = {"C": 0, "U": 0}
        with classifications.open() as f:
            for line in f:
                flag = line.split("\t", 1)[0]
                if flag not in flags:
                    raise ValueError("Unexpected Kraken2 classification flag: " + flag)
                flags[flag] += 1
        if kept + removed != n or flags != {"C": removed, "U": kept}:
            raise ValueError(f"Kraken2 read conservation failed for {sid}")
        # Retain report and per-read classifications; removed FASTQ is redundant.
        classified.unlink()
    else:
        depleted.touch()
        classifications.touch()
        (outputs / "EMPTY_SAMPLE.txt").write_text("No reads after QC; Kraken2 skipped.\n")
        kept = removed = 0
    write_json(r / "metrics" / (sid + ".kraken.json"), {
        "kraken_input_reads": n, "organelle_removed_reads": removed,
        "organelle_depleted_reads": kept,
        "kraken_version": version(m, "kraken_env", "kraken2", "--version")
    })


def parse_emu_log(text, label, optional=False):
    found = re.findall(r"^\s*" + re.escape(label) + r":\s*(\d+)\s*$", text, re.M)
    if len(found) == 1:
        return int(found[0])
    if optional and not found:
        return None
    raise ValueError(f"Expected exactly one {label} in Emu log; found {len(found)}")


def emu(m, s, cpus):
    r, sid, filtered, depleted = paths(m, s)
    p = m["profile"]
    q = read_json(r / "metrics" / (sid + ".qc.json"))
    source, n = (filtered, q["filtered_reads"])
    if p["kraken_enabled"]:
        source = depleted
        n = read_json(r / "metrics" / (sid + ".kraken.json"))["organelle_depleted_reads"]
    else:
        # Emu v3.5.1 can read plain FASTQ; avoid ambiguous handling of .gz suffix.
        source = r / "emu_input" / (sid + ".fastq")
        with gzip.open(filtered, "rb") as src, source.open("wb") as dst:
            shutil.copyfileobj(src, dst)
    out = r / "emu" / sid
    out.mkdir(parents=True, exist_ok=True)
    log = out / "emu.log"
    v = version(m, "emu_env", "emu", "--version")
    if not re.search(r"(?<![\d.])" + re.escape(p["emu_version"]) + r"(?![\d.])", v):
        raise ValueError(f"Emu version mismatch: expected {p['emu_version']}, got {v}")
    minimap2_version = version(m, "emu_env", "minimap2", "--version")
    mapped = unmapped = uncertain = filtered_mapped = 0
    status = "empty_input"
    if n:
        cmd = conda_command(m, "emu_env", "emu", "abundance", "--db", p["emu_db"],
                            "--output-dir", out, "--output-basename", sid,
                            "--threads", cpus, "--keep-counts")
        if p["keep_read_assignments"]:
            cmd.append("--keep-read-assignments")
        cmd.append(str(source))
        with log.open("w") as f:
            result = subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT)
        logtext = log.read_text(errors="replace")
        mapped = parse_emu_log(logtext, "Mapped read count")
        unmapped = parse_emu_log(logtext, "Unmapped read count")
        filtered_mapped = parse_emu_log(logtext, "Filtered read count", optional=True) or 0
        if result.returncode:
            # Emu v3.5.1 raises this explicit error for a wholly unmapped library.
            # Never hide other failures or infer zeros from missing log fields.
            if mapped != 0 or mapped + unmapped + filtered_mapped != n or "ValueError: 0 reads mapped" not in logtext:
                raise RuntimeError(f"Emu failed ({result.returncode}) for {sid}; inspect {log}")
            status = "no_mapped_reads"
        else:
            uncertain = parse_emu_log(logtext, "Unclassified mapped read count")
            require_files(out, [sid + "_rel-abundance.tsv"])
            if p["keep_read_assignments"]:
                require_files(out, [sid + "_read-assignment-distributions.tsv"])
            status = "ok" if mapped - uncertain > 0 else "no_classified_reads"
        if mapped + unmapped + filtered_mapped != n or uncertain > mapped:
            raise ValueError(f"Emu read conservation failed for {sid}: input={n}, "
                             f"mapped={mapped}, unmapped={unmapped}, filtered={filtered_mapped}")
    else:
        log.write_text("No reads at Emu input; skipped.\n")
    write_json(r / "metrics" / (sid + ".emu.json"), {
        "emu_input_reads": n, "unmapped_reads": unmapped, "mapped_reads": mapped,
        "filtered_mapped_reads": filtered_mapped, "unclassified_mapped_reads": uncertain,
        "classified_mapped_reads": mapped - uncertain,
        "emu_status": status, "emu_version": v, "minimap2_version": minimap2_version
    })


def build_db(m, cpus):
    p = m["profile"]
    build = m["config"]["kraken_build"]
    db = Path(p["kraken_db"])
    refs = Path(build["reference_dir"])
    refs.mkdir(parents=True, exist_ok=True)
    db.mkdir(parents=True, exist_ok=True)
    if any(db.iterdir()):
        raise ValueError(f"Refusing to build into nonempty database: {db}")
    import hashlib
    import urllib.parse
    import urllib.request
    provenance = []
    for key in ("plastid_url", "mitochondrion_url"):
        url = build[key]
        archive = refs / Path(urllib.parse.urlparse(url).path).name
        if not archive.is_file():
            tmp = archive.with_suffix(".partial")
            urllib.request.urlretrieve(url, tmp)
            tmp.replace(archive)
        flat = archive.with_suffix("")
        tmp = flat.with_suffix(flat.suffix + ".tmp")
        with gzip.open(archive, "rb") as source, tmp.open("wb") as dest:
            shutil.copyfileobj(source, dest)
        tmp.replace(flat)
        h = hashlib.sha256()
        with archive.open("rb") as f:
            for block in iter(lambda: f.read(1024 * 1024), b""):
                h.update(block)
        provenance.append({"url": url, "archive": str(archive), "sha256": h.hexdigest()})
    cmd = ["kraken2-build", "--download-taxonomy", "--db", db]
    if build["download_taxonomy_use_ftp"]:
        cmd.append("--use-ftp")
    command(conda_command(m, "kraken_env", *cmd))
    for entry in provenance:
        flat = Path(entry["archive"]).with_suffix("")
        command(conda_command(m, "kraken_env", "kraken2-build", "--add-to-library", flat, "--db", db))
    command(conda_command(m, "kraken_env", "kraken2-build", "--build", "--threads", cpus, "--db", db))
    require_files(db, ["hash.k2d", "opts.k2d", "taxo.k2d"])
    import datetime
    write_json(db / "build_provenance.json", {"sources": provenance,
               "date_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
               "kraken_version": version(m, "kraken_env", "kraken2", "--version")})


def main():
    m = read_json(sys.argv[1])
    stage = sys.argv[2]
    cpus = int(os.environ.get("SLURM_CPUS_PER_TASK", m["config"]["slurm"]["summary" if stage == "qc_summary" else stage]["cpus"]))
    if stage in ("summary", "qc_summary"):
        from tables import summarize
        summarize(m, include_emu=(stage == "summary"))
        if stage == "qc_summary" or not m["profile"]["emu_enabled"]:
            command(conda_command(m, "nanotools_env", "python", Path(__file__).with_name("plot_qc.py"),
                                  Path(m["run_dir"]) / "tables"))
        if stage == "summary":
            command(conda_command(m, "nanotools_env", "python", Path(__file__).with_name("report_run.py"),
                                  Path(m["run_dir"])))
            (Path(m["run_dir"]) / "COMPLETED").write_text("All requested stages completed successfully.\n")
    elif stage == "db_build":
        build_db(m, cpus)
    else:
        index = int(os.environ["SLURM_ARRAY_TASK_ID"])
        if not 0 <= index < len(m["samples"]):
            raise ValueError("Array index out of range")
        {"qc": qc, "kraken": kraken, "emu": emu}[stage](m, m["samples"][index], cpus)


if __name__ == "__main__":
    main()

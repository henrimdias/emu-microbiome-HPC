"""Shared path, metadata, and file handling for the config-driven workflow."""
import csv
import gzip
import json
import math
import os
import re
from pathlib import Path

CODE_ROOT = Path(__file__).resolve().parents[2]
SAFE_ID = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]*$")
RESERVED = {"tax_id", "species", "genus", "family", "order", "class", "phylum",
            "kingdom", "superkingdom", "domain", "clade", "abundance", "estimated counts"}
FASTQ_EXT = (".fastq", ".fq", ".fastq.gz", ".fq.gz")


def read_json(path):
    with open(path, encoding="utf-8") as f:
        return json.load(f)


def write_json(path, obj):
    path = Path(path)
    tmp = path.with_suffix(path.suffix + ".tmp")
    with tmp.open("w", encoding="utf-8") as f:
        json.dump(obj, f, indent=2, sort_keys=True, allow_nan=False)
        f.write("\n")
    tmp.replace(path)


def resolve(path, root):
    p = Path(os.path.expandvars(str(path))).expanduser()
    return (root / p).resolve() if not p.is_absolute() else p.resolve()


def load_config(path):
    path = Path(path).resolve()
    c = read_json(path)
    # Relative project_root is relative to the configuration file, not cwd.
    root = resolve(c["project_root"], path.parent)
    c["project_root"] = str(root)
    for key in ("metadata", "raw_data", "output_root"):
        c[key] = str(resolve(c[key], root))
    c["kraken_build"]["reference_dir"] = str(resolve(c["kraken_build"]["reference_dir"], root))
    for marker, p in c["markers"].items():
        if not SAFE_ID.fullmatch(marker):
            raise ValueError("Invalid marker: " + marker)
        for key in ("kraken_db", "emu_db"):
            p[key] = str(resolve(p[key], root))
        lo, hi, q = p["min_length"], p["max_length"], p["min_qscore"]
        if not (type(lo) is int and type(hi) is int and 0 < lo <= hi and
                type(q) is int and q >= 0):
            raise ValueError("Invalid length/Q thresholds for " + marker)
        if not (0 <= p["kraken_confidence"] <= 1):
            raise ValueError("Invalid Kraken2 confidence for " + marker)
        if p["count_denominator"] not in ("mapped", "mapped_classified"):
            raise ValueError("count_denominator must be mapped or mapped_classified")
        for key in ("kraken_enabled", "emu_enabled", "keep_read_assignments"):
            if type(p[key]) is not bool:
                raise ValueError(key + " must be true or false")
        for tool in ("kraken", "emu"):
            if p[tool + "_enabled"] and not p[tool + "_db_id"].strip():
                raise ValueError(f"{marker}: document the {tool} database with {tool}_db_id")
    s = c["slurm"]
    for stage in ("qc", "kraken", "emu", "summary", "db_build"):
        if type(s[stage]["cpus"]) is not int or s[stage]["cpus"] < 1:
            raise ValueError(stage + ": cpus must be a positive integer")
        for key in ("time", "mem"):
            if not isinstance(s[stage][key], str) or not s[stage][key]:
                raise ValueError(stage + ": invalid " + key)
    if type(s["max_parallel"]) is not int or s["max_parallel"] < 1:
        raise ValueError("max_parallel must be a positive integer")
    return c


def read_metadata(config):
    path = Path(config["metadata"])
    with path.open(encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        cols = reader.fieldnames or []
        if len(set(cols)) != len(cols) or not {"SampleID", "FASTQ", "Marker", "SampleType"}.issubset(cols):
            raise ValueError("Metadata must be TSV with unique headers: SampleID, FASTQ, Marker, SampleType")
        reserved_qc = {"raw_reads", "filtered_reads", "qc_retained_pct", "warnings",
                       "kraken_enabled", "emu_enabled", "nanoplot_version", "nanofilt_version",
                       "kraken_input_reads", "organelle_removed_reads", "organelle_depleted_reads",
                       "organelle_removed_pct", "kraken_version", "emu_input_reads",
                       "unmapped_reads", "mapped_reads", "filtered_mapped_reads",
                       "unclassified_mapped_reads", "classified_mapped_reads", "emu_status",
                       "emu_version", "minimap2_version", "mapped_pct_of_emu_input", "classified_pct_of_mapped"}
        reserved_qc |= {stage + "_" + metric for stage in ("raw", "filtered")
                        for metric in ("mean_length", "mean_qscore", "median_length",
                                       "median_qscore", "n50", "sd_length", "total_bases", "q10_count", "q10_pct")}
        if reserved_qc.intersection(cols):
            raise ValueError("Metadata column conflicts with QC fields: " +
                             ", ".join(sorted(reserved_qc.intersection(cols))))
        rows = list(reader)
    if not rows:
        raise ValueError("Metadata contains no sample rows")
    seen = set()
    files = set()
    for i, row in enumerate(rows, 2):
        if None in row or any(v is None for v in row.values()):
            raise ValueError(f"Metadata line {i}: incorrect column count")
        for k in ("SampleID", "FASTQ", "Marker", "SampleType"):
            if not row[k] or row[k] != row[k].strip():
                raise ValueError(f"Metadata line {i}: empty or whitespace-padded {k}")
        sid, marker = row["SampleID"], row["Marker"]
        if not SAFE_ID.fullmatch(sid) or sid.lower() in RESERVED:
            raise ValueError(f"Metadata line {i}: invalid/reserved SampleID {sid}")
        if marker not in config["markers"]:
            raise ValueError(f"Metadata line {i}: unknown Marker {marker}")
        if row["SampleType"] not in ("biological", "negative_control", "positive_control", "other"):
            raise ValueError(f"Metadata line {i}: invalid SampleType")
        if (marker, sid) in seen:
            raise ValueError(f"Duplicate SampleID {sid} in {marker}")
        seen.add((marker, sid))
        path = resolve(row["FASTQ"], Path(config["raw_data"]))
        if not path.name.endswith(FASTQ_EXT):
            raise ValueError(f"Metadata line {i}: expected FASTQ extension: {path}")
        if path in files:
            raise ValueError(f"FASTQ is assigned to multiple rows: {path}")
        files.add(path)
        row["FASTQ"] = str(path)
    return cols, rows


def write_table(path, columns, rows, delimiter="\t"):
    with Path(path).open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=columns, delimiter=delimiter, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def require_files(directory, filenames):
    for name in filenames:
        p = Path(directory) / name
        if not p.is_file() or p.stat().st_size == 0:
            raise ValueError(f"Required database file absent/empty: {p}")


def read_count(path):
    """Count/validate standard four-line, demultiplexed ONT FASTQ records."""
    opener = gzip.open if str(path).endswith(".gz") else open
    n = 0
    with opener(path, "rt", encoding="ascii") as f:
        while True:
            h = f.readline()
            if not h:
                break
            seq, plus, qual = f.readline(), f.readline(), f.readline()
            if not h.startswith("@") or not plus.startswith("+") or not seq or not qual:
                raise ValueError(f"Invalid FASTQ record {n + 1}: {path}")
            if len(seq.rstrip("\r\n")) != len(qual.rstrip("\r\n")) or not seq.strip():
                raise ValueError(f"Sequence/quality length mismatch at record {n + 1}: {path}")
            n += 1
    return n

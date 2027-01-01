"""Metadata-driven QC aggregation and conservative integer count reconstruction."""
import csv
import math
from pathlib import Path
from common import read_json, write_table

SPECIAL_TAXA = {"unmapped", "mapped_unclassified", "mapped_filtered", "filtered_mapped"}
METRICS = ["mean_length", "mean_qscore", "median_length", "median_qscore", "n50", "sd_length", "total_bases", "q10_count", "q10_pct"]
COUNT_COLS = ["emu_input_reads", "unmapped_reads", "mapped_reads",
              "filtered_mapped_reads", "unclassified_mapped_reads", "classified_mapped_reads",
              "emu_status", "emu_version", "minimap2_version"]


def pct(n, d):
    return 100 * n / d if d else None


def largest_remainder(values, total):
    """Allocate integer counts exactly; deterministic ties follow sorted tax_id order."""
    if total < 0 or any(not math.isfinite(v) or v < 0 for v in values):
        raise ValueError("Invalid abundance/count")
    denom = sum(values)
    if not denom:
        if total:
            raise ValueError("Cannot allocate positive count across zero relative abundance")
        return [0] * len(values)
    if not math.isclose(denom, 1.0, rel_tol=0, abs_tol=1e-6):
        raise ValueError(f"Abundance does not sum to 1: {denom}")
    raw = [v / denom * total for v in values]
    counts = [math.floor(x) for x in raw]
    remainder = total - sum(counts)
    if not 0 <= remainder <= len(values):
        raise ValueError("Invalid rounding remainder")
    order = sorted(range(len(values)), key=lambda i: (-(raw[i] - counts[i]), i))
    for i in order[:remainder]:
        counts[i] += 1
    if sum(counts) != total:
        raise ValueError("Integer count conservation failed")
    return counts


def read_emu(path, counts):
    """Read only the full Emu table; verify special rows and classified denominator."""
    with open(path, encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        header = reader.fieldnames or []
        if len(header) != len(set(header)) or not {"tax_id", "abundance", "estimated counts"} <= set(header):
            raise ValueError("Invalid Emu table header: " + str(path))
        taxonomy = ["tax_id"] + [x for x in header if x not in ("tax_id", "abundance", "estimated counts")]
        content = {}
        special = {}
        for row in reader:
            if None in row or any(v is None for v in row.values()):
                raise ValueError("Invalid Emu table row: " + str(path))
            tid = row["tax_id"]
            v, e = float(row["abundance"]), float(row["estimated counts"])
            if not math.isfinite(v) or not math.isfinite(e) or v < 0 or e < 0:
                raise ValueError(f"Invalid abundance for {tid}: {path}")
            if tid in SPECIAL_TAXA:
                if tid in special or v != 0:
                    raise ValueError(f"Invalid Emu special row {tid}: {path}")
                special[tid] = e
                continue
            if not tid or tid in content:
                raise ValueError(f"Empty or duplicate tax ID {tid}: {path}")
            classified = counts["classified_mapped_reads"]
            if not math.isclose(e, v * classified, rel_tol=1e-6, abs_tol=1e-6):
                raise ValueError(f"Emu estimated count does not match classified reads for {tid}: {path}")
            content[tid] = ({k: row[k] for k in taxonomy}, v, e)
        for name, expect in (("unmapped", counts["unmapped_reads"]),
                             ("mapped_unclassified", counts["unclassified_mapped_reads"])):
            if name not in special or special[name] != expect:
                raise ValueError(f"Emu {name} row inconsistent with log: {path}")
        if special.get("mapped_filtered", special.get("filtered_mapped", 0)) != counts["filtered_mapped_reads"]:
            raise ValueError("Emu filtered mapped count mismatch: " + str(path))
        total = sum(x[1] for x in content.values())
        classified = counts["classified_mapped_reads"]
        if classified and not math.isclose(total, 1.0, abs_tol=1e-6, rel_tol=0):
            raise ValueError(f"Full Emu abundance sum {total} is not 1: {path}")
        if not classified and total:
            raise ValueError("Nonzero abundance for zero classified reads: " + str(path))
        return taxonomy, content


def build_abundance(m, counts):
    r = Path(m["run_dir"])
    samples = [x["SampleID"] for x in m["samples"]]
    taxonomy = {}
    by_sample = {}
    headers = ["tax_id"]
    # Use database taxonomy for a well-defined header even if every library is empty.
    with (Path(m["profile"]["emu_db"]) / "taxonomy.tsv").open(encoding="utf-8-sig") as f:
        db_headers = next(csv.reader(f, delimiter="\t"))
    if "tax_id" not in db_headers:
        raise ValueError("Emu database taxonomy requires tax_id header")
    headers += [k for k in db_headers if k != "tax_id"]
    if set(headers) & set(samples):
        raise ValueError("A SampleID conflicts with a database taxonomy column")
    denominator_mode = m["profile"]["count_denominator"]
    for sid in samples:
        c = counts[sid]
        path = r / "emu" / sid / (sid + "_rel-abundance.tsv")
        if c["emu_status"] in ("empty_input", "no_mapped_reads"):
            by_sample[sid] = {}
            continue
        h, data = read_emu(path, c)
        if set(h) != set(headers):
            raise ValueError(f"Inconsistent Emu taxonomy columns for {sid}")
        by_sample[sid] = data
        for tid, (tax, _, _) in data.items():
            if tid in taxonomy and taxonomy[tid] != tax:
                raise ValueError(f"Inconsistent taxonomy for tax_id {tid}")
            taxonomy[tid] = tax
    tids = sorted(taxonomy)
    relative = {sid: [by_sample[sid].get(tid, (None, 0, 0))[1] for tid in tids] for sid in samples}
    estimated = {sid: [by_sample[sid].get(tid, (None, 0, 0))[2] for tid in tids] for sid in samples}
    integer = {}
    denom_rows = []
    for sid in samples:
        c = counts[sid]
        target = c["classified_mapped_reads"] if denominator_mode == "mapped_classified" else c["mapped_reads"]
        # No classified taxa: mapped-based allocation is undefined, not fabricated.
        if not c["classified_mapped_reads"] and target:
            raise ValueError(f"{sid}: cannot allocate mapped reads without classified taxa; use mapped_classified")
        integer[sid] = largest_remainder(relative[sid], target)
        denom_rows.append({"SampleID": sid, "count_denominator": denominator_mode,
                           "denominator_reads": target, "reconstructed_sum": sum(integer[sid]),
                           "classified_mapped_reads": c["classified_mapped_reads"]})
    for name, matrix in (("relative_abundance.tsv", relative),
                         ("emu_estimated_counts.tsv", estimated), ("raw_counts.tsv", integer)):
        rows = []
        for i, tid in enumerate(tids):
            row = dict(taxonomy[tid])
            row.update({sid: matrix[sid][i] for sid in samples})
            rows.append(row)
        write_table(r / "tables" / name, headers + samples, rows)
    write_table(r / "tables" / "count_denominators.tsv",
                ["SampleID", "count_denominator", "denominator_reads", "reconstructed_sum",
                 "classified_mapped_reads"], denom_rows)


def summarize(m, include_emu=True):
    r = Path(m["run_dir"])
    p = m["profile"]
    summary, long_qc, counts = [], [], {}
    for sample in m["samples"]:
        sid = sample["SampleID"]
        row = dict(sample)
        q = read_json(r / "metrics" / (sid + ".qc.json"))
        row.update({k: q[k] for k in ("raw_reads", "filtered_reads", "nanoplot_version", "nanofilt_version")})
        row["qc_retained_pct"] = pct(q["filtered_reads"], q["raw_reads"])
        for stage, nkey in (("raw", "raw_reads"), ("filtered", "filtered_reads")):
            metrics = q[stage + "_metrics"]
            row.update({stage + "_" + k: metrics[k] for k in METRICS})
            long_qc.append({"SampleID": sid, "stage": stage, "reads": q[nkey], **metrics})
        row["kraken_enabled"] = p["kraken_enabled"]
        if p["kraken_enabled"]:
            k = read_json(r / "metrics" / (sid + ".kraken.json"))
            if k["kraken_input_reads"] != q["filtered_reads"]:
                raise ValueError(sid + ": QC/Kraken2 count mismatch")
            row.update(k)
            row["organelle_removed_pct"] = pct(k["organelle_removed_reads"], k["kraken_input_reads"])
        else:
            for key in ("kraken_input_reads", "organelle_removed_reads",
                        "organelle_depleted_reads", "organelle_removed_pct", "kraken_version"):
                row[key] = None
        row["emu_enabled"] = p["emu_enabled"]
        if p["emu_enabled"] and include_emu:
            c = read_json(r / "metrics" / (sid + ".emu.json"))
            expect = row["organelle_depleted_reads"] if p["kraken_enabled"] else q["filtered_reads"]
            if c["emu_input_reads"] != expect:
                raise ValueError(sid + ": Emu input count mismatch")
            counts[sid] = c
            row.update(c)
            row["mapped_pct_of_emu_input"] = pct(c["mapped_reads"], c["emu_input_reads"])
            row["classified_pct_of_mapped"] = pct(c["classified_mapped_reads"], c["mapped_reads"])
        else:
            row.update({k: None for k in COUNT_COLS + ["mapped_pct_of_emu_input", "classified_pct_of_mapped"]})
        row["warnings"] = ";".join(
            flag for flag, condition in (
                ("empty_raw", q["raw_reads"] == 0),
                ("empty_after_qc", q["filtered_reads"] == 0),
                ("empty_after_kraken", p["kraken_enabled"] and row["organelle_depleted_reads"] == 0),
                ("no_classified_reads", p["emu_enabled"] and include_emu and row["classified_mapped_reads"] == 0),
            ) if condition)
        if p["emu_enabled"] and not include_emu:
            row["emu_status"] = "pending"
        summary.append(row)
    write_table(r / "tables" / "qc_summary.tsv", list(summary[0]), summary)
    write_table(r / "tables" / "sequencing_summary.csv",
                ["SampleID", "stage", "reads"] + METRICS, long_qc, delimiter=",")
    if p["emu_enabled"] and include_emu:
        write_table(r / "tables" / "summary_counts.tsv", ["SampleID"] + COUNT_COLS,
                    [{"SampleID": sid, **c} for sid, c in counts.items()])
        build_abundance(m, counts)

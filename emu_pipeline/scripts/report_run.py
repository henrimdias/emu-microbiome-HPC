#!/usr/bin/env python3
"""Final run report; exploratory expected-richness curves, no sample exclusions."""
import argparse
import csv
import math
import statistics
from collections import Counter
from pathlib import Path
import platform

from common import read_json, write_table
from tables import largest_remainder

READ_METRICS = [
    "raw_reads", "filtered_reads", "organelle_removed_reads", "organelle_depleted_reads",
    "emu_input_reads", "mapped_reads", "unmapped_reads", "filtered_mapped_reads",
    "unclassified_mapped_reads", "classified_mapped_reads", "no_taxon_assigned_reads",
]
QUARTILES = [("Q25", 0.25), ("Q50", 0.50), ("Q75", 0.75)]


def read_tsv(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def quantile(values, p):
    """Linear interpolation between sorted observations, equivalent to R type 7."""
    if not values:
        return None
    x = sorted(values)
    i = (len(x) - 1) * p
    lo, hi = math.floor(i), math.ceil(i)
    return x[lo] + (i - lo) * (x[hi] - x[lo])


def optional_int(row, key):
    value = row.get(key)
    return int(value) if value not in (None, "") else None


def expected_richness(frequencies, total, depth):
    """Expected observed taxa in a without-replacement draw from integer counts.

    frequencies maps a positive taxon count to the number of taxa with that count.
    Compute P(absent) = C(total-count, depth) / C(total, depth) in log space.
    """
    if not 0 <= depth <= total:
        raise ValueError("Rarefaction depth out of range")
    if not depth or not total:
        return 0.0
    if depth == total:
        return float(sum(frequencies.values()))
    log_denom = math.lgamma(total + 1) - math.lgamma(total - depth + 1)
    return sum(n_taxa * (
        1.0 if depth > total - count else
        -math.expm1(min(0.0, math.lgamma(total - count + 1)
                        - math.lgamma(total - count - depth + 1) - log_denom))
    ) for count, n_taxa in frequencies.items())


def read_statistics(qc, out):
    result = []
    scopes = [("all", qc), ("biological", [r for r in qc if r["SampleType"] == "biological"])]
    for scope, rows in scopes:
        for metric in READ_METRICS:
            values = [optional_int(row, metric) for row in rows]
            v = [x for x in values if x is not None]
            result.append(dict(scope=scope, metric=metric, n_samples=len(rows),
                n_available=len(v), total=sum(v) if v else None,
                mean=statistics.mean(v) if v else None,
                sd=statistics.stdev(v) if len(v) > 1 else None,
                min=min(v) if v else None, q25=quantile(v, .25),
                median=quantile(v, .5), q75=quantile(v, .75),
                max=max(v) if v else None))
    write_table(out / "run_statistics.tsv", list(result[0]), result)
    return result


def software_versions(qc, profile, out):
    rows = []
    for name, column, enabled in (
        ("NanoPlot", "nanoplot_version", True),
        ("NanoFilt", "nanofilt_version", True),
        ("Kraken2", "kraken_version", profile["kraken_enabled"]),
        ("Emu", "emu_version", profile["emu_enabled"]),
        ("Minimap2", "minimap2_version", profile["emu_enabled"]),
    ):
        versions = Counter(row[column] for row in qc if row.get(column))
        if enabled and versions:
            for version, number in sorted(versions.items()):
                rows.append(dict(tool=name, version=version, n_samples=number,
                                 status="recorded" if number == len(qc) and len(versions) == 1
                                 else "check_version_consistency"))
        else:
            rows.append(dict(tool=name, version="", n_samples=0,
                            status="not_recorded" if enabled else "disabled"))
    import matplotlib
    for name, version in (("Python (report)", platform.python_version()),
                          ("matplotlib (report)", matplotlib.__version__)):
        rows.append(dict(tool=name, version=version, n_samples=None, status="recorded"))
    write_table(out / "software_versions.tsv", list(rows[0]), rows)
    return rows


def database_versions(run, profile, out):
    provenance = read_json(run / "database_provenance.json")
    rows = []
    for tool in ("kraken", "emu"):
        enabled = profile[tool + "_enabled"]
        captured = provenance.get(tool, {})
        built = run / (tool + "_build_provenance.json")
        build = read_json(built) if enabled and built.is_file() else {}
        source = profile.get(tool + "_db_source", "") or "; ".join(
            item.get("url", "") for item in build.get("sources", []))
        rows.append(dict(tool=tool, enabled=enabled,
            database_id=captured.get("id", profile.get(tool + "_db_id", "")) if enabled else "",
            source=source if enabled else "",
            release_date=profile.get(tool + "_db_release_date", "") if enabled else "",
            build_date_utc=build.get("date_utc", "") if enabled else "",
            database_path=captured.get("path", "") if enabled else "",
            citation=profile.get(tool + "_db_citation", "") if enabled else "",
            provenance_file=built.name if enabled and built.is_file() else "database_provenance.json" if enabled else ""))
    write_table(out / "database_versions.tsv", list(rows[0]), rows)
    return rows


def citation_list(profile, databases, out):
    rows = [dict(component="Workflow", citation="Dias et al. (2026). Reproducible Emu-Based Workflow for High-Fidelity Soil and Plant Microbiome Profiling on HPC Clusters. Bio-protocol.", doi_or_source="https://doi.org/10.21769/BioProtoc.5577"),
            dict(component="NanoPlot / NanoFilt", citation="De Coster et al. (2018). NanoPack: visualizing and processing long-read sequencing data. Bioinformatics.", doi_or_source="https://doi.org/10.1093/bioinformatics/bty149")]
    if profile["kraken_enabled"]:
        rows.append(dict(component="Kraken2", citation="Wood et al. (2019). Improved metagenomic analysis with Kraken 2. Genome Biology.", doi_or_source="https://doi.org/10.1186/s13059-019-1891-0"))
    if profile["emu_enabled"]:
        rows.append(dict(component="Emu", citation="Curry et al. (2022). Emu: species-level microbial community profiling of full-length 16S rRNA Oxford Nanopore sequencing data. Nature Methods.", doi_or_source="https://doi.org/10.1038/s41592-022-01520-4"))
        rows.append(dict(component="Minimap2", citation="Li (2018). Minimap2: pairwise alignment for nucleotide sequences. Bioinformatics.", doi_or_source="https://doi.org/10.1093/bioinformatics/bty191"))
    for db in databases:
        if db["enabled"]:
            rows.append(dict(component=db["tool"] + " database",
                             citation=db["citation"] or "NOT RECORDED: cite the actual database release/source",
                             doi_or_source=db["source"]))
    write_table(out / "citations.tsv", list(rows[0]), rows)
    return rows


def rarefaction(qc, tables, out):
    """Use classified-depth integer reconstruction, even in mapped compatibility mode."""
    ids = [r["SampleID"] for r in qc]
    bio = [r for r in qc if r["SampleType"] == "biological"]
    depth = {r["SampleID"]: int(r["classified_mapped_reads"]) for r in qc}
    positives = [depth[r["SampleID"]] for r in bio if depth[r["SampleID"]] > 0]
    cuts = [(label, math.ceil(q) if q is not None else None)
            for label, p in QUARTILES for q in [quantile(positives, p)]]
    vectors = {sid: [] for sid in ids}
    with (tables / "relative_abundance.tsv").open(encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            for sid in ids:
                vectors[sid].append(float(row[sid]))
    cut_rows, members, curves = [], [], []
    for label, cutoff in cuts:
        included = 0
        for row in qc:
            sid = row["SampleID"]
            if row["SampleType"] != "biological":
                reason = "nonbiological_not_assessed"
            elif not depth[sid]:
                reason = "zero_classified_reads"
            elif cutoff is None or depth[sid] < cutoff:
                reason = "below_cutoff"
            else:
                reason = "included"
                included += 1
            members.append(dict(cutoff=label, depth_reads=cutoff, SampleID=sid,
                SampleType=row["SampleType"], classified_reads=depth[sid],
                included=(reason == "included"), reason=reason))
        cut_rows.append(dict(cutoff=label, depth_reads=cutoff, n_biological=len(bio),
            n_positive_depth=len(positives), n_included=included,
            n_excluded=len(bio)-included, n_nonbiological_not_assessed=len(qc)-len(bio)))
    for row in bio:
        sid = row["SampleID"]
        total = depth[sid]
        if not total:
            continue
        freq = Counter(n for n in largest_remainder(vectors[sid], total) if n)
        steps = {total * i // 40 for i in range(41)}
        steps.update(cutoff for _, cutoff in cuts if cutoff is not None and cutoff <= total)
        for d in sorted(steps):
            curves.append(dict(SampleID=sid, depth_reads=d,
                               expected_richness=expected_richness(freq, total, d)))
    write_table(out / "rarefaction_cutoffs.tsv", list(cut_rows[0]), cut_rows)
    write_table(out / "rarefaction_membership.tsv",
                ["cutoff","depth_reads","SampleID","SampleType","classified_reads","included","reason"], members)
    write_table(out / "rarefaction_curves.tsv", ["SampleID","depth_reads","expected_richness"], curves)
    plot_rarefaction(curves, cut_rows, members, out)
    return cut_rows


def plot_rarefaction(curves, cuts, members, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    by_sample = {}
    for row in curves:
        by_sample.setdefault(row["SampleID"], []).append((row["depth_reads"], row["expected_richness"]))
    colors = ["#2b8cbe", "#7b3294", "#e08214"]
    with PdfPages(out / "rarefaction.pdf") as pdf:
        for selected in [None] + cuts:
            fig, ax = plt.subplots(figsize=(10, 6))
            allowed = {r["SampleID"] for r in members if selected and
                       r["cutoff"] == selected["cutoff"] and r["included"]}
            for sid, points in by_sample.items():
                xs, ys = zip(*points)
                ax.plot(xs, ys, color="#287d67" if selected is None or sid in allowed else "#b9b9b9",
                        alpha=.60, linewidth=1)
            for i, c in enumerate(cuts):
                if c["depth_reads"] is not None and (selected is None or c == selected):
                    ax.axvline(c["depth_reads"], color=colors[i], linestyle="--",
                               label=f'{c["cutoff"]}: {c["depth_reads"]:,} reads; {c["n_included"]} included / {c["n_excluded"]} excluded')
            if not by_sample:
                ax.text(.5, .5, "No positive-depth biological samples", transform=ax.transAxes, ha="center")
            if ax.get_legend_handles_labels()[0]:
                ax.legend(fontsize=8, loc="best")
            ax.set_title("Expected rarefaction" if selected is None else
                         f'Expected rarefaction — {selected["cutoff"]} (green: eligible; grey: below cutoff)')
            ax.set_xlabel("Classified reads sampled")
            ax.set_ylabel("Expected observed taxon richness")
            fig.text(.5, .015, "Exploratory curves from reconstructed Emu counts; no samples removed from the original tables.",
                     ha="center", fontsize=8)
            fig.tight_layout(rect=(0, .035, 1, 1))
            pdf.savefig(fig)
            plt.close(fig)


def markdown_table(rows, keys):
    def cell(value):
        if value is None or value == "":
            return "NA"
        if isinstance(value, float):
            return f"{value:,.2f}"
        return str(value).replace("|", "\\|").replace("\n", " ")
    return "\n".join(["| " + " | ".join(keys) + " |",
                      "| " + " | ".join(["---"] * len(keys)) + " |"] +
                     ["| " + " | ".join(cell(row.get(k)) for k in keys) + " |" for row in rows])


def generate(run):
    run = Path(run).resolve()
    m = read_json(run / "manifest.json")
    p = m["profile"]
    qc = read_tsv(run / "tables/qc_summary.tsv")
    if not qc or [r["SampleID"] for r in qc] != [s["SampleID"] for s in m["samples"]]:
        raise ValueError("QC summary does not match frozen manifest")
    if p["emu_enabled"] and any(r.get("classified_mapped_reads", "") == "" for r in qc):
        raise ValueError("Final Emu metrics are not yet available")
    for row in qc:
        n, assigned = optional_int(row, "emu_input_reads"), optional_int(row, "classified_mapped_reads")
        row["no_taxon_assigned_reads"] = None if n is None or assigned is None else n - assigned
    out = run / "report"
    out.mkdir(exist_ok=True)
    write_table(out / "read_counts_by_sample.tsv",
                ["SampleID", "SampleType"] + READ_METRICS,
                [{k: r.get(k) for k in ["SampleID", "SampleType"] + READ_METRICS} for r in qc])
    stats = read_statistics(qc, out)
    versions = software_versions(qc, p, out)
    databases = database_versions(run, p, out)
    citations = citation_list(p, databases, out)
    cuts = rarefaction(qc, run / "tables", out) if p["emu_enabled"] else []
    sample_types = Counter(row["SampleType"] for row in qc)
    revision = (run / "git_revision.txt").read_text().strip()
    lines = [
        "# Microbiome workflow — final run summary", "",
        f"- Marker: {m['marker']}", f"- Run: {run.name}", f"- Workflow revision: {revision}",
        f"- Total sample libraries: {len(qc)}",
        *(f"  - {k}: {v}" for k, v in sorted(sample_types.items())),
        f"- QC: {p['min_length']}–{p['max_length']} bp; Q ≥ {p['min_qscore']}",
        f"- Kraken2: {'enabled; confidence ' + str(p['kraken_confidence']) if p['kraken_enabled'] else 'disabled'}",
        f"- Emu: {'enabled' if p['emu_enabled'] else 'disabled'}",
        "", "## Read counts", "",
        "All libraries (including controls); see run_statistics.tsv for biological-only statistics, quartiles, and sample SD. NA means unavailable or a disabled stage, not zero.", "",
        markdown_table([r for r in stats if r["scope"] == "all"],
                       ["metric","n_available","total","mean","sd","min","median","max"]),
        "", "No taxon assigned = Emu input minus classified mapped reads (includes unmapped, Emu-filtered and unclassified mapped reads). Unclassified mapped is separately reported. Kraken2 removed/depleted metrics are NA when bypassed.",
        "", "## Software versions", "", markdown_table(versions, ["tool","version","n_samples","status"]),
        "", "## Reference databases", "", markdown_table(databases, ["tool","enabled","database_id","release_date","build_date_utc","source"]),
        "", "Unrecorded release dates are NA; a local database build date is not a database release date. See database_versions.tsv and frozen database provenance.",
        "", "## Citations", "", markdown_table(citations, ["component","citation","doi_or_source"]),
        "", "## Rarefaction and depth sensitivity", ""
    ]
    if cuts:
        lines += ["Expected observed taxon richness under sampling without replacement, using classified-read integer reconstructions of Emu relative abundances. This is an approximation based on estimated counts, not read-level resampling.",
                  "", "Q25/Q50/Q75 are computed from positive classified depths of biological samples (linear quantiles, rounded up); zero-depth biological samples are excluded at every cutoff. Controls and other nonbiological libraries are reported separately. No sample is removed automatically. Tied cutoffs are retained.",
                  "", markdown_table(cuts, ["cutoff","depth_reads","n_biological","n_included","n_excluded","n_nonbiological_not_assessed"]),
                  "", "[Rarefaction PDF](rarefaction.pdf) · [Sample eligibility](rarefaction_membership.tsv) · [Curve data](rarefaction_curves.tsv)"]
    else:
        lines += ["Not applicable: Emu is disabled."]
    (out / "RUN_SUMMARY.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_dir", type=Path)
    generate(parser.parse_args().run_dir)

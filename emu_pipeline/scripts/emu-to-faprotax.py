#!/usr/bin/env python3
"""Export classified 16S relative abundance for FAPROTAX, using exact metadata IDs."""
import argparse
import csv
from collections import defaultdict
from pathlib import Path
from common import write_table

ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument("run_dir", type=Path, help="Completed 16S run directory")
ap.add_argument("--include-controls", action="store_true")
args = ap.parse_args()
r = args.run_dir
if not (r / "COMPLETED").is_file():
    ap.error("Run is not marked complete")
with (r / "metadata.tsv").open() as f:
    meta = list(csv.DictReader(f, delimiter="\t"))
if not meta or any(x["Marker"] != "16S" for x in meta):
    ap.error("FAPROTAX is intended for prokaryotic profiles, not ITS")
samples = [x["SampleID"] for x in meta if args.include_controls or x["SampleType"] == "biological"]
if not samples:
    ap.error("No selected samples")
rank = ["superkingdom", "phylum", "class", "order", "family", "genus"]
lineages = defaultdict(lambda: [0.0] * len(samples))
with (r / "tables/relative_abundance.tsv").open() as f:
    table = csv.DictReader(f, delimiter="\t")
    if not set(rank + samples).issubset(table.fieldnames or []):
        ap.error("Missing required taxonomy ranks or metadata IDs")
    for row in table:
        lineage = ";".join(row[x] for x in rank)
        for i, sid in enumerate(samples):
            lineages[lineage][i] += float(row[sid])
write_table(r / "tables/faprotax_relative_abundance.tsv", ["taxonomy"] + samples,
            [{"taxonomy": lineage, **dict(zip(samples, values))}
             for lineage, values in sorted(lineages.items())])

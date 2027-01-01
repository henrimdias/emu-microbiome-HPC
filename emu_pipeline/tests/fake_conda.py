#!/usr/bin/env python3
"""Test double: simulates tool I/O only, not biological algorithms."""
import csv
import gzip
import os
import sys
from pathlib import Path

assert sys.argv[1:4] == ["run", "--no-capture-output", "-n"]
tool, *a = sys.argv[5:]
def arg(flag):
    return a[a.index(flag) + 1]
def fastq(p):
    opener = gzip.open if str(p).endswith(".gz") else open
    with opener(p, "rt") as f:
        return list(zip(f, f, f, f))

if "--version" in a:
    print("emu v3.5.1" if tool == "emu" else tool + " test-double")
elif tool == "NanoPlot":
    reads = fastq(arg("--fastq"))
    n = len(reads)
    assert n
    lengths = [len(r[1].strip()) for r in reads]
    o = Path(arg("--outdir"))
    o.mkdir(parents=True, exist_ok=True)
    (o / "NanoStats.txt").write_text(f"Mean read length: {sum(lengths)/n:.1f}\n"
     f"Number of reads: {n:,}\nMean read quality: 20.0\nMedian read length: {lengths[0]}\n"
     f"Median read quality: 20.0\nRead length N50: {max(lengths)}\nSTDEV read length: 0.0\n")
elif tool == "NanoFilt":
    lo, hi = int(arg("--length")), int(arg("--maxlength"))
    q = int(arg("-q"))
    for h, seq, plus, qual in zip(sys.stdin, sys.stdin, sys.stdin, sys.stdin):
        # Simple constant-Q fixture check, not the real NanoFilt quality algorithm.
        if lo <= len(seq.strip()) <= hi and min(ord(ch)-33 for ch in qual.strip()) >= q:
            sys.stdout.write(h+seq+plus+qual)
elif tool == "kraken2":
    reads = fastq(a[-1])
    with open(arg("--unclassified-out"), "w") as kept, open(arg("--classified-out"), "w") as removed, open(arg("--output"), "w") as cls:
        for r in reads:
            flag = "C" if "organelle" in r[0] else "U"
            (removed if flag == "C" else kept).write("".join(r))
            cls.write(f"{flag}\t{r[0].strip()[1:]}\t0\t{len(r[1].strip())}\t0\n")
    Path(arg("--report")).write_text("test report\n")
elif tool == "emu":
    reads = fastq(a[-1])
    unmapped = sum("unmapped" in r[0] for r in reads)
    mapped = len(reads)-unmapped
    uncertain = sum("uncertain" in r[0] for r in reads)
    print("Unmapped read count:", unmapped)
    print("Mapped read count:", mapped)
    if mapped == 0:
        print("ValueError: 0 reads mapped")
        sys.exit(1)
    print("Unclassified mapped read count:", uncertain)
    sid = arg("--output-basename")
    out = Path(arg("--output-dir"))
    with (out / (sid + "_rel-abundance.tsv")).open("w") as f:
        f.write("tax_id\tabundance\tspecies\tgenus\testimated counts\n")
        with (Path(arg("--db")) / "taxonomy.tsv").open() as tax:
            rows = list(csv.DictReader(tax, delimiter="\t"))
        for row, val in zip(rows, (0.6,0.4)):
            tid, species, genus = row["tax_id"], row["species"], row["genus"]
            f.write(f"{tid}\t{val}\t{species}\t{genus}\t{val*(mapped-uncertain)}\n")
        f.write(f"unmapped\t0\t\t\t{unmapped}\nmapped_unclassified\t0\t\t\t{uncertain}\n")
    if "--keep-read-assignments" in a:
        (out / (sid + "_read-assignment-distributions.tsv")).write_text("fixture\n")
elif tool == "python":
    os.execv(sys.executable, [sys.executable, *a])
else:
    raise AssertionError(tool)

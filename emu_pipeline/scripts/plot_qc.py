"""Create per-metric, paginated raw vs filtered QC plots using NanoTools env."""
import sys
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import pandas as pd

out = Path(sys.argv[1])
df = pd.read_csv(out / "sequencing_summary.csv", dtype={"SampleID": str})
with PdfPages(out / "QC_summary_plots.pdf") as pdf:
    for metric, label in (("reads", "Number of reads"), ("mean_length", "Mean length (bp)"),
                          ("mean_qscore", "Mean Q-score"), ("n50", "Read length N50 (bp)")):
        wide = df.pivot(index="SampleID", columns="stage", values=metric).reindex(
            index=df.SampleID.drop_duplicates(), columns=["raw", "filtered"])
        for start in range(0, len(wide), 25):
            subset = wide.iloc[start:start+25]
            fig, ax = plt.subplots(figsize=(max(8, len(subset)*0.45), 5))
            subset.plot.bar(ax=ax, color=["#778899", "#287d67"])
            ax.set_ylabel(label)
            ax.set_xlabel("Sample ID")
            fig.tight_layout()
            pdf.savefig(fig)
            plt.close(fig)

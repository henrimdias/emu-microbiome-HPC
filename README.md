# Emu microbiome HPC workflow

**Configuration-driven processing of Oxford Nanopore full-length amplicon reads on SLURM clusters.**

This repository implements the computational workflow described by Dias et al. (2026), from base-called and demultiplexed FASTQ files to taxonomic abundance tables. It integrates NanoPlot, NanoFilt, Kraken2 organelle depletion, and Emu taxonomic profiling. It does not perform basecalling, demultiplexing, primer trimming, chimera removal, or statistical inference automatically.

> **Published protocol:** [Bio-protocol 16(2), e5577](https://doi.org/10.21769/BioProtoc.5577) · [Archived pipeline v1.0.2](https://doi.org/10.5281/zenodo.17764933)
>
> **Version 2.0.0** is the configuration-driven release. The archived publication release remains unchanged. The 16S workflow follows the published stages, with documented corrections in sample matching and count reconstruction. Both 16S and ITS use the same automated NanoTools → optional Kraken2 → Emu workflow, with marker-specific databases and length filters. Both markers have been tested end to end with real ONT data on a SLURM HPC cluster. ITS is an extension of the original 16S protocol, and operational testing does not establish taxonomic accuracy.

## Workflow

```mermaid
flowchart TD
    A["config.json + metadata.tsv + demultiplexed FASTQ"] --> B["Preflight and SLURM submission"]
    B --> C["NanoPlot: raw reads"]
    C --> D["NanoFilt: marker-specific Q and length"]
    D --> E["NanoPlot: filtered reads"]
    E --> F{"Kraken2 organelle depletion enabled?"}
    F -->|Yes| G["Kraken2: retain unclassified reads"]
    F -->|No| H["QC summary and read retention"]
    G --> H
    H --> I{"Emu enabled?"}
    I -->|Yes| J["Emu: taxonomy and mapping per sample"]
    J --> K["Final QC + relative + estimated integer read counts"]
    I -->|No| L["QC-only outputs"]
    K --> M["Optional ecological and functional analyses"]
```

**One configuration file, one metadata table, one command per marker.** All sample processing jobs are launched automatically with SLURM dependencies. A failed upstream job prevents dependent stages from proceeding.

## Quick start

### 1. Clone and create the working files

Clone the repository on your HPC login node. For reproducible analyses, use a specific release (for example, add `--branch v2.0.0` to `git clone`) and retain the recorded workflow revision.

```bash
git clone https://github.com/henrimdias/emu-microbiome-HPC.git
cd emu-microbiome-HPC

cp config.example.json config.json
cp emu_pipeline/examples/metadata.tsv metadata.tsv
mkdir -p data/raw databases
```

The repository includes `config.example.json` as a template; the first `cp` command creates your local `config.json`, which the launcher uses. Do this only on first setup: do not overwrite an existing `config.json` or `metadata.tsv` when pulling updates. The example metadata contains **illustrative** FASTQ paths; replace the rows with your real samples. The input FASTQ files and databases are not included. Use a suitable project/scratch filesystem with enough space for reads, alignments, reports, and database storage. If scratch is purged, preserve final tables and provenance in persistent storage.

### 2. Install the software environments (once)

Requirements: Linux, SLURM (`sbatch`, `squeue`, `sacct`), Python ≥3.8 on the login and compute nodes, Conda (or Mamba) available on the cluster. Load your cluster's Conda module beforehand, if required. The submission Python executable and the Conda installation must be accessible from compute nodes.

```bash
conda env create -f emu_pipeline/yml_files/nanotools_env.yml
conda env create -f emu_pipeline/yml_files/preemu_env.yml
conda env create -f emu_pipeline/yml_files/emu_env.yml
```

The primary tool versions in the YAMLs are NanoPlot 1.44.1, NanoFilt 2.8.0, NanoStat 1.6.0 and Emu 3.5.1. Kraken2 and remaining dependency versions are recorded by the jobs; the YAML files are not platform-specific lockfiles. If you already have these environments, edit their names in the config instead of recreating them. Use strict channel priority if recommended by your site. For reproducibility, export tested environments (e.g., `conda list --explicit`) on your HPC after a successful run.

### 3. Edit one configuration file

Edit **`config.json`**; do not edit individual SLURM or Python scripts. Keep all configuration keys in place, even when leaving optional values empty. Project paths are relative to `project_root`, or can be absolute. The default `project_root: "."` resolves to the directory containing the config file, so cloning into a different directory does not require path changes. For an external data workspace, set `project_root` to its absolute path once. The software code is located relative to the launcher regardless of the data location.

| Section | What to configure |
|---|---|
| `project_root`, `metadata`, `raw_data`, `output_root` | Project location, metadata, FASTQ and results |
| `conda` | Conda executable (name on PATH or full path), environment names |
| `slurm` | Account, partition, QoS, optional email, CPUs, memory, time and concurrent array tasks |
| `markers.16S` / `markers.ITS` | Filter thresholds, enabled stages, database paths and provenance, Emu version and count denominator |
| `kraken_build` | Reference archives and taxonomy download option; used only for the one-time DB build |

**Configure SLURM before submitting any job, including a database build.** On the HPC login node, list the available partitions:

```bash
sinfo -s
```

A partition name ending in `*` indicates a cluster default. If there is no default, set `slurm.partition` in `config.json` to a partition that your account can use (for example, `compute` **only if that partition exists on your cluster**). Set `slurm.account` and `slurm.qos` when required by your site. Blank values omit the corresponding submission flags; they work only when the scheduler or submission environment provides suitable defaults. A blank email omits mail notifications.

When `sinfo` is available and reports no default partition, the launcher stops before creating a run or calling `sbatch`, unless a partition is explicitly configured or supplied via `SBATCH_PARTITION`. If `sinfo` cannot be queried, the scheduler remains the final authority. Resources in the example are starting estimates; check the selected partition's memory, CPU and wall-time limits.

#### Marker-specific settings

| Setting | 16S default | ITS default |
|---|---:|---:|
| Minimum read length (bp) | 1,000 | 500 |
| Maximum read length (bp) | 1,850 | 1,500 |
| Minimum Q-score (integer) | 12 | 12 |
| Kraken2 organelle depletion | Enabled by default (optional) | Disabled by default (optional) |
| Kraken2 confidence (when enabled) | 0.60 | 0.60 |
| Emu taxonomic assignment | Enabled | Enabled |
| Reference DB | 16S database | Only an independently validated fungal ITS DB |

Both markers use Q ≥ 12 by default. This is a stricter QC setting than the Q ≥ 10 described in the published 16S protocol; record which threshold was used. The 16S length window and Kraken2 confidence follow the published protocol. The ITS bounds are an **editable example**, not universally appropriate for variable-length ITS amplicons; validate them against your primer set (e.g., ITS1F/ITS4), raw length distribution and controls. Emu runs by default for both markers, using each profile's own `emu_db` and `emu_db_id` (e.g., an Emu-formatted UNITE fungal ITS database). Do not assume that bacterial 16S validation transfers to ITS.

**Organelle removal is optional.** For 16S datasets with possible plant organelle contamination, retain `markers.16S.kraken_enabled: true`; if depletion is unnecessary, set it to `false`. ITS bypasses Kraken2 by default; enable it only if justified by the sample type and reference database. Whenever Kraken2 is enabled, the default confidence is 0.60. When bypassed, the complete NanoFilt-filtered read set is passed to Emu, Kraken2 outputs are not created, and its QC fields remain blank (not zero contamination).

`keep_read_assignments` is enabled by default. Read-level distribution files can be large; disable only if you do not need them.

### 4. Prepare reference databases (once)

**Kraken2:** The database must contain only the organelle reference sequences you intend to remove. **Do not use a standard microbial Kraken2 database** here: the workflow removes every read Kraken2 classifies. Point `kraken_db` to an existing, appropriate database containing `hash.k2d`, `opts.k2d`, and `taxo.k2d`. If building from the published RefSeq source archives, configure the destination and source URLs, then validate the submission plan and submit:

```bash
python3 run_pipeline.py --marker 16S --build-kraken --dry-run
python3 run_pipeline.py --marker 16S --build-kraken
```

A database-only run reports `Samples: 0` because it does not require a sample sheet or read files. If an appropriate Kraken2 DB already exists, reuse it instead of building again; if Kraken2 is disabled, skip this step.

This submits a separate database build job; wait for it to complete successfully before analysis. It downloads the specified plastid and mitochondrion archives, downloads NCBI taxonomy, adds both libraries, builds the database, and writes reference hashes and build information. Network access on compute nodes is required. On clusters that prohibit downloads on compute nodes, prepare the database through the site-approved procedure or reuse a verified shared database. The provided RefSeq archive URLs match the original scripts; verify their contents and organism scope before claiming a Viridiplantae-only database. The builder refuses to overwrite a nonempty database.

**Emu:** Prepare a compatible, versioned 16S database for the 16S profile and an Emu-formatted fungal ITS database for the ITS profile. Download available reference databases from the [official OSF repository](https://osf.io/56uf7/) or prepare a custom database using [Emu's instructions](https://github.com/treangenlab/emu/tree/v3.5.1). Each configured `emu_db` directory must directly contain:

```text
species_taxid.fasta
taxonomy.tsv
```

Record the exact database release/source in `emu_db_id` and `kraken_db_id`. Database paths may point to external shared storage. Do not mix a fungal ITS database with 16S samples.

### 5. Prepare the sample sheet

Use a UTF-8, tab-separated file (TSV), one row per **demultiplexed sample per marker**, without an extra index column. Required headers are case sensitive.

| Column | Purpose |
|---|---|
| `SampleID` | Exact ID used in every output; unique within a marker. Use letters, digits, dots, underscores or hyphens; start with a letter or digit. |
| `FASTQ` | Actual filename/path, relative to `raw_data` or absolute. Supported: `.fastq`, `.fq`, and gzip variants. |
| `Marker` | `16S` or `ITS` (matching a configured profile). |
| `SampleType` | `biological`, `negative_control`, `positive_control`, or `other`. |

Include experimental-design columns, such as `Group`, `Treatment`, `Block`, `Site`, `Timepoint`, `SampleCompartment`, or `Run`, as appropriate. The core pipeline preserves all of them; it does not infer or test the experimental design. For example:

| SampleID | FASTQ | Marker | SampleType | Group | Block |
|---|---|---|---|---|---|
| Soil_A01 | run1/barcode01.fastq.gz | 16S | biological | Control | 1 |
| Soil_B01 | run1/barcode02.fastq.gz | 16S | biological | Drought | 1 |
| PCR_blank | run1/barcode03.fastq.gz | 16S | negative_control | Blank | NA |
| Soil_A01 | its_run/barcode01.fastq.gz | ITS | biological | Control | 1 |

See [metadata example](emu_pipeline/examples/metadata.tsv). Sample names do not have to match barcode names; the mapping is explicit. The same biological sample ID can occur once per marker; 16S and ITS are processed in separate outputs. If multiple sequencing files belong to a single sample and marker, explicitly concatenate the relevant demultiplexed streams before creating its row; retain the original files and document the relationship. Do not reuse the same file in multiple rows. Keep controls in the sample sheet so low-depth or empty libraries remain visible in QC; never infer biological absence from zero reads alone.

### 6. Validate and run

```bash
# Preflight: validates metadata, checks selected input files and database files,
# shows the generated array sizes/resources, and submits nothing.
python3 run_pipeline.py --marker 16S --dry-run

# Submit the complete 16S workflow
python3 run_pipeline.py --marker 16S --run-id experiment_01

# ITS: same processing stages and marker-specific database; no Kraken2 by default
python3 run_pipeline.py --marker ITS --run-id experiment_01

# Optional pilot: NanoTools plus Kraken2 (if enabled), but no Emu
python3 run_pipeline.py --marker 16S --run-id qc_pilot --qc-only
```

The launcher submits separate array jobs for NanoTools, optional Kraken2, and Emu for both markers (unless QC-only mode or Emu is explicitly disabled). The array bounds come from the selected metadata rows, not the number of files in a directory. Each subsequent job uses an `afterok` dependency. QC is consolidated before Emu; final tables are regenerated with Emu metrics after all taxonomy tasks finish. No jobs are submitted for markers not selected. For each run, the launcher freezes the config, selected metadata rows, job IDs and worker code.

Monitor the job IDs shown at submission:

```bash
squeue -u "$USER"
sacct -j JOB_ID --format=JobID,State,Elapsed,MaxRSS,ExitCode
```

Check the run's `logs/` directory and `jobs.json`. A `COMPLETED` file indicates that all requested stages and summary outputs finished successfully; it does **not** establish biological quality. The pipeline never overwrites a run directory: choose a new run ID when rerunning. To stop or recover from a failed run, consult [troubleshooting](emu_pipeline/docs/VALIDATION.md).

## Project and result organization

Only code, examples, documentation and configuration templates are tracked in Git. Working directories are generated as needed and excluded by `.gitignore` (the default local locations).

```text
emu-microbiome-HPC/
├── run_pipeline.py
├── config.example.json
├── config.json                    # your local configuration
├── metadata.tsv                   # your sample manifest
├── data/raw/                      # your demultiplexed FASTQ
├── databases/                     # local or shared reference DBs
├── emu_pipeline/
│   ├── scripts/                   # active stages + optional downstream tools
│   ├── yml_files/                 # Conda environments
│   ├── examples/                  # example metadata
│   ├── tests/                     # synthetic integration tests
│   ├── docs/                      # validation and migration notes
│   └── legacy/                    # original manual execution scripts
└── runs/<marker>/<run-id>/
    ├── manifest.json              # resolved paths, settings, exact sample rows
    ├── config.original.json
    ├── metadata.tsv               # selected rows, resolved FASTQ paths
    ├── metadata.original.tsv
    ├── database_provenance.json
    ├── git_revision.txt
    ├── jobs.json
    ├── workflow_code/             # frozen scripts
    ├── logs/                      # per-stage / array task logs
    ├── qc/{raw,filtered}/         # per-sample NanoPlot reports
    ├── filtered/                  # QC-filtered FASTQ.gz
    ├── kraken/                    # only if Kraken2 enabled: reports/classifications
    ├── organelle_depleted/        # only if Kraken2 enabled: retained FASTQ
    ├── emu_input/                 # only if Kraken2 bypassed: plain QC-filtered FASTQ
    ├── emu/                       # full Emu results and logs per sample
    ├── metrics/                   # per-sample intermediate JSON summaries
    ├── tables/                    # consolidated outputs
    ├── report/                    # final run report and depth sensitivity
    └── COMPLETED                  # only after successful final aggregation
```

## Output tables

| File in `tables/` | Contents |
|---|---|
| `qc_summary.tsv` | One row per sample; metadata, raw and QC-filtered reads and metrics, Kraken2 counts, retention, Emu counts and QC flags. Emu status is pending before taxonomy completes. |
| `sequencing_summary.csv` | Long-format raw/filtered NanoPlot summary (mean/median length and Q, N50, read count, length SD, total bases and Q10 metrics when reported). |
| `QC_summary_plots.pdf` | Paginated raw vs filtered comparisons. |
| `summary_counts.tsv` | Emu input, mapped, unmapped, filtered mapped if reported, unclassified mapped, classified mapped, status and version. |
| `relative_abundance.tsv` | Taxonomy (keyed by exact tax ID) × sample IDs; unthresholded Emu relative abundance fractions (0–1). |
| `emu_estimated_counts.tsv` | Emu's original model-based fractional counts for classified taxa. |
| `raw_counts.tsv` | Reconstructed integer **estimated read counts**, for compatible downstream methods. |
| `count_denominators.tsv` | Denominator mode, target count, integer sum and classified count for each sample. |

Emu-specific files are generated only when Emu is enabled. **These are not absolute microbial abundances** (cells, biomass, or copies per gram of soil). PCR, copy number, extraction and sequencing biases remain. Independent quantitative measurements are required for absolute microbial abundance.

### Count denominator and read conservation

For the unthresholded Emu output, `classified_mapped_reads = mapped_reads − unclassified_mapped_reads`. The pipeline uses the classified denominator by default because Emu's taxon-specific proportions and native estimated counts refer to this pool. It separately keeps mapped, unmapped, and unclassified counts in the QC tables. Reads not assigned to a taxon are not assigned fictional taxonomy.

For each sample, integer counts are reconstructed with largest-remainder rounding:

```text
estimated_read_count[taxon] = relative_abundance[taxon] × denominator_reads
sum(integer_counts) = denominator_reads
```

To reproduce the *mapped-read* convention described in the original workflow, set `count_denominator` to `mapped`. This allocates all mapped reads proportionally to the classified taxa, including uncertainty. It should be reported explicitly; if no classified taxa exist for a sample with mapped reads, this mode fails rather than inventing a profile. Native Emu estimates are unchanged in either mode.

A full Emu profile (not a thresholded output) must sum to 1 for a nonzero classified library. The script validates read conservation across stages; it does not rescale a partial or thresholded taxonomic profile. Empty or successfully identified wholly unmapped libraries remain in metadata and count tables as zero columns with explicit status. Unexplained tool failures are never treated as zero reads.

## Final run report

The final job automatically writes a self-contained summary under `report/` for each marker/run, before marking the run complete.

| File | Contents |
|---|---|
| `RUN_SUMMARY.md` | Sample totals, QC settings, sequencing statistics, recorded software and database versions, citation checklist, and depth sensitivity results. |
| `read_counts_by_sample.tsv` | All stage read counts, including total reads without a taxon assignment. |
| `run_statistics.tsv` | Number of available samples, total, mean, sample SD, minimum, Q25, median, Q75 and maximum for each count metric (all libraries and biological samples separately). |
| `software_versions.tsv` | NanoPlot, NanoFilt, Kraken2, Emu and Minimap2 versions reported during execution, plus report Python/matplotlib versions; inconsistent versions are flagged. |
| `database_versions.tsv` | Database identity/source, declared release date, local build date if available, and citation information. |
| `citations.tsv` | Citations for the workflow and enabled tools, plus database-specific citation fields. |
| `rarefaction.pdf` | Expected observed taxon richness curves and Q25/Q50/Q75 sequencing-depth scenarios. |
| `rarefaction_cutoffs.tsv` | Threshold in classified reads and counts of biological samples included/excluded at each cutoff. |
| `rarefaction_membership.tsv` | Sample IDs, cutoff eligibility and reason (including controls not assessed). |
| `rarefaction_curves.tsv` | Curve coordinates, for reproducible plotting. |

In each marker profile, set the existing `emu_db_id` and `kraken_db_id` to the actual release identifiers and optionally fill `*_db_release_date`, `*_db_source`, and `*_db_citation` for the databases used. Unknown information is left blank (NA in the report); a local build timestamp is not a reference release date. Never identify an unverified database from its folder name. The run snapshots the declared metadata and available build provenance. Older config files without the new optional fields still work.

Reads without a taxon assignment are reported as Emu input minus classified mapped reads; unmapped, Emu-filtered and unclassified mapped categories are also recorded separately. Kraken2-specific counts remain NA if the stage was bypassed.

**Rarefaction is exploratory, not automatic filtering.** Expected observed richness is computed without replacement using analytically evaluated hypergeometric probabilities from integer reconstructions of Emu's classified-read abundances, regardless of the abundance-table denominator mode. These are model-based estimates, not observed read-level assignments. Q25, Q50 and Q75 are linear quantiles (rounded up) of positive classified depths among biological samples. Biological libraries with zero assigned reads fail every cutoff, and controls/other nonbiological libraries are not assessed against the biological cutoffs. Tied thresholds are retained; membership is reported without removing any sample from the original tables. Emu-disabled/QC-only runs generate the final summary without taxonomy rarefaction. Inspect depth coverage and experimental-design balance before choosing a threshold; the quartiles are sensitivity scenarios, not universal quality standards.

For an already-finished run with compatible QC/abundance tables, generate the new report without rerunning classification (substitute the actual run path and environment name):

```bash
conda run -n nanotools_env python emu_pipeline/scripts/report_run.py runs/16S/experiment_01
```

This reads the frozen manifest and database provenance of that run; unknown release information cannot be inferred retrospectively. Reports may be regenerated in place without modifying the original output tables.

## Optional downstream analyses

These are **not** part of the automatic sequence-processing chain. Statistical design, control handling, normalization and contrasts are scientific decisions.

Once a run is complete, the included R template can read its tables directly:

```bash
Rscript emu_pipeline/scripts/downstream_microbiome.R runs/16S/experiment_01 Group
```

The R template uses biological samples only when `SampleType` is present. Review the script's diversity settings and statistical model; simple group-based tests are not suitable for every blocked, paired or repeated-measures design. Install the R packages listed in the script first.

For prokaryotic functional inference, export classified 16S lineages using exact metadata IDs:

```bash
python3 emu_pipeline/scripts/emu-to-faprotax.py runs/16S/experiment_01
```

This writes `tables/faprotax_relative_abundance.tsv`, excluding controls by default. Process it with the separately installed [FAPROTAX](https://pages.uoregon.edu/slouca/LoucaLab/archive/FAPROTAX/lib/php/index.php) software and its database. FAPROTAX infers potential functions from taxonomy; it does not measure process rates or gene expression. Do not apply it to fungal ITS profiles.

## Validation and reproducibility

Version 2.0.0 was operationally tested with 40 16S and 40 ITS libraries (39 biological samples and one negative control per marker) on a real SLURM cluster. Both workflows produced final QC, taxonomic abundance and run-report outputs; the per-sample stage counts and report totals reconciled. Kraken2 organelle depletion was enabled for 16S and bypassed for ITS. Tool and database versions were recorded. This demonstrates successful execution and internal read-count consistency, not biological accuracy or reproducibility across all HPC installations. See the [validation and migration guide](emu_pipeline/docs/VALIDATION.md) and [release history](CHANGELOG.md).

Run the included **synthetic** tests locally:

```bash
python3 -m pip install pandas matplotlib
python3 -m unittest discover -s emu_pipeline/tests -v
```

Tests exercise metadata validation, dry-run scheduling, clusters with and without a default partition, Q ≥ 12 forwarding, full 16S and ITS workflows with Kraken2 enabled or bypassed, marker-specific database selection, empty controls, unmapped reads, and exact integer rounding using mock executables. These tests complement the real-data execution test but do not establish taxonomic accuracy; validate each dataset and selected reference database using appropriate controls.

The [original protocol diagram](Figure_1_workflow.png) is retained for reference. For exact reproduction of the publication, use the archived release v1.0.2. The original manual HPC scripts are also retained under [legacy/](emu_pipeline/legacy/README.md) for reference; do not mix their results with a new run.

## Citation

Dias, H. M., Jain, R., Santos, V. A., Gonzalez-Hernandez, J. L., Solanki, S., Menendez, H. M., III, & Graham, C. (2026). Reproducible Emu-Based Workflow for High-Fidelity Soil and Plant Microbiome Profiling on HPC Clusters. *Bio-protocol*, 16(2), e5577. https://doi.org/10.21769/BioProtoc.5577

For v2.0.0, cite the exact software version/revision in addition to the original protocol. Please additionally cite NanoPlot/NanoFilt, Kraken2, Emu, relevant databases, and optional downstream methods, according to their respective documentation.

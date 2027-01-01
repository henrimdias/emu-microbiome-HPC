# Migration, validation and troubleshooting

## Changes relative to the published repository

| Previous implementation | Configuration-driven revision |
|---|---|
| Absolute paths embedded in individual SLURM scripts | One resolved config with automatic code-root detection and configurable data paths |
| Empty directories tracked using `keep` placeholders | Output folders created only for a new run |
| Filename discovery, fixed Emu array of 63 tasks | Ordered metadata snapshot, one array task per selected row |
| CPU requests sometimes differed from tool thread counts | Arguments propagate the SLURM CPU allocation |
| Raw NanoPlot capped at 2,000 bp | Raw reports describe all reads; NanoFilt controls actual filtering |
| Published 16S Q ≥ 10 | Default Q ≥ 12 for both 16S and ITS (configurable) |
| Kraken2 script confidence 0.50 vs protocol 0.60 | Default 0.60 when enabled; optional for either marker |
| Separate ID-based Python filtering after Kraken2 | Kraken2 directly exports the U (unclassified) FASTQ with its organelle-only DB |
| Organelle percentages summed over potentially nested taxonomic branches | Exact count of C and U flags + FASTQ reconciliation; raw Kraken2 report kept |
| Manual log collection, numeric barcode extraction | Per-sample Emu log, anchored metric parsing, exact SampleID |
| Mapped-read denominator, heuristic percent detection, rounding | Fractions checked explicitly; classified mapped denominator recommended, mapped compatibility mode available |
| Recursively combined taxonomic outputs could include thresholded or stale outputs | Full, exact per-sample file loaded explicitly; database taxonomy and tax IDs checked |
| Manual R/FAPROTAX paths and barcode-specific FAPROTAX naming | Run-directory CLI for optional downstream analyses |
| Published 16S only | Same NanoTools/Emu workflow for 16S and ITS, with marker-specific databases and length windows; validate ITS independently |

## Migrating existing data

1. Keep the archived v1.0.2 release and its existing results intact. Use a separate checkout of v2.0.0 for migration.
2. Copy `config.example.json` to `config.json`. Set `project_root` to the preferred persistent or scratch directory. Existing `raw_data/`, `emu_db/` and `kraken2_db/db/` may be reused by setting their paths explicitly.
3. Build a fresh metadata TSV for the real files, with exactly one sample/marker per row. Retain original barcode/sequence-run information as metadata fields.
4. Set site-specific Slurm and Conda settings before any job submission, including database construction. Use `sinfo -s` to check for a default partition and configure `slurm.partition` if necessary. Confirm DB version and composition. Do not rebuild an existing shared database inadvertently.
5. Run the dry-run. The displayed plan shows the exact array and dependency configuration.
6. Perform a pilot with representative biological samples, a positive control and negative controls. Use the Q/length, database, and confidence values from the original validated analysis.
7. Compare the new stage counts and taxonomic composition to the original results, checking differences in Q threshold, raw QC reporting, Kraken confidence, and count denominator explicitly. For a strict mapped-denominator comparison, set `count_denominator` to `mapped`.
8. Review the output tables, resources and controls; tune only configuration. Launch the full dataset with a new run ID.

## Scientific checks before production use

- **Input:** demultiplexed, base-called ONT FASTQ; correct primer/amplicon target; no accidental mixing of sequencing runs or markers. The FASTQ check assumes standard four-line records, as emitted by typical ONT workflows. Read IDs should be unique within a sample. The pipeline does not perform primer trimming or chimera filtering.
- **QC:** inspect raw and filtered length/Q distributions, N50, retained reads and controls. Interpret retention against the actual sample types/amplicons, not a universal acceptance percentage.
- **Organelle depletion:** verify the reference content is organelle-only, the classified fraction is plausible, and C + U equals the filtered input. In Kraken2, U means no confident match to this database, not proven bacterial identity; no chloroplast/mitochondrion split is inferred from taxon names. The raw report remains available for inspection. If the optional Kraken2 stage is bypassed, all NanoFilt-filtered reads pass directly to Emu and depletion-specific QC fields are blank, not evidence of zero contamination.
- **Emu:** check database release, mapping and classified rates, controls, full profiles, and input/mapping conservation.
- **Tables:** verify metadata IDs are exact, relative abundances sum to 1 for classified samples, integer totals match the specified denominator, and zero libraries are never interpreted as absence.
- **Controls:** preserve PCR/extraction blanks and mock communities; the workflow does not automatically remove contaminants or infer sample exclusion thresholds.
- **ITS:** validate the length distribution, reference database taxonomy, alignment parameters and mock-community performance before interpreting ITS Emu results. Both markers run Emu by default, using distinct database paths. The published paper examines 16S only.
- **Reproducibility:** retain run manifests, metadata, job logs, tool versions, source code, database version/build provenance and environment exports. File sizes/mtime are recorded for existing databases, not cryptographic hashes of all prebuilt DB files; keep immutable versioned copies or checksum manifests separately.

## Troubleshooting

| Symptom | What to do |
|---|---|
| `sbatch not found` | Run on a SLURM login node; this is not a workstation scheduler. |
| `No partition specified or system default partition` or `No default SLURM partition detected` | Run `sinfo -s` on the login node, then set `slurm.partition` in `config.json` to an available partition. Check account, QoS and stage resource limits. Retry with a new run ID if the earlier submission created a directory. |
| Conda executable missing | Load the site's Conda module and supply its executable path in config. Ensure shared compute-node accessibility. |
| Preflight reports missing FASTQ or DB | Fix metadata paths (relative to `raw_data`) or configure existing DB folders. The DB folder must directly contain its required files. |
| Invalid array or dependency | Check `jobs.json`, Slurm policies and per-user job limits. Reduce `max_parallel` or adjust account/partition/QoS if needed. |
| Downstream job cancelled/dependency failure | Find the first failed stage with `sacct` and read its `.out` / `.err` log. Correct the cause; use a new run ID. Do not treat a partially generated table as final. |
| Out of memory or timeout | Adjust stage resources in config and rerun. Emu may generate large SAM and read-assignment files; check quota. |
| DB build fails during downloads | HPC may restrict compute-node networking. Use approved download/transfer methods and a separate clean destination. Check archives and DB provenance. |
| NanoPlot reports no usable data | Inspect input/filtered FASTQ and logs. Empty datasets are handled explicitly; tiny or pathological nonempty libraries may still fail in the tool itself. |
| Emu log parse or version failure | The default parser targets v3.5.1. Verify the version and full output format. Do not substitute missing read counts with zero. |
| No mapped reads | When Emu emits its explicit 0-mapped error plus reconciling counts, the pipeline retains a zero column and status; other tool failures require investigation. |
| Counts mismatch | Check duplicate read IDs, input truncation, DB compatibility, classification rows, and exact log. The workflow fails on inconsistency. |
| R analysis errors | Check your biological sample count, grouping variable, taxonomy rank and installed packages; the original R template is illustrative and not a universally valid statistical model. |

No automatic retry/resume is implemented in this revision. Jobs submitted before a submission error are recorded when their IDs are available; cancel or monitor them manually. An existing run directory is protected from accidental overwrite. Rerun with a new ID and archive the incomplete run if needed.

## Validation status

Local development testing uses small synthetic FASTQ files, an emulated scheduler, and purpose-built program doubles that generate expected reports, logs and abundance tables. It validates file/path handling, logical orchestration, control samples, output schemas, and count conservation independently of real software. It does **not** validate real taxonomic assignments, actual Conda environment resolution, full-scale database builds, or HPC scheduler behavior. The original R and FAPROTAX ecological analyses remain optional and require independent testing and methodological review.

### Real-data operational validation (v2.0.0)

On 2027-01-01, the configuration-driven workflow was tested end to end on a SLURM HPC cluster using 40 16S libraries and 40 ITS libraries (39 biological samples and one negative control per marker). The tested code revision was `e8a3d0fbd849912ff2c463ffb4c861e10d72e37d`; subsequent release preparation changes only documentation and citation metadata.

- 16S: NanoFilt Q ≥ 12 and 1,000–1,850 bp; Kraken2 enabled at confidence 0.60; Emu with a SILVA SSU v138.2 prebuilt database.
- ITS: NanoFilt Q ≥ 12 and 500–1,500 bp; Kraken2 bypassed; Emu with a custom UNITE Fungi v10.2 dynamic developer reference (2026-11-20).
- Recorded versions: NanoPlot 1.44.1, NanoFilt 2.8.0, Kraken2 2.17.1 (16S), Emu 3.5.1 and Minimap2 2.28-r1209.
- All 80 libraries recorded successful Emu status. Per-sample QC and final report counts reconciled, including unmapped, unclassified mapped and classified reads; the Kraken2-disabled metrics were not treated as zero. Both final reports included software/database provenance and three depth-sensitivity scenarios. The 13 synthetic tests also passed in GitHub Actions.

This is operational validation of the automated stages and report consistency. Taxonomic accuracy, mock-community performance, a controlled comparison with the original workflow, portability to other cluster installations, and independent benchmarking of the optional ecological analyses remain separate validation objectives. The test dataset, local configurations and sample-level results are not included in this repository. Users should follow the scientific checks above for their own data.

# Changelog

## v2.0.0 — Configuration-driven 16S and ITS microbiome profiling on HPC clusters

2027-01-01

A major revision of the archived [v1.0.2 workflow](https://doi.org/10.5281/zenodo.17764933) accompanying the original [Bio-protocol article](https://doi.org/10.21769/BioProtoc.5577).

### Highlights

- One local JSON configuration and a metadata-driven sample manifest; no per-script path editing.
- Automated SLURM job arrays and dependencies, per-stage resource settings, preflight and dry-run checks, frozen run configuration and worker code.
- 16S and ITS marker profiles with separate reference databases, configurable length windows and default Q ≥ 12.
- Optional organelle depletion with Kraken2 (confidence 0.60 by default when enabled; enabled for 16S and disabled for ITS in the example).
- Consolidated NanoPlot/NanoFilt QC and Emu mapping/assignment counts with read-conservation checks.
- Relative abundances, native fractional Emu counts and reconstructed integer estimated read counts; classified-mapped denominator by default and a mapped-denominator compatibility option.
- Automatic final report including sample-level read counts, descriptive statistics, tool/database provenance, citation checklist and expected-richness depth sensitivity at Q25/Q50/Q75. No samples are automatically excluded by these cutoffs.
- Explicit metadata and control handling, simplified repository structure, documentation and 13 synthetic integration tests.

### Validation and limitations

The automated 16S and ITS workflows were operationally tested end to end on a SLURM HPC cluster (40 libraries per marker, including a negative control per marker); per-sample QC and report counts reconciled and the synthetic test suite passed. See [validation and migration](emu_pipeline/docs/VALIDATION.md). This is not a claim of taxonomic accuracy, a benchmark against other tools, or validation of every ITS reference database. The workflow does not perform basecalling, demultiplexing, primer trimming, chimera removal or automatic contaminant/sample exclusion. Optional downstream ecological analyses require independent scientific review.

### Migration

The major version changes the project layout, launch commands and default read-count denominator. See the [quick start](README.md#quick-start) and [migration instructions](emu_pipeline/docs/VALIDATION.md). The original publication release and archived DOI remain unchanged.

import csv
import gzip
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "emu_pipeline/scripts"))
from common import read_metadata, load_config
from tables import largest_remainder
from worker import parse_emu_log
from report_run import expected_richness, quantile, rarefaction

def tsv(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))

class WorkflowTest(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix="emu test ")
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.cfg = json.loads((ROOT / "config.example.json").read_text())
        self.cfg["project_root"] = str(self.root)
        self.cfg["conda"]["executable"] = str(ROOT / "emu_pipeline/tests/fake_conda.py")
        self.config = self.root / "config.json"
        self.config.write_text(json.dumps(self.cfg))
        raw = self.root / "data/raw"
        raw.mkdir(parents=True)
        def write(name, records):
            with gzip.open(raw / name, "wt") as f:
                for sid, n, *quality in records:
                    q = quality[0] if quality else 40
                    f.write(f"@{sid}\n{'A'*n}\n+\n{chr(33+q)*n}\n")
        write("A lane barcode01.fastq.gz", [("a",1500),("b",1500),("c",1500),
              ("uncertain",1500),("unmapped",1500),("organelle",1500),("short",400),("low_q",1500,11)])
        write("B.fq.gz", [("unmapped",1500)])
        write("blank.fastq.gz", [])
        write("its.fastq.gz", [("fungal",700,12),("fungal2",800,20),("low_q",700,11)])
        self.metadata = self.root / "metadata.tsv"
        self.metadata.write_text("SampleID\tFASTQ\tMarker\tSampleType\tGroup\n"
          "Soil-A\tA lane barcode01.fastq.gz\t16S\tbiological\tControl\n"
          "Plot.B\tB.fq.gz\t16S\tbiological\tDrought\n"
          "blank\tblank.fastq.gz\t16S\tnegative_control\tBlank\n"
          "Soil-A\tits.fastq.gz\tITS\tbiological\tControl\n")
        db = self.root / "databases/emu_16S"
        db.mkdir(parents=True)
        (db / "taxonomy.tsv").write_text("tax_id\tspecies\tgenus\n1\tSpecies A\tGenus A\n2\tSpecies B\tGenus B\n")
        (db / "species_taxid.fasta").write_text(">1:test\nACGT\n")
        its = self.root / "databases/emu_ITS"
        its.mkdir()
        (its / "taxonomy.tsv").write_text("tax_id\tspecies\tgenus\n101\tFungus A\tFungal genus A\n102\tFungus B\tFungal genus B\n")
        (its / "species_taxid.fasta").write_text(">101:test\nACGT\n")
        kraken = self.root / "databases/kraken_organelle"
        kraken.mkdir()
        for n in ["hash.k2d","opts.k2d","taxo.k2d"]:
            (kraken/n).write_text("fixture")
        # Scheduler double: produce job IDs and let test execute frozen workers.
        b = self.root / "bin"
        b.mkdir()
        sbatch = b / "sbatch"
        sbatch.write_text("#!/bin/sh\necho 12345\n")
        sbatch.chmod(0o755)
        self.sinfo = b / "sinfo"
        self.sinfo.write_text("#!/bin/sh\necho 'compute*'\n")
        self.sinfo.chmod(0o755)
        self.env = {**os.environ, "PATH": str(b)+os.pathsep+os.environ["PATH"]}
        self.env.pop("SBATCH_PARTITION", None)

    def launch(self, marker, *args, ok=True):
        return subprocess.run([sys.executable, str(ROOT / "run_pipeline.py"), "--config", str(self.config),
                              "--marker", marker, "--run-id", "test", *args],
                              env=self.env, check=ok, capture_output=True, text=True)

    def stages(self, marker, n, stages):
        self.launch(marker)
        r = self.root / "runs" / marker / "test"
        worker = r / "workflow_code/worker.py"
        for stage in stages:
            for i in range(1 if stage in ("summary","qc_summary") else n):
                env = {**self.env, "SLURM_ARRAY_TASK_ID": str(i)}
                proc = subprocess.run([sys.executable, str(worker), str(r/"manifest.json"), stage],
                                      env=env, capture_output=True, text=True)
                self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
        return r

    def test_full_16s_with_control_and_unmapped(self):
        dry = self.launch("16S", "--dry-run")
        self.assertIn("--array=0-2%3", dry.stdout)
        self.assertIn("--dependency=afterok:JOB_QC", dry.stdout)
        self.assertFalse((self.root / "runs").exists())
        r = self.stages("16S", 3, ["qc","kraken","qc_summary","emu","summary"])
        self.assertTrue((r/"COMPLETED").is_file())
        self.assertTrue((r/"tables/QC_summary_plots.pdf").is_file())
        qc = {x["SampleID"]:x for x in tsv(r/"tables/qc_summary.tsv")}
        self.assertEqual([qc["Soil-A"][k] for k in ("raw_reads","filtered_reads","organelle_removed_reads",
          "organelle_depleted_reads","mapped_reads","unmapped_reads","unclassified_mapped_reads","classified_mapped_reads")],
          ["8","6","1","5","4","1","1","3"])
        self.assertEqual(qc["Plot.B"]["emu_status"], "no_mapped_reads")
        self.assertEqual(qc["blank"]["emu_status"], "empty_input")
        rel = tsv(r/"tables/relative_abundance.tsv")
        self.assertEqual([float(x["Soil-A"]) for x in rel], [0.6,0.4])
        self.assertEqual(set(rel[0]), {"tax_id","species","genus","Soil-A","Plot.B","blank"})
        counts = tsv(r/"tables/raw_counts.tsv")
        self.assertEqual([int(x["Soil-A"]) for x in counts], [2,1])
        self.assertEqual(sum(int(x["blank"]) for x in counts), 0)
        report = r/"report"
        self.assertTrue((report/"RUN_SUMMARY.md").is_file())
        self.assertTrue((report/"rarefaction.pdf").is_file())
        stats = {x["metric"]: x for x in tsv(report/"run_statistics.tsv") if x["scope"] == "all"}
        self.assertEqual(stats["raw_reads"]["total"], "9")
        self.assertEqual(stats["organelle_removed_reads"]["total"], "1")
        self.assertEqual(stats["no_taxon_assigned_reads"]["total"], "3")
        self.assertEqual(stats["unclassified_mapped_reads"]["total"], "1")
        cuts = tsv(report/"rarefaction_cutoffs.tsv")
        self.assertEqual([x["depth_reads"] for x in cuts], ["3"]*3)
        self.assertEqual([x["n_included"] for x in cuts], ["1"]*3)
        self.assertEqual([x["n_excluded"] for x in cuts], ["1"]*3)
        self.assertEqual([x["n_nonbiological_not_assessed"] for x in cuts], ["1"]*3)
        members = tsv(report/"rarefaction_membership.tsv")
        self.assertEqual({x["reason"] for x in members if x["SampleID"] == "blank"},
                         {"nonbiological_not_assessed"})
        curves = tsv(report/"rarefaction_curves.tsv")
        self.assertEqual(float(curves[-1]["expected_richness"]), 2.0)
        versions = tsv(report/"software_versions.tsv")
        self.assertIn("emu v3.5.1", {x["version"] for x in versions})
        self.assertIn("minimap2 test-double", {x["version"] for x in versions})

    def test_full_its_uses_own_db_and_bypasses_kraken(self):
        import shutil
        shutil.rmtree(self.root / "databases/kraken_organelle")
        self.cfg["markers"]["ITS"].update(emu_db_release_date="2026-08-01",
            emu_db_source="synthetic reference", emu_db_citation="synthetic citation")
        self.config.write_text(json.dumps(self.cfg))
        dry = self.launch("ITS", "--dry-run")
        self.assertIn("Q ≥ 12", dry.stdout)
        self.assertNotIn("--job-name=emu_kraken ", dry.stdout)
        self.assertIn("--job-name=emu_emu ", dry.stdout)
        r = self.stages("ITS", 1, ["qc","qc_summary","emu","summary"])
        qc = tsv(r/"tables/qc_summary.tsv")[0]
        self.assertEqual(qc["filtered_reads"], "2")
        self.assertEqual(qc["emu_input_reads"], "2")
        self.assertEqual(qc["kraken_enabled"], "False")
        self.assertEqual(qc["organelle_removed_reads"], "")
        self.assertFalse((r/"kraken").exists())
        self.assertFalse((r/"organelle_depleted").exists())
        self.assertTrue((r/"emu_input/Soil-A.fastq").exists())
        self.assertEqual({x["tax_id"] for x in tsv(r/"tables/relative_abundance.tsv")}, {"101","102"})
        self.assertEqual(sum(int(x["Soil-A"]) for x in tsv(r/"tables/raw_counts.tsv")), 2)
        self.assertTrue((r/"COMPLETED").is_file())
        stats = {x["metric"]: x for x in tsv(r/"report/run_statistics.tsv") if x["scope"] == "all"}
        self.assertEqual(stats["organelle_removed_reads"]["total"], "")
        self.assertEqual(stats["organelle_depleted_reads"]["n_available"], "0")
        dbs = {x["tool"]: x for x in tsv(r/"report/database_versions.tsv")}
        self.assertEqual(dbs["kraken"]["enabled"], "False")
        self.assertEqual(dbs["emu"]["release_date"], "2026-08-01")
        self.assertEqual(dbs["emu"]["source"], "synthetic reference")
        self.assertEqual(dbs["emu"]["citation"], "synthetic citation")

    def test_16s_kraken_optional(self):
        import shutil
        self.cfg["markers"]["16S"]["kraken_enabled"] = False
        self.config.write_text(json.dumps(self.cfg))
        shutil.rmtree(self.root / "databases/kraken_organelle")
        r = self.stages("16S", 3, ["qc","qc_summary","emu","summary"])
        qc = {x["SampleID"]: x for x in tsv(r/"tables/qc_summary.tsv")}
        self.assertEqual(qc["Soil-A"]["filtered_reads"], "6")
        self.assertEqual(qc["Soil-A"]["emu_input_reads"], "6")
        self.assertEqual(qc["Soil-A"]["organelle_removed_reads"], "")
        self.assertFalse((r/"kraken").exists())
        self.assertTrue((r/"COMPLETED").is_file())

    def test_mapped_denominator_compatibility(self):
        self.cfg["markers"]["16S"]["count_denominator"] = "mapped"
        self.config.write_text(json.dumps(self.cfg))
        r = self.stages("16S", 3, ["qc","kraken","qc_summary","emu","summary"])
        counts = tsv(r/"tables/raw_counts.tsv")
        self.assertEqual(sum(int(x["Soil-A"]) for x in counts), 4)
        self.assertEqual(tsv(r/"report/rarefaction_cutoffs.tsv")[0]["depth_reads"], "3")

    def test_qc_only_report(self):
        self.cfg["markers"]["16S"]["emu_enabled"] = False
        self.config.write_text(json.dumps(self.cfg))
        r = self.stages("16S", 3, ["qc","kraken","summary"])
        self.assertTrue((r/"report/RUN_SUMMARY.md").is_file())
        self.assertFalse((r/"report/rarefaction.pdf").exists())
        self.assertTrue((r/"COMPLETED").exists())

    def test_rarefaction_three_cutoffs_and_zero_depth(self):
        tables = self.root / "fixture_tables"
        tables.mkdir()
        out = self.root / "fixture_report"
        out.mkdir()
        (tables/"relative_abundance.tsv").write_text(
            "tax_id\tA\tB\tC\tD\tE\tblank\n"
            "1\t0\t0.5\t0.5\t0.5\t0.5\t1\n"
            "2\t0\t0.5\t0.5\t0.5\t0.5\t0\n")
        qc = [{"SampleID": sid, "SampleType": "biological", "classified_mapped_reads": n}
              for sid, n in zip("ABCDE", [0, 10, 20, 30, 40])]
        qc += [{"SampleID": "blank", "SampleType": "negative_control", "classified_mapped_reads": 1000}]
        cuts = rarefaction(qc, tables, out)
        self.assertEqual([r["depth_reads"] for r in cuts], [18,25,33])
        self.assertEqual([r["n_included"] for r in cuts], [3,2,1])
        self.assertEqual([r["n_excluded"] for r in cuts], [2,3,4])
        self.assertTrue((out/"rarefaction.pdf").is_file())
        cuts = rarefaction([qc[0]], tables, out)
        self.assertEqual([r["depth_reads"] for r in cuts], [None]*3)
        self.assertEqual([r["n_excluded"] for r in cuts], [1]*3)
        self.assertEqual(tsv(out/"rarefaction_curves.tsv"), [])

    def test_rarefaction_math(self):
        self.assertAlmostEqual(expected_richness({1: 1, 2: 1}, 3, 1), 1)
        self.assertAlmostEqual(expected_richness({1: 1, 2: 1}, 3, 2), 5/3)
        self.assertEqual(expected_richness({1: 1, 2: 1}, 3, 3), 2)
        self.assertEqual(expected_richness({}, 0, 0), 0)
        self.assertAlmostEqual(quantile([1, 3, 5, 7], .25), 2.5)

    def test_qc_only_dry_run(self):
        dry = self.launch("16S", "--qc-only", "--dry-run")
        self.assertNotIn("--job-name=emu_emu ", dry.stdout)
        self.assertIn("--job-name=emu_kraken ", dry.stdout)

    def test_build_kraken_requires_partition_without_default(self):
        import shutil
        shutil.rmtree(self.root / "databases/kraken_organelle")
        self.sinfo.write_text("#!/bin/sh\necho compute\n")
        for flags in [("--build-kraken", "--dry-run"), ("--build-kraken",)]:
            result = self.launch("16S", *flags, ok=False)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("set slurm.partition", result.stderr)
            self.assertFalse((self.root / "runs").exists())

    def test_build_kraken_with_explicit_partition(self):
        import shutil
        shutil.rmtree(self.root / "databases/kraken_organelle")
        self.sinfo.write_text("#!/bin/sh\necho compute\n")
        self.cfg["slurm"]["partition"] = "compute"
        self.config.write_text(json.dumps(self.cfg))
        dry = self.launch("16S", "--build-kraken", "--dry-run")
        self.assertIn("Samples: 0", dry.stdout)
        self.assertIn("--partition=compute", dry.stdout)
        self.assertFalse((self.root / "runs").exists())
        self.launch("16S", "--build-kraken")
        jobs = json.loads((self.root / "runs/16S/test/jobs.json").read_text())
        self.assertEqual(jobs, {"db_build": "12345"})

    def test_build_kraken_with_default_partition(self):
        import shutil
        shutil.rmtree(self.root / "databases/kraken_organelle")
        dry = self.launch("16S", "--build-kraken", "--dry-run")
        self.assertIn("Samples: 0", dry.stdout)
        self.assertNotIn("--partition=", dry.stdout)

    def test_duplicate_metadata(self):
        with self.metadata.open("a") as f:
            f.write("Soil-A\tnew.fastq.gz\t16S\tbiological\tTest\n")
        result = self.launch("16S", "--dry-run", ok=False)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Duplicate SampleID", result.stderr)

    def test_rounding_and_exact_log_fields(self):
        self.assertEqual(largest_remainder([0.5,0.5], 3), [2,1])
        self.assertEqual(largest_remainder([0,0],0), [0,0])
        with self.assertRaises(ValueError):
            largest_remainder([0.2,0.1], 10)
        text = "Unclassified mapped read count: 40\nMapped read count: 70\nUnmapped read count: 20\n"
        self.assertEqual(parse_emu_log(text,"Mapped read count"),70)
        with self.assertRaises(ValueError):
            parse_emu_log(text,"Filtered read count")

if __name__ == "__main__":
    unittest.main()

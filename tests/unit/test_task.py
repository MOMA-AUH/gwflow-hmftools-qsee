import runpy
import shlex
import unittest
from pathlib import Path
from unittest.mock import patch

from gwflow_hmftools_qsee import qsee


BUDGET = {"cores": 2, "memory": "4GiB", "walltime": "00:30:00"}
METRICS = ("summary", "coverage", "flag_counts", "frag_length", "gene_coverage")


def inputs():
    return dict(
        tumor="Case-T", normal="Case-N",
        tumor_bamtools={key: "tumor/" + key for key in METRICS},
        normal_bamtools={key: "normal/" + key for key in METRICS},
        cobalt={"tumor_gc_medians": "T.gc", "normal_gc_medians": "N.gc"},
        esvee={"discordant_stats": "sv.stats"},
        purple={"purity": "purity", "purple_qc": "qc"},
        tumor_duplicate_frequency="dup", driver_panel="panel",
        cohort_percentiles="cohort.tsv.gz", resources=BUDGET, image="/test.sif",
    )


class QseeTests(unittest.TestCase):
    def test_calibration(self):
        tumor = dict(bqr="a", ms_table="b")
        normal = dict(bqr="c", ms_table="d")
        target = qsee(**inputs(), tumor_redux=tumor, normal_redux=normal).targets["process"]
        self.assertNotIn("-skip_categories", target.spec)
        self.assertEqual(target.stage_as["input/Case-N.redux.ms_table.tsv.gz"], "d")
        with self.assertRaisesRegex(ValueError, "REDUX"):
            qsee(**inputs(), tumor_redux=tumor)

    def test_paired_wgs_quality_report(self):
        args = inputs()
        args["tumor_bamtools"]["exon_coverage"] = "unused"
        task = qsee(**args)
        target = task.targets["process"]
        self.assertCountEqual(target.inputs, [
            *(role + "/" + key for role in ("tumor", "normal") for key in METRICS),
            "T.gc", "N.gc", "sv.stats", "purity", "qc", "dup", "panel", "cohort.tsv.gz",
        ])
        self.assertEqual(set(task.retained), {"status", "vis_data", "report_pdf", "report_png"})
        self.assertCountEqual(target.outputs, [
            "Case-T.qsee." + ext for ext in
            ("status.tsv.gz", "vis.data.tsv.gz", "vis.report.pdf", "vis.report.png")
        ])
        cmd = shlex.split(target.spec)
        self.assertIn("-Xmx3072m", cmd)
        for option, value in (("-tumor", "Case-T"), ("-reference", "Case-N"),
                              ("-threads", "2"), ("-sequencing_type", "ILLUMINA"),
                              ("-skip_categories", "BASE_QUAL_RECALIBRATION,MS_INDEL_ERROR")):
            self.assertEqual(cmd[cmd.index(option) + 1], value)

    def test_metrics_and_medians_follow_the_correct_sample(self):
        target = qsee(**inputs()).targets["process"]
        for name, role in (("Case-T", "tumor"), ("Case-N", "normal")):
            for key in METRICS:
                self.assertEqual(target.stage_as[f"input/{name}.bam_metric.{key}.tsv"], role + "/" + key)
        self.assertEqual(target.stage_as["input/Case-N.cobalt.gc.median.tsv"], "N.gc")
        self.assertEqual(target.stage_as["input/Case-T.cobalt.gc.median.tsv"], "T.gc")
        self.assertEqual(target.stage_as["input/Case-T.esvee.prep.disc_stats.tsv"], "sv.stats")

    def test_missing_data_has_an_actionable_error(self):
        for group, key in (("normal_bamtools", "summary"), ("tumor_bamtools", "gene_coverage"),
                           ("esvee", "discordant_stats"), ("purple", "purple_qc"),
                           ("cobalt", "normal_gc_medians")):
            args = inputs()
            del args[group][key]
            with self.subTest(group=group), self.assertRaisesRegex(ValueError, key):
                qsee(**args)
        for key in ("driver_panel", "tumor_duplicate_frequency", "cohort_percentiles"):
            with self.subTest(key=key), self.assertRaisesRegex(ValueError, key):
                qsee(**(inputs() | {key: None}))

    def test_ambiguous_names_and_invalid_budgets_are_rejected(self):
        for changes in (dict(tumor="Case-N"), dict(normal="../N"), dict(tumor="-T"),
                        dict(normal=""), dict(tumor="X" * 250), dict(image="relative"),
                        dict(resources={}), dict(resources=BUDGET | {"cores": 0}),
                        dict(resources=BUDGET | {"memory": "1"})):
            with self.subTest(changes=changes), self.assertRaises(ValueError):
                qsee(**(inputs() | changes))

    def test_example_exposes_paired_reports(self):
        with patch.dict("os.environ", WORKFLOW_SIF="/fixture.sif"):
            workflow = runpy.run_path(Path(__file__).resolve().parents[2] / "example/workflow.py")
        self.assertEqual(set(workflow["quality"].outputs), {"status", "vis_data", "report_pdf", "report_png"})

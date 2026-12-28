import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_hmftools_qsee import qsee


def metrics(sample):
    return {key: f"data/{sample}.bam_metric.{key}.tsv"
            for key in ("summary", "coverage", "flag_counts", "frag_length", "gene_coverage")}


profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
gwf = Workflow()
quality = gwf.task(
    qsee(
        tumor="tumour",
        normal="normal",
        tumor_bamtools=metrics("tumour"),
        normal_bamtools=metrics("normal"),
        cobalt={"tumor_gc_medians": "data/tumour.cobalt.gc.median.tsv",
                "normal_gc_medians": "data/normal.cobalt.gc.median.tsv"},
        esvee={"discordant_stats": "data/tumour.esvee.prep.disc_stats.tsv"},
        purple={"purity": "data/tumour.purple.purity.tsv", "purple_qc": "data/tumour.purple.qc"},
        tumor_duplicate_frequency="data/tumour.redux.duplicate_freq.tsv",
        driver_panel="data/panel.tsv",
        cohort_percentiles="data/qsee.cohort.percentiles.tsv.gz",
        tumor_redux={"bqr": "data/tumour.redux.bqr.tsv",
                     "ms_table": "data/tumour.redux.ms_table.tsv.gz"},
        normal_redux={"bqr": "data/normal.redux.bqr.tsv",
                     "ms_table": "data/normal.redux.ms_table.tsv.gz"},
        resources=profile["resources"],
        image=os.environ.get("WORKFLOW_SIF"),
    ),
    key="pair",
    result_dir="quality",
)
quality_plot = quality.outputs["report_png"]

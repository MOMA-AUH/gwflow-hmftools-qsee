import json
import shlex
from collections.abc import Mapping
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template

from .inputs import stage_inputs
from .parameters import validate_pair
from .resources import job_budget


def _image(path):
    if path is not None:
        path = Path(path)
        if not path.is_absolute() or not path.name:
            raise ValueError("image must be an absolute path to a staged SIF")
        return path
    manifest = json.loads(files(__package__).joinpath("image-manifest.json").read_text())
    if not manifest:
        raise ValueError("This build has no published image. Pass image= with an absolute SIF path.")
    return manifest["runtime"]["registry_ref"]


@task_template
def qsee(
    *,
    tumor: str,
    normal: str,
    tumor_bamtools: Mapping,
    normal_bamtools: Mapping,
    cobalt: Mapping,
    esvee: Mapping,
    purple: Mapping,
    tumor_duplicate_frequency,
    driver_panel,
    cohort_percentiles,
    resources: Mapping,
    tumor_redux: Mapping | None = None,
    normal_redux: Mapping | None = None,
    image: str | Path | None = None,
) -> Task:
    """Assess one Illumina WGS pair and retain both QSEE tables and reports."""
    validate_pair(tumor, normal)
    options, heap = job_budget(resources)
    staged = stage_inputs(tumor, normal, tumor_bamtools, normal_bamtools, cobalt, esvee, purple,
                          tumor_duplicate_frequency, driver_panel, cohort_percentiles)
    outputs = {
        "status": f"{tumor}.qsee.status.tsv.gz",
        "vis_data": f"{tumor}.qsee.vis.data.tsv.gz",
        "report_pdf": f"{tumor}.qsee.vis.report.pdf",
        "report_png": f"{tumor}.qsee.vis.report.png",
    }
    calibrated = tumor_redux is not None or normal_redux is not None
    if calibrated:
        for sample, tables in ((tumor, tumor_redux), (normal, normal_redux)):
            for key, suffix in (("bqr", "tsv"), ("ms_table", "tsv.gz")):
                if not isinstance(tables, Mapping) or not tables.get(key):
                    raise ValueError(f"Missing REDUX {key} for {sample}")
                staged[f"input/{sample}.redux.{key}.{suffix}"] = tables[key]
    task = Task(inputs=list(staged.values()))
    target = task.target("process", inputs=task.inputs, stage_as=staged,
                         outputs=list(outputs.values()), image=_image(image), **options)
    target << shlex.join([
        "micromamba", "run", "-p", "/opt/conda/envs/runtime", "qsee", f"-Xmx{heap}m",
        "-tumor", tumor, "-reference", normal, "-sample_data_dir", "input/",
        "-cohort_percentiles_file", "input/qsee.cohort.percentiles.tsv.gz",
        "-sequencing_type", "ILLUMINA", "-driver_gene_panel", "input/panel.tsv",
        *([] if calibrated else ["-skip_categories", "BASE_QUAL_RECALIBRATION,MS_INDEL_ERROR"]),
        "-threads", str(options["cores"]), "-output_dir",
    ]) + ' "$PWD/"'
    for key, name in outputs.items():
        task.retain(key, source=target.output(name), path=name)
    return task

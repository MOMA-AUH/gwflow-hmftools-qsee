# gwflow-hmftools-qsee

Supply tumor_redux and normal_redux together to include base quality recalibration and microsatellite indel error metrics from bqr and ms_table.

Use `qsee` to assess one matched tumor and normal Illumina whole-genome
pair with [HMFtools QSEE](https://github.com/hartwigmedical/hmftools/tree/master/qsee)
1.0. The task runs QSEE in WGS mode with its default quality thresholds.

## Inputs and outputs

Pass the sample names and the following named output mappings. You can
supply the corresponding gwflow task outputs directly. Only the files
listed here become dependencies.

| Argument | Required keys |
| --- | --- |
| `tumor_bamtools`, `normal_bamtools` | `summary`, `coverage`, `flag_counts`, `frag_length`, `gene_coverage` |
| `cobalt` | `tumor_gc_medians`, `normal_gc_medians` |
| `esvee` | `discordant_stats` from gwflow-hmftools-esvee v0.1.1 or later |
| `purple` | `purity`, `purple_qc` |

Also pass the tumor REDUX `duplicate_frequency` file as
`tumor_duplicate_frequency`, the shared driver panel TSV as `driver_panel`,
and a QSEE cohort percentiles TSV.gz for comparable Illumina WGS data as
`cohort_percentiles`. Keep the job budget in `resources`. Omitting both REDUX
mappings skips base quality recalibration and microsatellite indel error
analysis. The example uses simulated calibration data.

| Output | File |
| --- | --- |
| `status` | `<tumor>.qsee.status.tsv.gz` |
| `vis_data` | `<tumor>.qsee.vis.data.tsv.gz` |
| `report_pdf` | `<tumor>.qsee.vis.report.pdf` |
| `report_png` | `<tumor>.qsee.vis.report.png` for ORANGE |

## Run the example

Use the Conda install command in the [release notes](https://github.com/MOMA-AUH/gwflow-hmftools-qsee/releases).
Released packages select the Apptainer image by digest. Set
`GWFLOW_IMAGE_CACHE` to an absolute directory shared by the submission
host and workers. For a development build, set `WORKFLOW_SIF` to an
absolute path to the built image.

The [example](example/workflow.py) uses tables generated from a simulated
chromosome 21 pair. The example percentiles were trained on that one
pair for testing only. Supply a suitable cohort for your own data.
From `example`, start `gwflow -b local workers -n 2 --max-memory 4g`
in another terminal. Then run the following in the same directory.

```bash
gwflow -b local run
gwflow -b local wait
```

Open `results/quality/tumour.qsee.vis.report.pdf`. Both samples have low
genome-wide coverage, so expect a warning for each. The fixture checks
file handling, inputs, and workflow behavior. It does not validate
scientific accuracy.

## Test a checkout

Use x86-64 Linux, Python 3.12, Conda, and native Apptainer. On HPC, run
the fixture inside a compute allocation. Choose scratch space that allows
unprivileged builds and is visible to the workers.

```bash
conda env create -f environment.yml
conda activate gwflow-hmftools-qsee-dev
scratch=$(mktemp -d)
(cd images/runtime && apptainer build --fakeroot "$scratch/runtime.sif" Apptainer.def)
bash scripts/build-package.sh "$scratch/package"
bash scripts/validate-package.sh "$scratch"/package/*.conda \
  "$scratch/runtime.sif" "$scratch/test" 1.2.1
```

For fast checks in the development environment, run
`PYTHONPATH=src python -m unittest discover -s tests/unit -v`.
CI also checks a fresh Conda installation, cleanup, reuse, and recomputation
when the core count changes. See [the release guide](docs/releasing.md).

"""Stage the QSEE inputs by sample ID and the native HMF filenames."""

from collections.abc import Mapping


def required(name, value):
    if value is None or (isinstance(value, str) and not value.strip()):
        raise ValueError(f"Missing input {name}")
    return value


def output(group, mapping, key):
    if not isinstance(mapping, Mapping):
        raise TypeError(f"{group} must be a mapping of named outputs")
    return required(f"{group}.{key}", mapping.get(key))


def stage_inputs(tumor, normal, tumor_bamtools, normal_bamtools, cobalt, esvee, purple,
                 tumor_duplicate_frequency, driver_panel, cohort_percentiles):
    staged = {
        "input/panel.tsv": required("driver_panel", driver_panel),
        "input/qsee.cohort.percentiles.tsv.gz": required("cohort_percentiles", cohort_percentiles),
        f"input/{tumor}.redux.duplicate_freq.tsv": required("tumor_duplicate_frequency", tumor_duplicate_frequency),
        f"input/{tumor}.esvee.prep.disc_stats.tsv": output("esvee", esvee, "discordant_stats"),
        f"input/{tumor}.purple.purity.tsv": output("purple", purple, "purity"),
        f"input/{tumor}.purple.qc": output("purple", purple, "purple_qc"),
    }
    for role, name, metrics in (("tumor", tumor, tumor_bamtools), ("normal", normal, normal_bamtools)):
        staged[f"input/{name}.cobalt.gc.median.tsv"] = output("cobalt", cobalt, f"{role}_gc_medians")
        for key in ("summary", "coverage", "flag_counts", "frag_length", "gene_coverage"):
            staged[f"input/{name}.bam_metric.{key}.tsv"] = output(f"{role}_bamtools", metrics, key)
    return staged

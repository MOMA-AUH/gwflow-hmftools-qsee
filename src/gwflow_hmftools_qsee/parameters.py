"""Sample name constraints for paired HMF analysis."""

import re


def validate_pair(tumor, normal):
    for role, name in (("tumor", tumor), ("normal", normal)):
        if not isinstance(name, str) or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]*", name):
            raise ValueError(f"Invalid {role} name")
        if len(name + ".bam_metric.gene_coverage.tsv") > 255:
            raise ValueError(f"{role} filename exceeds 255 bytes")
    if tumor == normal:
        raise ValueError("tumor and normal must have distinct sample names")

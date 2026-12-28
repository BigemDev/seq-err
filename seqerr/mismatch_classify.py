"""
mismatch_classify.py

Classifies detected mismatches as either known variants (present in VCF) or sequencing errors.

"""
from __future__ import annotations

from bisect import bisect_left
from typing import Iterable

from .bam_reader import Mismatch


def classify_mismatches(
    mismatches: Iterable[Mismatch],
    variant_positions: set[tuple[str, int, str, str]],
    covered_sites: dict[str, list[int]] | None = None,
) -> tuple[list[Mismatch], list[Mismatch]]:
    errors: list[Mismatch] = []
    variants: list[Mismatch] = []

    for m in mismatches:
        key = (m.chrom, m.ref_pos, m.ref_base, m.read_base)
        if covered_sites is not None:
            sites = covered_sites.get(m.chrom, [])
            index = bisect_left(sites, m.ref_pos)
            is_variant = index < len(sites) and sites[index] == m.ref_pos
        else:
            is_variant = key in variant_positions
        if is_variant:
            variants.append(m)
        else:
            errors.append(m)

    return errors, variants

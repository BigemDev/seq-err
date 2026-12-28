"""
vcf_reader.py

Loads variant positions from a VCF/BCF file, used to distinguish known variants from sequencing errors.

"""
from __future__ import annotations

from collections import defaultdict
from pathlib import Path
from typing import Optional

import pysam


def load_variant_positions(
    vcf_path: str | Path,
    min_qual: Optional[float] = None,
    pass_only: bool = True,
    threads: int = 1,
) -> set[tuple[str, int, str, str]]:

    positions: set[tuple[str, int, str, str]] = set()
    with pysam.VariantFile(str(vcf_path), threads=max(1, threads)) as vcf:
        for rec in vcf:
            if pass_only and rec.filter.keys() and "PASS" not in rec.filter.keys():
                continue
            if min_qual is not None and rec.qual is not None and rec.qual < min_qual:
                continue
            for alt in rec.alts or ():
                positions.add((rec.chrom, rec.pos, rec.ref, alt))
    return positions


def variant_sites(*position_sets: set[tuple[str, int, str, str]]) -> dict[str, list[int]]:
    """Return sorted, unique 1-based positions covered by VCF REF alleles."""
    sites: dict[str, set[int]] = defaultdict(set)
    for positions in position_sets:
        for chrom, pos, ref, _ in positions:
            sites[chrom].update(range(pos, pos + len(ref)))
    return {chrom: sorted(positions) for chrom, positions in sites.items()}


def validate_vcf_bam_contigs(vcf_path: str | Path, bam_path: str | Path) -> None:
    """Reject a VCF and BAM with no contig names in common."""
    with pysam.VariantFile(str(vcf_path)) as vcf:
        vcf_contigs = set(vcf.header.contigs)
    with pysam.AlignmentFile(str(bam_path), "rb") as bam:
        bam_contigs = set(bam.references)
    if not vcf_contigs.intersection(bam_contigs):
        raise ValueError(
            f"VCF {vcf_path} shares no contig names with BAM {bam_path}"
        )

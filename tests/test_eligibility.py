import csv

import pysam
import pytest

from seqerr.bam_reader import extract_errors_parallel
from seqerr.vcf_reader import variant_sites
from seqerr.vcf_reader import validate_vcf_bam_contigs


def _write_single_read_bam(tmp_path, reference, sequence):
    bam_path = tmp_path / "reads.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": "chr1", "LN": len(reference)}]}
    with pysam.AlignmentFile(bam_path, "wb", header=header) as bam:
        read = pysam.AlignedSegment(bam.header)
        read.query_name = "synthetic"
        read.query_sequence = sequence
        read.flag = 0
        read.reference_id = 0
        read.reference_start = 0
        read.mapping_quality = 60
        read.cigar = [(0, len(reference))]
        read.query_qualities = pysam.qualitystring_to_array("I" * len(reference))
        bam.write(read)
    pysam.index(str(bam_path))
    return bam_path


def _write_vcf(path, records):
    with open(path, "w") as out:
        out.write("##fileformat=VCFv4.2\n")
        out.write("##contig=<ID=chr1,length=12>\n")
        out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for pos, ref, alt in records:
            out.write(f"chr1\t{pos}\t.\t{ref}\t{alt}\t60\tPASS\t.\n")


def test_extraction_uses_site_union_for_errors_variants_and_calibration(tmp_path):
    reference = "ACGTACGTACGT"
    fasta = tmp_path / "reference.fa"
    fasta.write_text(f">chr1\n{reference}\n")
    pysam.faidx(str(fasta))

    # Position 2 is variant only in sample B; both observed bases at the
    # position must be excluded. Positions 6-7 are one two-base VCF record.
    vcf_a, vcf_b = tmp_path / "a.vcf", tmp_path / "b.vcf"
    _write_vcf(vcf_a, [])
    _write_vcf(vcf_b, [(2, "C", "G"), (6, "CG", "TA")])
    site_union = variant_sites({
        ("chr1", 2, "C", "G"),
        ("chr1", 6, "CG", "TA"),
    })

    # pos2 and pos6-7 disagree with the reference at variant sites; pos4 is
    # the only sequencing error; pos9 is an N call and is not an error/base.
    bam = _write_single_read_bam(tmp_path, reference, "ATGCATATNCGT")
    result = extract_errors_parallel(
        bam, "sample-a", tmp_path / "errors.csv", tmp_path / "variants.csv",
        reference_fasta=fasta,
        variant_positions=set(),  # deliberately only the other VCF has records
        variant_sites=site_union,
        threads=1,
        window_size=12,
    )

    with open(result.errors_csv, newline="") as handle:
        errors = list(csv.DictReader(handle))
    with open(result.variants_csv, newline="") as handle:
        variants = list(csv.DictReader(handle))

    assert [(row["ref_pos"], row["read_base"]) for row in errors] == [("4", "C")]
    assert [(row["ref_pos"], row["read_base"]) for row in variants] == [
        ("2", "T"), ("6", "T"), ("7", "A")]
    assert result.n_errors == sum(result.error_hist.values()) == 1
    assert sum(result.calib_error_hist.values()) == 1
    assert sum(result.calib_total_hist.values()) == 8


def test_confident_bed_restricts_errors_and_calibration(tmp_path):
    reference = "ACGTACGTACGT"
    fasta = tmp_path / "reference.fa"
    fasta.write_text(f">chr1\n{reference}\n")
    pysam.faidx(str(fasta))
    bam = _write_single_read_bam(tmp_path, reference, "ATGCATATACGT")
    bed = tmp_path / "confident.bed"
    bed.write_text("chr1\t1\t4\n")

    from seqerr.bam_reader import load_bed_intervals
    result = extract_errors_parallel(
        bam, "sample", tmp_path / "errors.csv", tmp_path / "variants.csv",
        reference_fasta=fasta, threads=1, window_size=12,
        confident_intervals=load_bed_intervals(bed),
    )
    with open(result.errors_csv, newline="") as handle:
        errors = list(csv.DictReader(handle))
    assert [(row["ref_pos"], row["read_base"]) for row in errors] == [
        ("2", "T"), ("4", "C")]
    assert sum(result.calib_total_hist.values()) == 3
    assert sum(result.calib_error_hist.values()) == result.n_errors == 2


def test_vcf_without_bam_contig_overlap_fails(tmp_path):
    bam = _write_single_read_bam(tmp_path, "ACGT", "ACGT")
    vcf = tmp_path / "variants.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n##contig=<ID=chr2,length=4>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    )
    with pytest.raises(ValueError, match="shares no contig names"):
        validate_vcf_bam_contigs(vcf, bam)


def test_reverse_read_cycle_substitution_and_context_use_sequencing_orientation(tmp_path):
    reference = "ACGTACGTACGT"
    fasta = tmp_path / "reference.fa"
    fasta.write_text(f">chr1\n{reference}\n")
    pysam.faidx(str(fasta))
    bam_path = tmp_path / "reverse.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": "chr1", "LN": len(reference)}]}
    with pysam.AlignmentFile(bam_path, "wb", header=header) as bam:
        read = pysam.AlignedSegment(bam.header)
        read.query_name = "reverse-clipped"
        read.query_sequence = "NAAGTACN"
        read.flag = 16 | 64
        read.reference_id = 0
        read.reference_start = 0
        read.mapping_quality = 60
        read.cigartuples = [(5, 1), (4, 1), (0, 6), (4, 1), (5, 2)]
        read.query_qualities = pysam.qualitystring_to_array("I" * 8)
        bam.write(read)
    pysam.index(str(bam_path))

    result = extract_errors_parallel(
        bam_path, "reverse", tmp_path / "errors.csv", tmp_path / "variants.csv",
        reference_fasta=fasta, threads=1, window_size=12,
    )
    metrics = result.analytics
    assert result.n_errors == 1
    assert metrics["cycle_bases"][0, 8] == 1
    assert metrics["cycle_errors"][0, 8] == 1
    # Alignment-orientation C>A becomes sequencing-orientation G>T.
    assert metrics["reference_bases"][2] == 2
    assert metrics["substitution_errors"][2 * 4 + 3] == 1
    # Two preceding reference bases in sequencing orientation are A,C.
    assert metrics["context_errors"][0 * 4 + 1] == 1

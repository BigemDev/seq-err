import csv
import subprocess
import sys

import pysam

from seqerr.bam_reader import extract_errors_parallel
from seqerr.igv_review import run_igv_review


def _review_inputs(tmp_path):
    reference = "A" * 300
    fasta = tmp_path / "reference.fa"
    fasta.write_text(f">chr1\n{reference}\n")
    pysam.faidx(str(fasta))
    bam_path = tmp_path / "reads.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": "chr1", "LN": len(reference)}]}
    with pysam.AlignmentFile(bam_path, "wb", header=header) as bam:
        for i in range(10):
            read = pysam.AlignedSegment(bam.header)
            read.query_name = f"read-{i}"
            sequence = list("A" * 100)
            sequence[20 + i] = "C"
            read.query_sequence = "".join(sequence)
            read.flag = 0
            read.reference_id = 0
            read.reference_start = 0
            read.mapping_quality = 60
            read.cigartuples = [(0, 100)]
            read.query_qualities = pysam.qualitystring_to_array("I" * 100)
            bam.write(read)
    pysam.index(str(bam_path))
    errors = tmp_path / "errors.csv"
    extract_errors_parallel(
        bam_path, "synthetic", errors, tmp_path / "variants.csv",
        reference_fasta=fasta, threads=1, window_size=300,
    )
    return fasta, bam_path, errors


def _read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def test_review_tsv_evidence_and_seeded_sampling(tmp_path):
    fasta, bam, errors = _review_inputs(tmp_path)
    out_a, out_b = tmp_path / "review-a", tmp_path / "review-b"
    path_a = run_igv_review(
        [("synthetic", bam, errors)], fasta, out_a,
        n=4, seed=37, no_screenshots=True,
    )
    path_b = run_igv_review(
        [("synthetic", bam, errors)], fasta, out_b,
        n=4, seed=37, no_screenshots=True,
    )
    rows_a, rows_b = _read_tsv(path_a), _read_tsv(path_b)
    assert len(rows_a) == len(rows_b) == 4
    assert [(row["site"], row["read_name"]) for row in rows_a] == [
        (row["site"], row["read_name"]) for row in rows_b]
    assert all(row["depth"] == "10" for row in rows_a)
    assert all(row["alt_count"] == "1" for row in rows_a)
    assert all(row["alt_fraction"] == "0.100000" for row in rows_a)
    assert all(row["auto_flag"] == "low_alt_support" for row in rows_a)
    assert all(row["verdict"] == "" and row["snapshot_file"] == "" for row in rows_a)


def test_review_q_stratification_samples_each_bin(tmp_path):
    fasta, bam, errors = _review_inputs(tmp_path)
    with open(errors, newline="") as fh:
        rows = list(csv.DictReader(fh))
    for index, row in enumerate(rows):
        row["base_qual"] = "10" if index < 5 else "35"
    with open(errors, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    review = run_igv_review(
        [("synthetic", bam, errors)], fasta, tmp_path / "stratified",
        n=2, seed=5, q_bins=["0-20", "30-40"], no_screenshots=True,
    )
    selected = _read_tsv(review)
    assert len(selected) == 4
    assert sum(row["declared_q"] == "10" for row in selected) == 2
    assert sum(row["declared_q"] == "35" for row in selected) == 2


def test_review_writes_nonempty_igv_snapshots(tmp_path):
    fasta, bam, errors = _review_inputs(tmp_path)
    out_dir = tmp_path / "screenshots"
    result = subprocess.run([
        sys.executable, "-m", "seqerr.pipeline", "igv-review",
        "--sample", "synthetic", str(bam), str(errors),
        "--reference", str(fasta), "--out-dir", str(out_dir),
        "--n", "2", "--seed", "19",
    ], capture_output=True, text=True)
    assert result.returncode == 0, result.stdout + result.stderr
    review = out_dir / "review.tsv"
    rows = _read_tsv(review)
    assert len(rows) == 2
    for row in rows:
        snapshot = out_dir / row["snapshot_file"]
        assert snapshot.is_file() and snapshot.stat().st_size > 0

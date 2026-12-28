import gzip

import pytest

from seqerr.run_all import _validate_read_pair, _validate_run_inputs
from seqerr import pipeline


def _write_fastq_gz(path, read_name):
    with gzip.open(path, "wt") as fastq:
        fastq.write(f"@{read_name}\nACGT\n+\nIIII\n")


def test_validate_read_pair_accepts_matching_gzipped_mates(tmp_path):
    r1 = tmp_path / "sample_1.fq.gz"
    r2 = tmp_path / "sample_2.fq.gz"
    _write_fastq_gz(r1, "read-1/1")
    _write_fastq_gz(r2, "read-1/2")

    _validate_read_pair("sample", str(r1), str(r2))


def test_validate_read_pair_rejects_mismatched_first_read_names(tmp_path):
    r1 = tmp_path / "sample_1.fq.gz"
    r2 = tmp_path / "sample_2.fq.gz"
    _write_fastq_gz(r1, "read-1/1")
    _write_fastq_gz(r2, "different-read/2")

    with pytest.raises(ValueError, match="first read names do not match"):
        _validate_read_pair("sample", str(r1), str(r2))


def test_validate_run_inputs_rejects_partial_read_pair(tmp_path):
    r1 = tmp_path / "sample_1.fq.gz"
    _write_fastq_gz(r1, "read-1/1")
    reference = tmp_path / "reference.fa"
    reference.write_text(">chr1\nACGT\n")

    with pytest.raises(ValueError, match="R1 and R2 must both be provided"):
        _validate_run_inputs(
            "sample_a", "sample_b", str(r1), None, None, None,
            None, None, str(reference), None, None, None,
            False, False, 128,
        )


def test_validate_run_inputs_rejects_bqsr_flag_for_two_fastq_sources(tmp_path):
    reference = tmp_path / "reference.fa"
    reference.write_text(">chr1\nACGT\n")
    a1, a2, b1, b2 = [tmp_path / name for name in ("a1.fq", "a2.fq", "b1.fq", "b2.fq")]
    for path, name in ((a1, "a/1"), (a2, "a/2"), (b1, "b/1"), (b2, "b/2")):
        path.write_text(f"@{name}\nACGT\n+\nIIII\n")

    with pytest.raises(ValueError, match="--bqsr requires --bam-a and --bam-b"):
        _validate_run_inputs(
            "sample_a", "sample_b", str(a1), str(a2), str(b1), str(b2),
            None, None, str(reference), None, None, None,
            False, True, 128,
        )


def test_map_cli_passes_sort_thread_limit(monkeypatch, tmp_path):
    calls = {}

    def fake_map(**kwargs):
        calls.update(kwargs)
        return 0

    monkeypatch.setattr(pipeline, "map_paired_bwa_mem", fake_map)
    pipeline.main([
        "map", "--reads1", "r1.fq.gz", "--reads2", "r2.fq.gz",
        "--reference", "ref.fa", "--out", str(tmp_path / "sample.bam"),
        "--technology", "sample", "--platform", "DNBSEQ",
        "--threads", "56", "--sort-threads", "7",
    ])

    assert calls["threads"] == 56
    assert calls["sort_threads"] == 7
    assert calls["platform"] == "DNBSEQ"

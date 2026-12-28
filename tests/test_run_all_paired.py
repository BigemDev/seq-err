import csv
import random
import re

import pysam
import pytest

from seqerr.run_all import run_all


def _make_reference(tmp_path, length=3000, seed=42):
    random.seed(seed)
    seq = "".join(random.choice("ACGT") for _ in range(length))
    fa = tmp_path / "ref.fa"
    fa.write_text(f">chr1\n{seq}\n")
    pysam.faidx(str(fa))
    return fa, seq


def _revcomp(s):
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))


def _make_paired_fastq(path1, path2, ref_seq, n_pairs, mismatch_offset,
                       mismatch_qual, base_qual=35, read_len=100, insert=300):
    l1, l2 = [], []
    for i in range(n_pairs):
        start = 200 + i * 400
        frag = ref_seq[start:start + insert]
        r1 = list(frag[:read_len])
        r2 = list(_revcomp(frag)[:read_len])
        r1[mismatch_offset] = "A" if r1[mismatch_offset] != "A" else "C"
        r2[mismatch_offset] = "A" if r2[mismatch_offset] != "A" else "C"
        q = "".join(chr(33 + (mismatch_qual if j == mismatch_offset else base_qual))
                    for j in range(read_len))
        l1.append(f"@pair{i}/1\n{''.join(r1)}\n+\n{q}\n")
        l2.append(f"@pair{i}/2\n{''.join(r2)}\n+\n{q}\n")
    path1.write_text("".join(l1))
    path2.write_text("".join(l2))


def test_run_all_end_to_end(tmp_path, capsys):
    ref_fa, ref_seq = _make_reference(tmp_path)

    ill1, ill2 = tmp_path / "ill_1.fq", tmp_path / "ill_2.fq"
    bgi1, bgi2 = tmp_path / "bgi_1.fq", tmp_path / "bgi_2.fq"
    _make_paired_fastq(ill1, ill2, ref_seq, 5, mismatch_offset=40, mismatch_qual=2)
    _make_paired_fastq(bgi1, bgi2, ref_seq, 5, mismatch_offset=40, mismatch_qual=38)

    out_dir = tmp_path / "results"
    a, b = run_all(
        out_dir=out_dir,
        label_a="illumina", label_b="bgi",
        reads_a1=str(ill1), reads_a2=str(ill2),
        reads_b1=str(bgi1), reads_b2=str(bgi2),
        reference=str(ref_fa),
        min_mapq=0,
    )

    assert a.n_errors == 10
    assert b.n_errors == 10
    assert a.distribution.mean_qual == 2.0
    assert b.distribution.mean_qual == 38.0

    assert (out_dir / "comparison_summary.txt").exists()
    assert "natural genetic variation cannot be excluded" in (
        out_dir / "comparison_summary.txt").read_text()
    for bam_path, expected_platform in ((a.bam_path, "ILLUMINA"),
                                        (b.bam_path, "DNBSEQ")):
        with pysam.AlignmentFile(str(bam_path), "rb") as bam:
            assert bam.header.to_dict()["RG"][0]["PL"] == expected_platform
    assert (out_dir / "illumina" / "errors.csv").exists()
    assert all(path.exists() for path in (
        out_dir / "illumina" / "calibration.csv",
        out_dir / "bgi" / "calibration.csv",
        out_dir / "illumina" / "error_qual_histogram.png",
        out_dir / "bgi" / "error_qual_histogram.png",
        out_dir / "calibration.png",
        out_dir / "reference_match_by_technology.csv",
        out_dir / "reference_match_by_technology.png",
        out_dir / "illumina" / "declared_vs_empirical_q.csv",
        out_dir / "illumina" / "declared_vs_empirical_q.png",
        out_dir / "illumina" / "delta_q.csv",
        out_dir / "illumina" / "delta_q.png",
        out_dir / "illumina" / "cycle_r1.csv",
        out_dir / "illumina" / "cycle_r1.png",
        out_dir / "illumina" / "cycle_r2.csv",
        out_dir / "illumina" / "cycle_r2.png",
        out_dir / "illumina" / "substitution.csv",
        out_dir / "illumina" / "substitution.png",
        out_dir / "illumina" / "context_2mer.csv",
        out_dir / "illumina" / "context_2mer.png",
    ))
    with (out_dir / "reference_match_by_technology.csv").open(newline="") as fh:
        match_rows = {row["technology"]: row for row in csv.DictReader(fh)}
    assert match_rows["illumina"]["eligible_bases"] == "1000"
    assert match_rows["illumina"]["reference_match_rate"] == "0.99"
    assert match_rows["bgi"]["mismatches_per_million"] == "10000.0"

    with pysam.AlignmentFile(str(a.bam_path)) as bam:
        recs = list(bam)
    assert any(r.is_read1 for r in recs) and any(r.is_read2 for r in recs)
    assert all(r.is_paired for r in recs)

    verbose = capsys.readouterr().out
    assert re.search(r"^\d{4}-\d\d-\d\dT[^ ]+ INFO \[run\] starting", verbose, re.M)
    assert "TOOL [map:illumina:bwa]" in verbose
    assert "command complete [samtools index:illumina]" in verbose
    assert "bwa mem -t 3" in verbose
    assert "samtools sort -@ 1" in verbose

    quiet_dir = tmp_path / "quiet-results"
    run_all(
        out_dir=quiet_dir, label_a="illumina", label_b="bgi",
        bam_a=str(a.bam_path), bam_b=str(b.bam_path), reference=str(ref_fa),
        min_mapq=0, quiet=True,
    )
    quiet_output = capsys.readouterr().out
    assert " INFO " not in quiet_output
    assert " SUMMARY " in quiet_output
    assert " WARNING " in quiet_output

    def result_files(directory):
        return {
            path.relative_to(directory): path.read_bytes()
            for path in directory.rglob("*")
            if path.is_file() and path.suffix in {".csv", ".png", ".txt"}
        }
    assert result_files(out_dir) == result_files(quiet_dir)


def test_run_all_requires_both_read_files(tmp_path):
    with pytest.raises(ValueError, match="R1 and R2 must both be provided"):
        run_all(out_dir=tmp_path, label_a="a", label_b="b", reads_a1="r1.fq")

import csv
import json
import math
import random
import subprocess
import sys
from pathlib import Path

import pysam
import pytest

from seqerr.bqsr_compare import (
    compare_bqsr_samples,
    summarize_bam_by_sample,
)
from seqerr.run_all import main as run_all_cli, run_all


SAMPLE_RATES = {"sample_a": 0.10, "sample_b": 0.20, "sample_c": 0.50}
N_READS = 40
READ_LENGTH = 50


def generate_synthetic_bams(
    output_dir,
    seed=1729,
    before_samples=None,
    after_samples=None,
    before_counts=None,
    after_counts=None,
):
    """Create deterministic multi-sample BAMs with known error rates and qualities."""
    output_dir.mkdir(parents=True, exist_ok=True)
    before_samples = tuple(SAMPLE_RATES if before_samples is None else before_samples)
    after_samples = tuple(SAMPLE_RATES if after_samples is None else after_samples)
    before_counts = before_counts or {}
    after_counts = after_counts or {}
    rng = random.Random(seed)
    reference_sequence = "ACGT" * (N_READS * READ_LENGTH // 4)
    reference = output_dir / "reference.fa"
    reference.write_text(f">chr1\n{reference_sequence}\n")
    pysam.faidx(str(reference))

    read_sequences = {}
    for sample, rate in SAMPLE_RATES.items():
        errors_per_read = round(rate * READ_LENGTH)
        for read_index in range(N_READS):
            start = read_index * READ_LENGTH
            sequence = list(reference_sequence[start:start + READ_LENGTH])
            for pos in rng.sample(range(READ_LENGTH), errors_per_read):
                alternatives = [base for base in "ACGT" if base != sequence[pos]]
                sequence[pos] = alternatives[rng.randrange(len(alternatives))]
            read_sequences[(sample, read_index)] = "".join(sequence)

    def write_bam(path, samples, counts, recalibrated):
        header = {
            "HD": {"VN": "1.6", "SO": "coordinate"},
            "SQ": [{"SN": "chr1", "LN": len(reference_sequence)}],
            "RG": [{"ID": f"rg_{sample}", "SM": sample} for sample in samples],
        }
        with pysam.AlignmentFile(str(path), "wb", header=header) as bam:
            entries = []
            for sample in samples:
                count = counts.get(sample, N_READS)
                for read_index in range(count):
                    entries.append((read_index, sample, read_index))
            for _, sample, read_index in sorted(entries):
                read = pysam.AlignedSegment(bam.header)
                read.query_name = f"{sample}_{read_index:03d}"
                read.query_sequence = read_sequences[(sample, read_index)]
                read.flag = 0
                read.reference_id = 0
                read.reference_start = read_index * READ_LENGTH
                read.mapping_quality = 60
                read.cigarstring = f"{READ_LENGTH}M"
                if recalibrated:
                    quality = round(-10 * math.log10(SAMPLE_RATES[sample]))
                else:
                    quality = 30
                read.query_qualities = pysam.qualitystring_to_array(
                    chr(33 + quality) * READ_LENGTH
                )
                read.set_tag("RG", f"rg_{sample}")
                bam.write(read)
        pysam.index(str(path))

    before = output_dir / "before.bam"
    after = output_dir / "after.bam"
    write_bam(before, before_samples, before_counts, False)
    write_bam(after, after_samples, after_counts, True)
    return before, after, reference


def _read_report(before, after, reference):
    return compare_bqsr_samples(
        summarize_bam_by_sample(before, reference),
        summarize_bam_by_sample(after, reference),
    )


def test_sample_metrics_and_calibration_are_not_pooled(tmp_path):
    before, after, reference = generate_synthetic_bams(tmp_path)
    report = _read_report(before, after, reference)
    samples = {entry["sample"]: entry for entry in report["samples"]}

    assert set(samples) == set(SAMPLE_RATES)
    for sample, rate in SAMPLE_RATES.items():
        result = samples[sample]
        recalibrated_q = round(-10 * math.log10(rate))
        assert result["status"] == "matched"
        assert result["counts"] == {
            "reads_before": N_READS,
            "reads_after": N_READS,
            "reads_delta": 0,
            "bases_before": N_READS * READ_LENGTH,
            "bases_after": N_READS * READ_LENGTH,
            "bases_delta": 0,
        }
        assert result["quality"]["mean_before"] == 30
        assert result["quality"]["mean_after"] == recalibrated_q
        assert result["quality"]["median_before"] == 30
        assert result["quality"]["median_after"] == recalibrated_q
        assert result["quality"]["histogram_before"] == {"30": N_READS * READ_LENGTH}
        assert result["quality"]["histogram_after"] == {
            str(recalibrated_q): N_READS * READ_LENGTH
        }
        assert result["quality"]["mean_delta"] == recalibrated_q - 30

        n_errors = round(rate * READ_LENGTH) * N_READS
        observed_rate = n_errors / (N_READS * READ_LENGTH)
        match = result["reference_match"]
        assert match["available"] is True
        assert match["before"]["eligible_bases"] == N_READS * READ_LENGTH
        assert match["after"]["eligible_bases"] == N_READS * READ_LENGTH
        assert match["before"]["reference_mismatches"] == n_errors
        assert match["after"]["reference_mismatches"] == n_errors
        assert match["before"]["reference_match_rate"] == 1 - observed_rate
        assert match["after"]["reference_match_rate"] == 1 - observed_rate
        assert match["before"]["mismatches_per_million"] == observed_rate * 1_000_000
        assert match["after"]["mismatches_per_million"] == observed_rate * 1_000_000
        assert result["calibration"]["bins_before"]["30"] == {
            "n_bases": N_READS * READ_LENGTH,
            "n_errors": n_errors,
            "error_rate": observed_rate,
        }
        assert result["calibration"]["bins_after"][str(recalibrated_q)]["error_rate"] == observed_rate
        assert result["calibration"]["error_after"] < result["calibration"]["error_before"]


def test_fixed_seed_generator_is_byte_identical(tmp_path):
    first = generate_synthetic_bams(tmp_path / "first", seed=91)
    second = generate_synthetic_bams(tmp_path / "second", seed=91)
    for first_path, second_path in zip(first, second):
        assert first_path.read_bytes() == second_path.read_bytes()
    for name in ("before.bam.bai", "after.bam.bai", "reference.fa.fai"):
        first_index = tmp_path / "first" / name
        second_index = tmp_path / "second" / name
        assert first_index.read_bytes() == second_index.read_bytes()


def test_sample_present_only_before_is_reported(tmp_path):
    before, after, reference = generate_synthetic_bams(
        tmp_path, after_samples=("sample_a", "sample_b")
    )
    samples = {
        entry["sample"]: entry
        for entry in _read_report(before, after, reference)["samples"]
    }
    missing = samples["sample_c"]
    assert missing["status"] == "missing_after"
    assert missing["present_before"] is True
    assert missing["present_after"] is False
    assert missing["counts"]["reads_before"] == N_READS
    assert missing["counts"]["reads_after"] is None


def test_read_and_base_count_mismatch_is_reported(tmp_path):
    before, after, reference = generate_synthetic_bams(
        tmp_path, after_counts={"sample_a": N_READS - 1}
    )
    samples = {
        entry["sample"]: entry
        for entry in _read_report(before, after, reference)["samples"]
    }
    mismatch = samples["sample_a"]
    assert mismatch["status"] == "count_mismatch"
    assert mismatch["counts"]["reads_delta"] == -1
    assert mismatch["counts"]["bases_delta"] == -READ_LENGTH


def test_empty_sample_is_kept_from_read_group_header(tmp_path):
    before, after, reference = generate_synthetic_bams(
        tmp_path,
        before_counts={"sample_c": 0},
        after_counts={"sample_c": 0},
    )
    samples = {
        entry["sample"]: entry
        for entry in _read_report(before, after, reference)["samples"]
    }
    empty = samples["sample_c"]
    assert empty["status"] == "matched"
    assert empty["counts"]["reads_before"] == 0
    assert empty["counts"]["bases_before"] == 0
    assert empty["quality"]["mean_before"] is None
    assert empty["calibration"]["error_before"] is None


def test_known_variant_site_is_excluded_from_calibration(tmp_path):
    before, _, reference = generate_synthetic_bams(tmp_path)
    stats = summarize_bam_by_sample(
        before, reference, variant_sites={"chr1": [1]}
    )["sample_a"]
    assert stats.n_bases == N_READS * READ_LENGTH - 1
    assert stats.quality_histogram[30] == N_READS * READ_LENGTH - 1
    assert stats.calibration_total_histogram[30] == N_READS * READ_LENGTH - 1


def test_bqsr_compare_cli_writes_json_report(tmp_path):
    before, after, reference = generate_synthetic_bams(tmp_path)
    output = tmp_path / "nested" / "comparison.json"
    result = subprocess.run(
        [
            sys.executable, "-m", "seqerr.pipeline", "bqsr", "compare",
            "--bam-before", str(before), "--bam-after", str(after),
            "--reference", str(reference), "--out", str(output),
        ],
        check=True,
        capture_output=True,
        text=True,
    )
    assert "wrote" in result.stdout
    data = json.loads(output.read_text())
    assert [entry["sample"] for entry in data["samples"]] == list(SAMPLE_RATES)
    assert data["samples"][0]["calibration"]["available"] is True
    assert output.with_name("comparison_reference_match.csv").is_file()
    assert output.with_name("comparison_reference_match.png").stat().st_size > 0
    with output.with_name("comparison_reference_match.csv").open(newline="") as fh:
        rows = list(csv.DictReader(fh))
    assert len(rows) == 2 * len(SAMPLE_RATES)
    assert {row["phase"] for row in rows} == {"before", "after"}
    assert all(row["mismatches_per_million"] for row in rows)


def test_legacy_bqsr_command_remains_available(tmp_path):
    before, after, reference = generate_synthetic_bams(tmp_path)
    output = tmp_path / "legacy-deltas.csv"
    subprocess.run(
        [
            sys.executable, "-m", "seqerr.pipeline", "bqsr",
            "--bam-before", str(before), "--bam-after", str(after),
            "--technology", "synthetic", "--reference", str(reference),
            "--out", str(output), "--threads", "1",
        ],
        check=True,
        capture_output=True,
        text=True,
    )
    assert output.read_text().startswith("read_name,chrom,ref_pos,")


def test_normal_pipeline_bqsr_flag_uses_bam_arguments(tmp_path):
    before, after, reference = generate_synthetic_bams(tmp_path / "inputs")
    output_dir = tmp_path / "pipeline-output"
    run_all_cli([
        "--bam-a", str(before), "--bam-b", str(after),
        "--reference", str(reference), "--out-dir", str(output_dir),
        "--bqsr", "--threads", "2",
    ])
    report = json.loads((output_dir / "bqsr_comparison.json").read_text())
    assert [sample["sample"] for sample in report["samples"]] == list(SAMPLE_RATES)
    assert all(sample["status"] == "matched" for sample in report["samples"])
    assert (output_dir / "bqsr_comparison_reference_match.csv").is_file()
    assert (output_dir / "bqsr_comparison_reference_match.png").stat().st_size > 0


def test_normal_pipeline_bqsr_flag_requires_bam_inputs(tmp_path):
    with pytest.raises(ValueError, match="requires --bam-a and --bam-b"):
        run_all(
            out_dir=tmp_path,
            label_a="before",
            label_b="after",
            bqsr=True,
        )


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description="Generate deterministic BQSR comparison BAMs")
    parser.add_argument("output_dir")
    args = parser.parse_args()
    paths = generate_synthetic_bams(Path(args.output_dir))
    for path in paths:
        print(path)

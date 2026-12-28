"""
bqsr_compare.py

Compares base qualities at matching read positions before and after BQSR recalibration.

"""
from __future__ import annotations

import csv
import json
import multiprocessing as mp
from bisect import bisect_left
from collections import Counter
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

import pysam

from .bam_reader import Mismatch, _in_intervals, _min_mapq_ok, plan_windows
from .logging_utils import progress


@dataclass
class BqsrDelta:
    read_name: str
    chrom: str
    ref_pos: int
    ref_base: str
    read_base: str
    qual_before: int
    qual_after: int
    delta: int  # qual_after - qual_before
    mapq_before: int
    mapq_after: int


@dataclass
class SampleBqsrStats:
    sample: str
    n_reads: int
    n_bases: int
    quality_histogram: dict[int, int]
    calibration_total_histogram: dict[int, int]
    calibration_error_histogram: dict[int, int]


_SUMMARY_WORKER: dict = {}


def _new_sample_summary() -> dict:
    return {
        "n_reads": 0,
        "n_bases": 0,
        "quality_histogram": Counter(),
        "calibration_total_histogram": Counter(),
        "calibration_error_histogram": Counter(),
    }


def _summary_worker_init(cfg: dict) -> None:
    _SUMMARY_WORKER.clear()
    _SUMMARY_WORKER.update(cfg)
    _SUMMARY_WORKER["bam"] = pysam.AlignmentFile(
        str(cfg["bam_path"]), "rb", threads=1
    )
    reference = cfg["reference"]
    _SUMMARY_WORKER["fasta"] = pysam.FastaFile(reference) if reference else None


def _accumulate_read_summary(read, stats: dict, rg_samples: dict[str, str],
                             fasta, variant_sites: dict[str, list[int]],
                             min_mapq: int, confident_intervals=None) -> None:
    if not _min_mapq_ok(read, min_mapq):
        return
    if read.query_sequence is None or read.query_qualities is None:
        return
    if not read.has_tag("RG") or read.get_tag("RG") not in rg_samples:
        raise ValueError(f"Read {read.query_name!r} has no known read group")

    sample_stats = stats[rg_samples[read.get_tag("RG")]]
    sample_stats["n_reads"] += 1
    sequence = read.query_sequence.upper()
    qualities = read.query_qualities
    reference_sequence = None
    if fasta is not None:
        reference_sequence = fasta.fetch(
            read.reference_name, read.reference_start, read.reference_end
        ).upper()
    else:
        try:
            reference_sequence = read.get_reference_sequence().upper()
        except (ValueError, KeyError):
            pass
    sites = variant_sites.get(read.reference_name, [])

    for query_pos, reference_pos in read.get_aligned_pairs(matches_only=True):
        quality = qualities[query_pos]
        read_base = sequence[query_pos]
        if read_base not in "ACGT":
            continue
        if not _in_intervals(confident_intervals, read.reference_name, reference_pos):
            continue
        if reference_sequence is None:
            continue
        ref_base = reference_sequence[reference_pos - read.reference_start]
        if ref_base not in "ACGT":
            continue
        site_index = bisect_left(sites, reference_pos + 1)
        if site_index < len(sites) and sites[site_index] == reference_pos + 1:
            continue
        sample_stats["n_bases"] += 1
        quality_hist = sample_stats["quality_histogram"]
        quality_hist[quality] += 1
        total_hist = sample_stats["calibration_total_histogram"]
        total_hist[quality] += 1
        if ref_base != read_base:
            sample_stats["calibration_error_histogram"][quality] += 1


def _summarize_window(task: tuple[int, str, int, int]) -> dict[str, dict]:
    _, chrom, start, end = task
    bam = _SUMMARY_WORKER["bam"]
    rg_samples = _SUMMARY_WORKER["rg_samples"]
    stats = {sample: _new_sample_summary()
             for sample in _SUMMARY_WORKER["samples"]}
    for read in bam.fetch(chrom, start, end):
        # Reads spanning a window boundary are fetched by both windows. Assign
        # each read to the window containing its alignment start.
        if not start <= read.reference_start < end:
            continue
        _accumulate_read_summary(
            read, stats, rg_samples, _SUMMARY_WORKER["fasta"],
            _SUMMARY_WORKER["variant_sites"], _SUMMARY_WORKER["min_mapq"],
            _SUMMARY_WORKER["confident_intervals"],
        )
    return stats


def _merge_sample_summaries(dst: dict, src: dict) -> None:
    for sample, source in src.items():
        target = dst[sample]
        target["n_reads"] += source["n_reads"]
        target["n_bases"] += source["n_bases"]
        target["quality_histogram"].update(source["quality_histogram"])
        target["calibration_total_histogram"].update(
            source["calibration_total_histogram"]
        )
        target["calibration_error_histogram"].update(
            source["calibration_error_histogram"]
        )


def summarize_bam_by_sample(
    bam_path: str | Path,
    reference_fasta: str | Path | None = None,
    min_mapq: int = 1,
    variant_sites: dict[str, list[int]] | None = None,
    threads: int = 1,
    confident_intervals=None,
) -> dict[str, SampleBqsrStats]:
    """Summarize quality and optional reference calibration metrics per RG sample."""
    with pysam.AlignmentFile(str(bam_path), "rb", threads=1) as bam:
        read_groups = bam.header.to_dict().get("RG", [])
        rg_samples: dict[str, str] = {}
        samples = set()
        for rg in read_groups:
            rg_id = rg.get("ID")
            sample = rg.get("SM")
            if not rg_id or not sample:
                raise ValueError(f"BAM read groups must have ID and SM fields: {bam_path}")
            rg_samples[rg_id] = sample
            samples.add(sample)

        if not samples:
            raise ValueError(f"BAM has no read groups with sample names: {bam_path}")
        has_index = bam.has_index()

    stats = {sample: _new_sample_summary() for sample in samples}
    if threads > 1 and has_index:
        windows = plan_windows(bam_path, 5_000_000)
        if windows:
            cfg = {
                "bam_path": str(bam_path),
                "reference": str(reference_fasta) if reference_fasta else None,
                "rg_samples": rg_samples,
                "samples": tuple(samples),
                "variant_sites": variant_sites or {},
                "min_mapq": min_mapq,
                "confident_intervals": confident_intervals,
            }
            try:
                ctx = mp.get_context("fork")
            except ValueError:
                ctx = mp.get_context()
            with ctx.Pool(min(threads, len(windows)), initializer=_summary_worker_init,
                          initargs=(cfg,)) as pool:
                done = 0
                for part in pool.imap_unordered(_summarize_window, windows):
                    _merge_sample_summaries(stats, part)
                    done += 1
                    if done % 25 == 0 or done == len(windows):
                        progress(f"[bqsr compare] {Path(bam_path).name}: "
                                 f"{done}/{len(windows)} windows done")
    else:
        with pysam.AlignmentFile(str(bam_path), "rb", threads=1) as bam:
            fasta = pysam.FastaFile(str(reference_fasta)) if reference_fasta else None
            try:
                for read in bam.fetch(until_eof=True):
                    _accumulate_read_summary(read, stats, rg_samples, fasta,
                                             variant_sites or {}, min_mapq,
                                             confident_intervals)
            finally:
                if fasta is not None:
                    fasta.close()

    return {
        sample: SampleBqsrStats(
            sample=sample,
            n_reads=sample_stats["n_reads"],
            n_bases=sample_stats["n_bases"],
            quality_histogram=dict(sample_stats["quality_histogram"]),
            calibration_total_histogram=dict(
                sample_stats["calibration_total_histogram"]
            ),
            calibration_error_histogram=dict(
                sample_stats["calibration_error_histogram"]
            ),
        )
        for sample, sample_stats in stats.items()
    }


def _quality_summary(stats: SampleBqsrStats | None) -> dict:
    if stats is None:
        return {"n_reads": None, "n_bases": None, "mean": None, "median": None,
                "histogram": {}}
    histogram = stats.quality_histogram
    n_bases = sum(histogram.values())
    ordered_qualities = sorted(histogram)

    def quality_at(index: int) -> int:
        cumulative = 0
        for quality in ordered_qualities:
            cumulative += histogram[quality]
            if index < cumulative:
                return quality
        raise IndexError(index)

    if n_bases:
        midpoint = n_bases // 2
        median = (quality_at(midpoint) if n_bases % 2 else
                  (quality_at(midpoint - 1) + quality_at(midpoint)) / 2)
        mean = sum(q * count for q, count in histogram.items()) / n_bases
    else:
        mean = median = None
    return {
        "n_reads": stats.n_reads,
        "n_bases": stats.n_bases,
        "mean": mean,
        "median": median,
        "histogram": {str(q): histogram[q] for q in ordered_qualities},
    }


def _calibration_error(stats: SampleBqsrStats | None) -> float | None:
    if stats is None or not stats.calibration_total_histogram:
        return None
    total_bases = sum(stats.calibration_total_histogram.values())
    weighted_error = 0.0
    for quality, n_bases in stats.calibration_total_histogram.items():
        observed_rate = stats.calibration_error_histogram.get(quality, 0) / n_bases
        expected_rate = 10 ** (-quality / 10)
        weighted_error += abs(observed_rate - expected_rate) * n_bases
    return weighted_error / total_bases


def _calibration_bins(stats: SampleBqsrStats | None) -> dict[str, dict]:
    if stats is None:
        return {}
    result = {}
    for quality in sorted(stats.calibration_total_histogram):
        n_bases = stats.calibration_total_histogram[quality]
        n_errors = stats.calibration_error_histogram.get(quality, 0)
        result[str(quality)] = {
            "n_bases": n_bases,
            "n_errors": n_errors,
            "error_rate": n_errors / n_bases,
        }
    return result


def _reference_match_metrics(stats: SampleBqsrStats | None) -> dict:
    if stats is None or stats.n_bases == 0:
        return {
            "available": False,
            "eligible_bases": None,
            "reference_matches": None,
            "reference_mismatches": None,
            "reference_match_rate": None,
            "reference_mismatch_rate": None,
            "mismatches_per_million": None,
            "expected_error_rate": None,
            "observed_expected_error_ratio": None,
        }

    eligible_bases = stats.n_bases
    mismatches = sum(stats.calibration_error_histogram.values())
    matches = eligible_bases - mismatches
    mismatch_rate = mismatches / eligible_bases
    expected_errors = sum(
        count * 10 ** (-quality / 10)
        for quality, count in stats.quality_histogram.items()
    )
    expected_rate = expected_errors / eligible_bases
    return {
        "available": True,
        "eligible_bases": eligible_bases,
        "reference_matches": matches,
        "reference_mismatches": mismatches,
        "reference_match_rate": matches / eligible_bases,
        "reference_mismatch_rate": mismatch_rate,
        "mismatches_per_million": mismatch_rate * 1_000_000,
        "expected_error_rate": expected_rate,
        "observed_expected_error_ratio": (
            mismatch_rate / expected_rate if expected_rate else None
        ),
    }


def compare_bqsr_samples(
    before: dict[str, SampleBqsrStats],
    after: dict[str, SampleBqsrStats],
) -> dict:
    """Build a JSON-ready report with a separate summary entry for each sample."""
    samples = []
    for sample in sorted(before.keys() | after.keys()):
        before_stats = before.get(sample)
        after_stats = after.get(sample)
        quality_before = _quality_summary(before_stats)
        quality_after = _quality_summary(after_stats)
        before_mean, after_mean = quality_before["mean"], quality_after["mean"]
        before_median, after_median = quality_before["median"], quality_after["median"]
        before_hist = before_stats.quality_histogram if before_stats else {}
        after_hist = after_stats.quality_histogram if after_stats else {}
        quality_delta_hist = {
            str(q): after_hist.get(q, 0) - before_hist.get(q, 0)
            for q in sorted(before_hist.keys() | after_hist.keys())
        }

        error_before = _calibration_error(before_stats)
        error_after = _calibration_error(after_stats)
        reference_before = _reference_match_metrics(before_stats)
        reference_after = _reference_match_metrics(after_stats)
        if before_stats is None:
            status = "missing_before"
        elif after_stats is None:
            status = "missing_after"
        elif (before_stats.n_reads != after_stats.n_reads or
              before_stats.n_bases != after_stats.n_bases):
            status = "count_mismatch"
        else:
            status = "matched"

        samples.append({
            "sample": sample,
            "status": status,
            "present_before": before_stats is not None,
            "present_after": after_stats is not None,
            "counts": {
                "reads_before": quality_before["n_reads"],
                "reads_after": quality_after["n_reads"],
                "reads_delta": (quality_after["n_reads"] - quality_before["n_reads"]
                                if before_stats and after_stats else None),
                "bases_before": quality_before["n_bases"],
                "bases_after": quality_after["n_bases"],
                "bases_delta": (quality_after["n_bases"] - quality_before["n_bases"]
                                if before_stats and after_stats else None),
            },
            "quality": {
                "mean_before": before_mean,
                "mean_after": after_mean,
                "mean_delta": (after_mean - before_mean
                               if before_mean is not None and after_mean is not None else None),
                "median_before": before_median,
                "median_after": after_median,
                "median_delta": (after_median - before_median
                                 if before_median is not None and after_median is not None else None),
                "histogram_before": quality_before["histogram"],
                "histogram_after": quality_after["histogram"],
                "histogram_delta": quality_delta_hist,
            },
            "calibration": {
                "available": before_stats is not None and after_stats is not None and
                              (bool(before_stats.calibration_total_histogram) or
                               bool(after_stats.calibration_total_histogram)),
                "error_before": error_before,
                "error_after": error_after,
                "error_delta": (error_after - error_before
                                if error_before is not None and error_after is not None else None),
                "bins_before": _calibration_bins(before_stats),
                "bins_after": _calibration_bins(after_stats),
            },
            "reference_match": {
                "available": reference_before["available"] or reference_after["available"],
                "paired_available": reference_before["available"] and reference_after["available"],
                "before": reference_before,
                "after": reference_after,
                "reference_match_rate_delta": (
                    reference_after["reference_match_rate"] -
                    reference_before["reference_match_rate"]
                    if reference_before["available"] and reference_after["available"]
                    else None
                ),
                "mismatches_per_million_delta": (
                    reference_after["mismatches_per_million"] -
                    reference_before["mismatches_per_million"]
                    if reference_before["available"] and reference_after["available"]
                    else None
                ),
            },
        })
    return {"samples": samples}


_REFERENCE_MATCH_FIELDS = [
    "sample", "status", "phase", "eligible_bases", "reference_matches",
    "reference_mismatches", "reference_match_rate", "reference_mismatch_rate",
    "mismatches_per_million", "expected_error_rate",
    "observed_expected_error_ratio",
]


def _write_reference_match_csv(report: dict, out_path: Path) -> None:
    with open(out_path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=_REFERENCE_MATCH_FIELDS)
        writer.writeheader()
        for sample in report["samples"]:
            metrics = sample["reference_match"]
            for phase in ("before", "after"):
                writer.writerow({
                    "sample": sample["sample"],
                    "status": sample["status"],
                    "phase": phase,
                    **{field: metrics[phase][field]
                       for field in _REFERENCE_MATCH_FIELDS[3:]},
                })


def _write_reference_match_plot(report: dict, out_path: Path) -> bool:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    samples = report["samples"]
    labels = [sample["sample"] for sample in samples]
    before = [
        sample["reference_match"]["before"]["mismatches_per_million"]
        if sample["reference_match"]["before"]["available"] else np.nan
        for sample in samples
    ]
    after = [
        sample["reference_match"]["after"]["mismatches_per_million"]
        if sample["reference_match"]["after"]["available"] else np.nan
        for sample in samples
    ]
    if not any(np.isfinite(value) for value in before + after):
        return False

    x = np.arange(len(labels))
    width = 0.38
    fig, ax = plt.subplots()
    ax.bar(x - width / 2, before, width, label="before BQSR", color="steelblue")
    ax.bar(x + width / 2, after, width, label="after BQSR", color="darkorange")
    ax.set_xticks(x, labels, rotation=25, ha="right")
    ax.set(xlabel="sample / technology", ylabel="reference mismatches per 1,000,000 eligible bases",
           title="Reference mismatch rate before and after BQSR")
    ax.legend()
    fig.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)
    return True


def write_bqsr_comparison_json(
    report: dict, out_path: str | Path,
) -> tuple[Path, Path | None]:
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    csv_path = out_path.with_name(f"{out_path.stem}_reference_match.csv")
    png_path = out_path.with_name(f"{out_path.stem}_reference_match.png")
    _write_reference_match_csv(report, csv_path)
    if _write_reference_match_plot(report, png_path):
        return csv_path, png_path
    return csv_path, None


def _index_by_key(mismatches: Iterable[Mismatch]) -> dict[tuple, Mismatch]:
    return {
        (m.read_name, m.chrom, m.ref_pos, m.is_read1): m
        for m in mismatches
    }


def compare_bqsr(
    mismatches_before: Iterable[Mismatch],
    mismatches_after: Iterable[Mismatch],
) -> list[BqsrDelta]:
    before_idx = _index_by_key(mismatches_before)
    after_idx = _index_by_key(mismatches_after)

    deltas = []
    for key, before in before_idx.items():
        after = after_idx.get(key)
        if after is None:
            continue
        deltas.append(
            BqsrDelta(
                read_name=before.read_name,
                chrom=before.chrom,
                ref_pos=before.ref_pos,
                ref_base=before.ref_base,
                read_base=before.read_base,
                qual_before=before.base_qual,
                qual_after=after.base_qual,
                delta=after.base_qual - before.base_qual,
                mapq_before=before.mapping_qual,
                mapq_after=after.mapping_qual,
            )
        )
    return deltas


def dropped_after_bqsr(
    mismatches_before: Iterable[Mismatch],
    mismatches_after: Iterable[Mismatch],
) -> list[Mismatch]:
    after_keys = {
        (m.read_name, m.chrom, m.ref_pos, m.is_read1) for m in mismatches_after
    }
    return [
        m
        for m in mismatches_before
        if (m.read_name, m.chrom, m.ref_pos, m.is_read1) not in after_keys
    ]


def write_bqsr_deltas_csv(deltas: list[BqsrDelta], out_path: str | Path) -> None:
    fields = list(BqsrDelta.__dataclass_fields__.keys())
    with open(out_path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields)
        writer.writeheader()
        for d in deltas:
            writer.writerow(d.__dict__)

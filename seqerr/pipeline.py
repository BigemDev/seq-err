"""
pipeline.py

CLI entry point exposing individual pipeline steps: map, extract, compare, bqsr.

"""
from __future__ import annotations

import argparse
import csv
import multiprocessing as mp
import sys
import traceback
import time
from collections import Counter
from pathlib import Path

from .run_all import map_paired_bwa_mem
from .bam_reader import iter_mismatches_parallel, extract_errors_parallel, load_bed_intervals
from .vcf_reader import (
    load_variant_positions,
    validate_vcf_bam_contigs,
    variant_sites,
)
from .mismatch_classify import classify_mismatches
from .bqsr_compare import (
    compare_bqsr,
    compare_bqsr_samples,
    dropped_after_bqsr,
    summarize_bam_by_sample,
    write_bqsr_comparison_json,
    write_bqsr_deltas_csv,
)
from .quality_stats import (
    QualityDistribution,
    plot_error_quality_histogram,
    summarize_comparison,
)
from .calibration import Calibration, summarize_calibration
from .analytics import write_analytics
from .igv_review import add_parser as add_igv_review_parser
from .logging_utils import configure_logging, error, progress, summary, summary_block, warning


def cmd_map(args: argparse.Namespace) -> None:
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    n = map_paired_bwa_mem(
        reads_r1=args.reads1,
        reads_r2=args.reads2,
        reference_fasta=args.reference,
        out_bam=out_path,
        label=args.technology,
        threads=args.threads,
        sort_threads=args.sort_threads,
        preset=args.preset,
        platform=args.platform,
    )
    progress(f"[map] wrote {n} aligned reads -> {out_path}")

def cmd_extract(args: argparse.Namespace) -> None:
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    if args.vcf:
        validate_vcf_bam_contigs(args.vcf, args.bam)
        variant_positions = load_variant_positions(args.vcf, threads=args.threads)
    else:
        warning("no variant source was provided; natural genetic variation "
                "cannot be excluded from mismatches")
        variant_positions = set()
    sites = variant_sites(variant_positions)
    confident_intervals = load_bed_intervals(args.confident_bed) if args.confident_bed else None
    res = extract_errors_parallel(
        bam_path=args.bam,
        technology=args.technology,
        errors_csv=out_dir / "errors.csv",
        variants_csv=out_dir / "variants.csv",
        reference_fasta=args.reference,
        variant_positions=variant_positions,
        variant_sites=sites,
        min_mapq=args.min_mapq,
        min_base_qual=args.min_base_qual,
        threads=args.threads,
        window_size=args.window_mb * 1_000_000,
        confident_intervals=confident_intervals,
    )
    progress(f"[extract] {res.n_mismatches} raw mismatches found")
    progress(f"[extract] {res.n_errors} sequencing errors -> {out_dir/'errors.csv'}")
    progress(f"[extract] {res.n_variants} known variants   -> {out_dir/'variants.csv'}")
    calibration = Calibration(args.technology, res.calib_total_hist, res.calib_error_hist)
    calibration.write_csv(out_dir / "calibration.csv")
    distribution = QualityDistribution.from_histogram(args.technology, res.error_hist)
    distribution.write_histogram_csv(out_dir / "error_qual_histogram.csv")
    plot_error_quality_histogram(
        {args.technology: distribution}, out_dir / "error_qual_histogram.png"
    )
    write_analytics(res.analytics, calibration, out_dir,
                    include_context=args.reference is not None)
    summary_block(summarize_calibration({args.technology: calibration}))


def _qual_histogram_from_csv(path: str | Path) -> Counter:
    hist: Counter = Counter()
    with open(path, newline="") as fh:
        reader = csv.reader(fh)
        header = next(reader)
        col = header.index("base_qual")
        for row in reader:
            hist[int(row[col])] += 1
    return hist


def cmd_compare(args: argparse.Namespace) -> None:
    paths = [args.errors_a, args.errors_b]
    if args.threads > 1:
        with mp.get_context().Pool(2) as pool:   # the two files are independent
            hist_a, hist_b = pool.map(_qual_histogram_from_csv, paths)
    else:
        hist_a, hist_b = (_qual_histogram_from_csv(p) for p in paths)

    dists = {
        args.label_a: QualityDistribution.from_histogram(args.label_a, hist_a),
        args.label_b: QualityDistribution.from_histogram(args.label_b, hist_b),
    }
    summary = summarize_comparison(dists)
    summary_block(summary)
    if args.out:
        Path(args.out).write_text(summary + "\n")
        distributions = {}
        for tech, dist in dists.items():
            dist.write_histogram_csv(Path(args.out).with_name(f"{tech}_qual_histogram.csv"))
            plot_error_quality_histogram(
                {tech: dist}, Path(args.out).with_name(f"{tech}_error_qual_histogram.png")
            )
            distributions[tech] = dist
        plot_error_quality_histogram(
            distributions, Path(args.out).with_name("comparison_error_qual_histogram.png")
        )


def cmd_bqsr(args: argparse.Namespace) -> None:
    required = ("bam_before", "bam_after", "technology", "out")
    if any(getattr(args, name) is None for name in required):
        raise SystemExit(
            "bqsr requires --bam-before, --bam-after, --technology and --out; "
            "use `bqsr compare` for per-sample comparison"
        )
    variant_positions = (
        load_variant_positions(args.vcf, threads=args.threads) if args.vcf else set()
    )
    if args.vcf:
        validate_vcf_bam_contigs(args.vcf, args.bam_before)
        validate_vcf_bam_contigs(args.vcf, args.bam_after)
    else:
        warning("no variant source was provided; natural genetic variation "
                "cannot be excluded from mismatches")
    sites = variant_sites(variant_positions)

    before_all = list(
        iter_mismatches_parallel(args.bam_before, args.technology, args.reference,
                                 min_mapq=args.min_mapq, min_base_qual=0,
                                 threads=args.threads,
                                 confident_intervals=(load_bed_intervals(args.confident_bed)
                                                      if args.confident_bed else None))
    )
    after_all = list(
        iter_mismatches_parallel(args.bam_after, args.technology, args.reference,
                                 min_mapq=args.min_mapq, min_base_qual=0,
                                 threads=args.threads,
                                 confident_intervals=(load_bed_intervals(args.confident_bed)
                                                      if args.confident_bed else None))
    )

    if variant_positions:
        before_errors, _ = classify_mismatches(before_all, variant_positions, sites)
        after_errors, _ = classify_mismatches(after_all, variant_positions, sites)
    else:
        before_errors, after_errors = before_all, after_all

    deltas = compare_bqsr(before_errors, after_errors)
    dropped = dropped_after_bqsr(before_errors, after_errors)

    progress(f"[bqsr] {len(deltas)} error positions present before AND after BQSR")
    progress(f"[bqsr] {len(dropped)} error positions present before but not after BQSR")
    if deltas:
        mean_delta = sum(d.delta for d in deltas) / len(deltas)
        progress(f"[bqsr] mean quality delta (after - before): {mean_delta:+.3f}")

    write_bqsr_deltas_csv(deltas, args.out)
    progress(f"[bqsr] wrote {args.out}")


def cmd_bqsr_compare(args: argparse.Namespace) -> None:
    variant_positions = load_variant_positions(args.vcf) if args.vcf else set()
    sites = variant_sites(variant_positions) if variant_positions else {}
    if args.vcf:
        validate_vcf_bam_contigs(args.vcf, args.bam_before)
        validate_vcf_bam_contigs(args.vcf, args.bam_after)
    else:
        warning("no variant source was provided; natural genetic variation "
                "cannot be excluded from calibration")
    confident_intervals = load_bed_intervals(args.confident_bed) if args.confident_bed else None
    before = summarize_bam_by_sample(
        args.bam_before, args.reference, min_mapq=args.min_mapq,
        variant_sites=sites, threads=args.threads,
        confident_intervals=confident_intervals,
    )
    after = summarize_bam_by_sample(
        args.bam_after, args.reference, min_mapq=args.min_mapq,
        variant_sites=sites, threads=args.threads,
        confident_intervals=confident_intervals,
    )
    report = compare_bqsr_samples(before, after)
    reference_csv, reference_png = write_bqsr_comparison_json(report, args.out)

    for sample in report["samples"]:
        if sample["status"] in ("missing_before", "missing_after", "count_mismatch"):
            warning(f"[bqsr compare] {sample['sample']}: {sample['status']}")
    progress(f"[bqsr compare] wrote {args.out}")
    progress(f"[bqsr compare] wrote {reference_csv}")
    if reference_png:
        progress(f"[bqsr compare] wrote {reference_png}")


def _add_quiet(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--quiet", action="store_true",
                        help="suppress progress messages; warnings and summaries remain")


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="seqerr", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="command", required=True)

    pm = sub.add_parser("map", help="Map paired FASTA/FASTQ reads to a reference -> sorted+indexed BAM")
    pm.add_argument("--reads1", required=True, help="R1 FASTA or FASTQ (.gz OK)")
    pm.add_argument("--reads2", required=True, help="R2 FASTA or FASTQ (.gz OK)")
    pm.add_argument("--reference", required=True, help="reference FASTA")
    pm.add_argument("--out", required=True, help="output BAM path (index written alongside)")
    pm.add_argument("--technology", required=True, help='e.g. "illumina" or "bgi", stored as read-group')
    pm.add_argument("--platform", default="ILLUMINA", help="SAM/BAM PL tag (default: ILLUMINA)")
    pm.add_argument("--preset", default="sr", help="mapping preset: sr (short reads, default), map-ont, map-pb, map-hifi, intractg")
    pm.add_argument("--threads", type=int, default=4, help="bwa mem threads")
    pm.add_argument("--sort-threads", type=int, default=None,
                    help="additional samtools sort/index threads included in --threads budget (default: up to 8)")
    _add_quiet(pm)
    pm.set_defaults(func=cmd_map)

    pe = sub.add_parser("extract", help="Extract mismatches from a BAM, split errors vs variants")
    pe.add_argument("--bam", required=True)
    pe.add_argument("--technology", required=True, help='e.g. "illumina" or "bgi"')
    pe.add_argument("--reference", required=True,
                    help="reference FASTA for error context and extraction analytics")
    pe.add_argument("--vcf", help="VCF/BCF of called variants at these samples")
    pe.add_argument("--confident-bed", help="optional BED of positions eligible for analysis")
    pe.add_argument("--out-dir", required=True)
    pe.add_argument("--min-mapq", type=int, default=1)
    pe.add_argument("--min-base-qual", type=int, default=0)
    pe.add_argument("--threads", type=int, default=4, help="processes scanning the BAM in parallel")
    pe.add_argument("--window-mb", type=int, default=5, help="genomic window size in Mb (default: 5)")
    _add_quiet(pe)
    pe.set_defaults(func=cmd_extract)

    pc = sub.add_parser("compare", help="Compare error quality distributions of two technologies")
    pc.add_argument("--errors-a", required=True, help="errors.csv from `extract` for technology A")
    pc.add_argument("--errors-b", required=True, help="errors.csv from `extract` for technology B")
    pc.add_argument("--label-a", default="A")
    pc.add_argument("--label-b", default="B")
    pc.add_argument("--out", help="write summary text + per-tech histogram CSVs")
    pc.add_argument("--threads", type=int, default=2, help="the two CSVs are read in parallel when > 1")
    _add_quiet(pc)
    pc.set_defaults(func=cmd_compare)

    pb = sub.add_parser("bqsr", help="Compare base qualities before vs after BQSR")
    pb.add_argument("--bam-before")
    pb.add_argument("--bam-after")
    pb.add_argument("--technology")
    pb.add_argument("--reference", help="reference FASTA, needed only if BAMs lack MD tags")
    pb.add_argument("--vcf", help="VCF/BCF of called variants, to exclude real variants")
    pb.add_argument("--confident-bed", help="optional BED of positions eligible for analysis")
    pb.add_argument("--min-mapq", type=int, default=1)
    pb.add_argument("--out")
    pb.add_argument("--threads", type=int, default=4, help="processes scanning each BAM in parallel")
    _add_quiet(pb)
    pb.set_defaults(func=cmd_bqsr)

    pb_sub = pb.add_subparsers(dest="bqsr_command")
    pbc = pb_sub.add_parser("compare", help="Compare BQSR results separately for each BAM sample")
    pbc.add_argument("--bam-before", required=True)
    pbc.add_argument("--bam-after", required=True)
    pbc.add_argument("--reference", help="reference FASTA for empirical calibration")
    pbc.add_argument("--vcf", help="VCF/BCF of known variants to exclude from calibration")
    pbc.add_argument("--confident-bed", help="optional BED of positions eligible for analysis")
    pbc.add_argument("--min-mapq", type=int, default=1)
    pbc.add_argument("--out", required=True, help="JSON output path")
    pbc.add_argument("--threads", type=int, default=4)
    _add_quiet(pbc)
    pbc.set_defaults(func=cmd_bqsr_compare)

    add_igv_review_parser(sub)

    return p


def main(argv: list[str] | None = None) -> None:
    parser = build_parser()
    args = parser.parse_args(argv)
    configure_logging(getattr(args, "quiet", False))
    started = time.monotonic()
    settings = {key: value for key, value in vars(args).items() if key != "func"}
    progress(f"[cli] command={args.command} settings={settings}")
    try:
        args.func(args)
    except BaseException as exc:
        error(f"uncaught {type(exc).__name__}: {exc}; exit_status=1 "
              f"duration={time.monotonic() - started:.2f}s")
        traceback.print_exc(file=sys.stdout)
        raise SystemExit(1) from exc
    progress(f"[cli] exit_status=0 duration={time.monotonic() - started:.2f}s")


if __name__ == "__main__":
    main()

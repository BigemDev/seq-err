"""Sample substitution calls and collect evidence plus optional IGV snapshots."""
from __future__ import annotations

import argparse
import csv
import os
import random
import re
import shutil
import subprocess
from collections import Counter
from pathlib import Path

import pysam
from .logging_utils import progress, run_external


REVIEW_FIELDS = [
    "technology", "site", "read_name", "ref_base", "read_base", "declared_q",
    "mapq", "depth", "alt_count", "alt_fraction", "nearby_indel",
    "snapshot_file", "auto_flag", "verdict",
]


def _read_errors(path: str | Path, label: str) -> list[dict[str, str]]:
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh))
    if not rows:
        return []
    required = {"technology", "chrom", "ref_pos", "read_name", "ref_base",
                "read_base", "base_qual", "mapping_qual", "is_read1"}
    missing = required.difference(rows[0])
    if missing:
        raise ValueError(f"{path} is missing required errors.csv columns: {sorted(missing)}")
    wrong_label = [row["technology"] for row in rows if row["technology"] != label]
    if wrong_label:
        raise ValueError(f"errors.csv technology must match --sample label {label!r}")
    return rows


def _parse_q_bins(values: list[str] | None) -> list[tuple[int, int]]:
    bins = []
    for value in values or []:
        match = re.fullmatch(r"(\d+)-(\d+)", value)
        if not match:
            raise ValueError(f"invalid --q-bin {value!r}; use LOW-HIGH")
        low, high = map(int, match.groups())
        if low > high:
            raise ValueError(f"invalid --q-bin {value!r}; LOW must not exceed HIGH")
        bins.append((low, high))
    bins.sort()
    for previous, current in zip(bins, bins[1:]):
        if current[0] <= previous[1]:
            raise ValueError("--q-bin ranges must not overlap")
    return bins


def _sample_errors(rows: list[dict[str, str]], n: int, seed: int,
                   q_bins: list[tuple[int, int]], take_all: bool) -> list[dict[str, str]]:
    order_key = lambda row: (row["chrom"], int(row["ref_pos"]), row["read_name"],
                             row["is_read1"], int(row["base_qual"]))
    rows = sorted(rows, key=order_key)
    rng = random.Random(seed)
    if take_all:
        return rows
    if not q_bins:
        return sorted(rng.sample(rows, min(n, len(rows))), key=order_key)
    selected = []
    for low, high in q_bins:
        candidates = [row for row in rows if low <= int(row["base_qual"]) <= high]
        selected.extend(rng.sample(candidates, min(n, len(candidates))))
    return sorted(selected, key=order_key)


def _find_read(bam: pysam.AlignmentFile, row: dict[str, str]):
    pos0 = int(row["ref_pos"]) - 1
    is_read1 = row["is_read1"].lower() in ("true", "1")
    for read in bam.fetch(row["chrom"], pos0, pos0 + 1):
        if (read.query_name != row["read_name"] or read.is_read1 != is_read1 or
                read.is_unmapped or read.is_secondary or read.is_supplementary or
                read.is_duplicate):
            continue
        for query_pos, reference_pos in read.get_aligned_pairs(matches_only=True):
            if (reference_pos == pos0 and
                    read.query_sequence[query_pos].upper() == row["read_base"].upper()):
                return read
    raise ValueError(
        f"could not locate read {row['read_name']!r} at "
        f"{row['chrom']}:{row['ref_pos']} in BAM"
    )


def _site_evidence(bam: pysam.AlignmentFile, row: dict[str, str]) -> tuple[int, int, float, bool]:
    pos0 = int(row["ref_pos"]) - 1
    counts: Counter[str] = Counter()
    depth = 0
    nearby_indel = False
    left, right = max(0, pos0 - 10), pos0 + 11
    for column in bam.pileup(
        row["chrom"], left, right, truncate=True, stepper="nofilter",
        min_base_quality=0, min_mapping_quality=0, max_depth=2_147_483_647,
    ):
        for pileup_read in column.pileups:
            if abs(column.reference_pos - pos0) <= 10 and pileup_read.indel:
                nearby_indel = True
            if column.reference_pos != pos0 or pileup_read.is_del or pileup_read.is_refskip:
                continue
            qpos = pileup_read.query_position
            if qpos is None:
                continue
            base = pileup_read.alignment.query_sequence[qpos].upper()
            if base in "ACGT":
                depth += 1
                counts[base] += 1
    alt_count = counts[row["read_base"].upper()]
    fraction = alt_count / depth if depth else 0.0
    return depth, alt_count, fraction, nearby_indel


def _safe_name(value: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", value)


def _write_review_bam(source_bam: str | Path, reads, output: Path) -> None:
    with pysam.AlignmentFile(str(source_bam), "rb") as src:
        header = src.header
        with pysam.AlignmentFile(str(output), "wb", header=header) as dst:
            for read in sorted(reads, key=lambda r: (r.reference_id, r.reference_start,
                                                     r.query_name)):
                dst.write(read)
    pysam.index(str(output))


def _run_igv(reference: Path, bam_path: Path, selected: list[dict[str, str]],
              reads, out_dir: Path, label: str, output_paths: list[Path]) -> None:
    igv_home = Path(os.environ.get("SEQERR_IGV_HOME", "/opt/igv/current"))
    igv = igv_home / "igv.sh"
    xvfb = shutil.which("xvfb-run")
    if not igv.is_file() or not xvfb:
        raise RuntimeError("IGV screenshots require the Docker IGV install and xvfb-run")
    snapshot_dir = out_dir / "snapshots" / _safe_name(label)
    snapshot_dir.mkdir(parents=True, exist_ok=True)
    batch_dir = out_dir / ".igv_review"
    batch_dir.mkdir(parents=True, exist_ok=True)
    review_bam = batch_dir / f"{_safe_name(label)}_sampled_reads.bam"
    _write_review_bam(bam_path, reads, review_bam)
    preferences = batch_dir / "review.preferences"
    preferences.write_text(
        "SAM.DOWNSAMPLE_READS=false\n"
        "SAM.MAX_VISIBLE_RANGE=1000000\n"
        "SAM.MAX_LEVELS=1000000\n"
    )
    batch_file = batch_dir / f"{_safe_name(label)}.batch"
    lines = [
        "new",
        f"genome {reference.resolve()}",
        f"snapshotDirectory {snapshot_dir.resolve()}",
        "maxPanelHeight 1000000",
        "setSleepInterval 500",
        f"load {review_bam.resolve()}",
        f"load {bam_path.resolve()}",
    ]
    lines.append("scrollToTop")
    for row, snapshot_path in zip(selected, output_paths):
        pos = int(row["ref_pos"])
        start, end = max(1, pos - 40), pos + 40
        locus = f"{row['chrom']}:{start}-{end}"
        lines.extend([f"goto {locus}", f"sort base {row['chrom']}:{pos}",
                      f"snapshot {snapshot_path.name}"])
    lines.append("exit")
    batch_file.write_text("\n".join(lines) + "\n")
    run_external(
        [xvfb, "-a", str(igv), "--preferences", str(preferences), "--batch", str(batch_file)],
        prefix=f"IGV:{label}",
    )
    missing = [str(path) for path in output_paths if not path.is_file() or path.stat().st_size == 0]
    if missing:
        raise RuntimeError(f"IGV did not write non-empty snapshots: {missing}")


def run_igv_review(
    samples: list[tuple[str, str, str]], reference: str | Path, out_dir: str | Path,
    n: int = 50, seed: int = 1, q_bins: list[str] | None = None,
    no_screenshots: bool = False, take_all: bool = False,
    flag_min_depth: int = 10, flag_max_alt_fraction: float = 0.1,
) -> Path:
    if n < 1:
        raise ValueError("--n must be >= 1")
    if flag_min_depth < 1:
        raise ValueError("--flag-min-depth must be >= 1")
    if not 0 <= flag_max_alt_fraction <= 1:
        raise ValueError("--flag-max-alt-fraction must be between 0 and 1")
    bins = _parse_q_bins(q_bins)
    if take_all and bins:
        raise ValueError("--all cannot be combined with --q-bin")
    reference, out_dir = Path(reference).resolve(), Path(out_dir)
    if not reference.is_file():
        raise FileNotFoundError(f"reference does not exist: {reference}")
    if not Path(f"{reference}.fai").is_file():
        raise FileNotFoundError(f"indexed reference is required: {reference}.fai")
    out_dir.mkdir(parents=True, exist_ok=True)
    review_rows = []

    for sample_index, (label, bam_path, errors_path) in enumerate(samples):
        bam_path = Path(bam_path).resolve()
        rows = _read_errors(errors_path, label)
        selected = _sample_errors(rows, n, seed + sample_index, bins, take_all)
        reads = []
        with pysam.AlignmentFile(str(bam_path), "rb") as bam:
            if not bam.has_index():
                raise ValueError(f"indexed BAM required for IGV review: {bam_path}")
            for row in selected:
                read = _find_read(bam, row)
                reads.append(read)
                depth, alt_count, fraction, nearby_indel = _site_evidence(bam, row)
                auto_flag = (
                    depth >= flag_min_depth and
                    fraction <= flag_max_alt_fraction
                )
                pos = int(row["ref_pos"])
                snapshot_name = (
                    f"{_safe_name(label)}_{_safe_name(row['chrom'])}_{pos}_"
                    f"{_safe_name(row['read_name'])}_{row['is_read1']}.png"
                ) if not no_screenshots else ""
                review_rows.append({
                    "technology": label,
                    "site": f"{row['chrom']}:{pos}",
                    "read_name": row["read_name"],
                    "ref_base": row["ref_base"],
                    "read_base": row["read_base"],
                    "declared_q": row["base_qual"],
                    "mapq": row["mapping_qual"],
                    "depth": depth,
                    "alt_count": alt_count,
                    "alt_fraction": f"{fraction:.6f}",
                    "nearby_indel": "yes" if nearby_indel else "no",
                    "snapshot_file": (f"snapshots/{_safe_name(label)}/{snapshot_name}"
                                      if snapshot_name else ""),
                    "auto_flag": "low_alt_support" if auto_flag else "",
                    "verdict": "",
                })
        progress(f"[igv-review] {label}: selected {len(selected)} of {len(rows)} errors")
        if not no_screenshots and selected:
            paths = [out_dir / row["snapshot_file"] for row in review_rows[-len(selected):]]
            _run_igv(reference, bam_path, selected, reads, out_dir, label, paths)

    output = out_dir / "review.tsv"
    with open(output, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=REVIEW_FIELDS, delimiter="\t")
        writer.writeheader()
        writer.writerows(review_rows)
    progress(f"[igv-review] wrote {len(review_rows)} evidence rows -> {output}")
    return output


def add_parser(subparsers) -> None:
    parser = subparsers.add_parser(
        "igv-review", help="sample errors and collect evidence with optional IGV PNGs"
    )
    parser.add_argument("--sample", nargs=3, action="append", required=True,
                        metavar=("LABEL", "BAM", "ERRORS_CSV"),
                        help="technology label, indexed BAM, and its errors.csv; repeat per technology")
    parser.add_argument("--reference", required=True)
    parser.add_argument("--out-dir", required=True)
    parser.add_argument("--n", type=int, default=50, help="errors per technology or Q bin")
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--q-bin", action="append", metavar="LOW-HIGH",
                        help="optional inclusive declared-Q bin; repeat for stratified sampling")
    parser.add_argument("--all", action="store_true", help="write evidence for every error")
    parser.add_argument("--no-screenshots", action="store_true",
                        help="write evidence TSV without starting IGV")
    parser.add_argument("--flag-min-depth", type=int, default=10,
                        help="minimum ACGT depth for low-support flag (default: 10)")
    parser.add_argument("--flag-max-alt-fraction", type=float, default=0.1,
                        help="flag if alternate fraction is at most this (default: 0.1)")
    parser.add_argument("--quiet", action="store_true",
                        help="suppress progress messages; warnings and errors remain")
    parser.set_defaults(func=lambda args: run_igv_review(
        args.sample, args.reference, args.out_dir, n=args.n, seed=args.seed,
        q_bins=args.q_bin, no_screenshots=args.no_screenshots,
        take_all=args.all, flag_min_depth=args.flag_min_depth,
        flag_max_alt_fraction=args.flag_max_alt_fraction,
    ))

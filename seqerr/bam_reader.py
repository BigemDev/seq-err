"""
bam_reader.py

Reads a BAM file and extracts per-base mismatches (position, bases, quality) 
between aligned reads and the reference.

"""
from __future__ import annotations

import csv
import multiprocessing as mp
import shutil
from bisect import bisect_left
from collections import Counter
from dataclasses import dataclass, asdict
from pathlib import Path
from typing import Iterator, Optional

import pysam
import numpy as np

from .analytics import MAX_CYCLE, merge_analytics, new_analytics
from .logging_utils import progress


def load_bed_intervals(path: str | Path) -> dict[str, list[tuple[int, int]]]:
    """Load and merge zero-based, half-open BED intervals."""
    intervals: dict[str, list[tuple[int, int]]] = {}
    with open(path) as bed:
        for line_number, line in enumerate(bed, start=1):
            line = line.strip()
            if not line or line.startswith(("#", "track ", "browser ")):
                continue
            fields = line.split("\t")
            if len(fields) < 3:
                raise ValueError(f"Invalid BED line {line_number}: expected 3 columns")
            try:
                start, end = int(fields[1]), int(fields[2])
            except ValueError as exc:
                raise ValueError(f"Invalid BED coordinates on line {line_number}") from exc
            if start < 0 or end <= start:
                raise ValueError(f"Invalid BED interval on line {line_number}")
            intervals.setdefault(fields[0], []).append((start, end))

    merged: dict[str, list[tuple[int, int]]] = {}
    for chrom, spans in intervals.items():
        spans.sort()
        combined: list[list[int]] = []
        for start, end in spans:
            if combined and start <= combined[-1][1]:
                combined[-1][1] = max(combined[-1][1], end)
            else:
                combined.append([start, end])
        merged[chrom] = [(start, end) for start, end in combined]
    return merged


def _in_intervals(intervals: dict[str, list[tuple[int, int]]] | None,
                  chrom: str, pos0: int) -> bool:
    if intervals is None:
        return True
    spans = intervals.get(chrom, [])
    starts = [span[0] for span in spans]
    index = bisect_left(starts, pos0 + 1) - 1
    return index >= 0 and pos0 < spans[index][1]


@dataclass
class Mismatch:
    read_name: str
    technology: str          # free-form label, e.g. "illumina" / "bgi"
    chrom: str
    ref_pos: int              # 1-based reference position
    ref_base: str
    read_base: str
    base_qual: int            # Phred base quality at this position
    mapping_qual: int         # read.mapping_quality
    cigar: str                 # full CIGAR string of the read
    is_read1: bool
    is_reverse: bool

    def as_row(self) -> dict:
        return asdict(self)


CSV_FIELDS = list(Mismatch.__dataclass_fields__.keys())


def _min_mapq_ok(read: pysam.AlignedSegment, min_mapq: int) -> bool:
    return (
        not read.is_unmapped
        and not read.is_secondary
        and not read.is_supplementary
        and not read.is_duplicate
        and read.mapping_quality >= min_mapq
    )


_CIGAR_ALIGNED = (0, 7, 8)   # M, =, X : query and reference both advance
_CIGAR_QUERY_ONLY = (1, 4)    # I, S
_CIGAR_REF_ONLY = (2, 3)      # D, N


def _read_mismatches(
    read: pysam.AlignedSegment,
    ref_seq: Optional[str],
    ref_offset: int,
    technology: str,
    min_base_qual: int,
    calib_total_hist: Optional[Counter] = None,
    calib_error_hist: Optional[Counter] = None,
    variant_sites: Optional[dict[str, list[int]]] = None,
    confident_intervals: Optional[dict[str, list[tuple[int, int]]]] = None,
    analytics: Optional[dict[str, np.ndarray]] = None,
) -> Iterator[Mismatch]:
    seq = read.query_sequence
    quals = read.query_qualities
    chrom = read.reference_name

    ref_seq_is_md = ref_seq is None
    if ref_seq_is_md:
        ref_seq = read.get_reference_sequence().upper()

    variant_positions = np.asarray((variant_sites or {}).get(chrom, []), dtype=np.int64)
    base_code = np.full(256, 255, dtype=np.uint8)
    for index, base in enumerate(b"ACGT"):
        base_code[base] = index
    base_code[np.frombuffer(b"acgt", dtype=np.uint8)] = np.arange(4, dtype=np.uint8)
    interval_spans = (confident_intervals or {}).get(chrom, [])
    interval_starts = np.asarray([span[0] for span in interval_spans], dtype=np.int64)
    interval_ends = np.asarray([span[1] for span in interval_spans], dtype=np.int64)
    cigar = read.cigartuples or []
    hard_left = cigar[0][1] if cigar and cigar[0][0] == 5 else 0
    hard_right = cigar[-1][1] if cigar and cigar[-1][0] == 5 else 0
    query_length = read.query_length or len(seq)
    read_index = 1 if read.is_read2 else 0
    qpos = 0
    rpos = read.reference_start
    md_pos = 0
    useq = seq.upper()
    for op, length in read.cigartuples or ():
        if op in _CIGAR_ALIGNED:
            ref_start = md_pos if ref_seq_is_md else rpos - ref_offset
            rslice = ref_seq[ref_start:ref_start + length].upper()
            read_slice = useq[qpos:qpos + length]
            ref_array = np.frombuffer(rslice.encode("ascii"), dtype=np.uint8)
            read_array = np.frombuffer(read_slice.encode("ascii"), dtype=np.uint8)
            quality_array = np.asarray(quals[qpos:qpos + length], dtype=np.uint8)
            positions = np.arange(rpos, rpos + length, dtype=np.int64)
            ref_codes, read_codes = base_code[ref_array], base_code[read_array]
            valid_bases = ((ref_codes < 4) & (read_codes < 4) &
                           (quality_array >= min_base_qual))
            at_site = np.zeros(length, dtype=bool)

            if variant_positions.size:
                site_indices = np.searchsorted(variant_positions, positions + 1)
                has_candidate = site_indices < variant_positions.size
                at_site[has_candidate] = (
                    variant_positions[site_indices[has_candidate]] ==
                    positions[has_candidate] + 1
                )
            if confident_intervals is not None:
                interval_indices = np.searchsorted(interval_starts, positions, side="right") - 1
                in_bed = interval_indices >= 0
                in_bed[in_bed] &= positions[in_bed] < interval_ends[interval_indices[in_bed]]
                valid_bases &= in_bed

            eligible = valid_bases & ~at_site
            errors = eligible & (ref_codes != read_codes)
            mismatch_rows = valid_bases & (ref_codes != read_codes)
            if calib_total_hist is not None and np.any(eligible):
                values, counts = np.unique(quality_array[eligible], return_counts=True)
                calib_total_hist.update(dict(zip(map(int, values), map(int, counts))))
            if calib_error_hist is not None and np.any(errors):
                values, counts = np.unique(quality_array[errors], return_counts=True)
                calib_error_hist.update(dict(zip(map(int, values), map(int, counts))))

            if analytics is not None and np.any(eligible):
                query_positions = np.arange(qpos, qpos + length, dtype=np.int64)
                if read.is_reverse:
                    cycles = hard_right + query_length - query_positions
                    oriented_ref = 3 - ref_codes
                    oriented_read = 3 - read_codes
                else:
                    cycles = hard_left + query_positions + 1
                    oriented_ref, oriented_read = ref_codes, read_codes
                cycle_ok = eligible & (cycles > 0) & (cycles < MAX_CYCLE)
                cycle_values = cycles[cycle_ok]
                analytics["cycle_bases"][read_index] += np.bincount(
                    cycle_values, minlength=MAX_CYCLE
                )[:MAX_CYCLE]
                analytics["cycle_errors"][read_index] += np.bincount(
                    cycles[errors & cycle_ok], minlength=MAX_CYCLE
                )[:MAX_CYCLE]
                analytics["cycle_quality"][read_index] += np.bincount(
                    cycle_values, weights=quality_array[cycle_ok],
                    minlength=MAX_CYCLE,
                )[:MAX_CYCLE].astype(np.int64)
                analytics["reference_bases"] += np.bincount(
                    oriented_ref[eligible], minlength=4
                )[:4]
                substitution_ids = oriented_ref[errors] * 4 + oriented_read[errors]
                analytics["substitution_errors"] += np.bincount(
                    substitution_ids, minlength=16
                )[:16]

                if not ref_seq_is_md:
                    ref_context = np.frombuffer(ref_seq.encode("ascii"), dtype=np.uint8)
                    local_positions = positions - ref_offset
                    if read.is_reverse:
                        left, right = local_positions + 2, local_positions + 1
                        context_order = (right < len(ref_context)) & (left < len(ref_context))
                    else:
                        left, right = local_positions - 2, local_positions - 1
                        context_order = (left >= 0) & (right >= 0)
                    context_ok = eligible & context_order
                    if np.any(context_ok):
                        preceding_first = np.zeros(length, dtype=np.uint8)
                        preceding_second = np.zeros(length, dtype=np.uint8)
                        if read.is_reverse:
                            preceding_first[context_ok] = 3 - base_code[ref_context[left[context_ok]]]
                            preceding_second[context_ok] = 3 - base_code[ref_context[right[context_ok]]]
                        else:
                            preceding_first[context_ok] = base_code[ref_context[left[context_ok]]]
                            preceding_second[context_ok] = base_code[ref_context[right[context_ok]]]
                        context_ok &= (preceding_first < 4) & (preceding_second < 4)
                        context_ids = preceding_first * 4 + preceding_second
                        analytics["context_bases"] += np.bincount(
                            context_ids[context_ok], minlength=16
                        )[:16]
                        analytics["context_errors"] += np.bincount(
                            context_ids[errors & context_ok], minlength=16
                        )[:16]

            for i in np.flatnonzero(mismatch_rows):
                yield Mismatch(
                    read_name=read.query_name, technology=technology, chrom=chrom,
                    ref_pos=int(positions[i]) + 1,
                    ref_base=chr(int(ref_array[i])), read_base=chr(int(read_array[i])),
                    base_qual=int(quality_array[i]), mapping_qual=read.mapping_quality,
                    cigar=read.cigarstring or "", is_read1=read.is_read1,
                    is_reverse=read.is_reverse,
                )
            qpos += length
            rpos += length
            if ref_seq_is_md:
                md_pos += length
        elif op in _CIGAR_QUERY_ONLY:
            qpos += length
        elif op in _CIGAR_REF_ONLY:
            rpos += length
            if ref_seq_is_md and op == 2:  # MD includes deletions but not reference skips.
                md_pos += length


def _is_variant_site(positions: list[int], pos: int) -> bool:
    i = bisect_left(positions, pos)
    return i < len(positions) and positions[i] == pos


def _scan_region(
    bam: pysam.AlignmentFile,
    fasta: Optional[pysam.FastaFile],
    technology: str,
    chrom: Optional[str],
    start: Optional[int],
    end: Optional[int],
    min_mapq: int,
    min_base_qual: int,
    own_reads_only: bool,
    calib_total_hist: Optional[Counter] = None,
    calib_error_hist: Optional[Counter] = None,
    variant_sites: Optional[dict[str, list[int]]] = None,
    confident_intervals: Optional[dict[str, list[tuple[int, int]]]] = None,
    analytics: Optional[dict[str, np.ndarray]] = None,
) -> Iterator[Mismatch]:
    reads = bam.fetch(chrom, start, end) if chrom is not None else bam.fetch()
    for read in reads:
        if own_reads_only and not (start <= read.reference_start < end):
            continue
        if not _min_mapq_ok(read, min_mapq):
            continue
        if read.query_sequence is None or read.query_qualities is None:
            continue
        ref_seq = None
        if fasta is not None:
            fetch_start = max(0, read.reference_start - 2)
            fetch_end = min(fasta.get_reference_length(read.reference_name),
                            read.reference_end + 2)
            ref_seq = fasta.fetch(read.reference_name, fetch_start, fetch_end)
        else:
            fetch_start = read.reference_start
        yield from _read_mismatches(read, ref_seq, fetch_start,
                                    technology, min_base_qual,
                                    calib_total_hist, calib_error_hist, variant_sites,
                                    confident_intervals, analytics)


def iter_mismatches(
    bam_path: str | Path,
    technology: str,
    reference_fasta: Optional[str | Path] = None,
    regions: Optional[list[tuple[str, int, int]]] = None,
    min_mapq: int = 1,
    min_base_qual: int = 0,
    confident_intervals: Optional[dict[str, list[tuple[int, int]]]] = None,
) -> Iterator[Mismatch]:
    fasta = pysam.FastaFile(str(reference_fasta)) if reference_fasta else None
    try:
        with pysam.AlignmentFile(str(bam_path), "rb") as bam:
            if regions:
                for c, s, e in regions:
                    yield from _scan_region(bam, fasta, technology, c, s, e,
                                            min_mapq, min_base_qual, False,
                                            confident_intervals=confident_intervals)
            else:
                yield from _scan_region(bam, fasta, technology, None, None, None,
                                        min_mapq, min_base_qual, False,
                                        confident_intervals=confident_intervals)
    finally:
        if fasta is not None:
            fasta.close()


def _row(m: Mismatch) -> list:
    return [m.read_name, m.technology, m.chrom, m.ref_pos, m.ref_base, m.read_base,
            m.base_qual, m.mapping_qual, m.cigar, m.is_read1, m.is_reverse]


@dataclass
class ExtractionResult:
    n_mismatches: int
    n_errors: int
    n_variants: int
    error_hist: Counter        # base_qual -> count, errors only
    errors_csv: Path
    variants_csv: Path
    calib_total_hist: Counter
    calib_error_hist: Counter
    analytics: dict[str, np.ndarray]


_W: dict = {}


def _init_worker(cfg: dict) -> None:
    _W.clear()
    _W.update(cfg)


def _worker_handles():
    if "bam" not in _W:
        _W["bam"] = pysam.AlignmentFile(str(_W["bam_path"]), "rb")
        ref = _W["reference"]
        _W["fasta"] = pysam.FastaFile(str(ref)) if ref else None
    return _W["bam"], _W["fasta"]


def _process_window(task: tuple) -> tuple:
    idx, chrom, start, end = task
    bam, fasta = _worker_handles()
    tmp = Path(_W["tmp_dir"])
    err_path = tmp / f"errors_{idx:06d}.part"
    var_path = tmp / f"variants_{idx:06d}.part"
    hist: Counter = Counter()
    calib_total_hist: Counter = Counter()
    calib_error_hist: Counter = Counter()
    analytics = new_analytics()
    n_all = n_err = n_var = 0
    with open(err_path, "w", newline="") as fe, open(var_path, "w", newline="") as fv:
        we, wv = csv.writer(fe), csv.writer(fv)
        for m in _scan_region(bam, fasta, _W["technology"], chrom, start, end,
                              _W["min_mapq"], _W["min_base_qual"], True,
                              calib_total_hist, calib_error_hist,
                              _W["variant_sites"], _W["confident_intervals"],
                              analytics):
            n_all += 1
            if _is_variant_site(_W["variant_sites"].get(m.chrom, []), m.ref_pos):
                wv.writerow(_row(m))
                n_var += 1
            else:
                we.writerow(_row(m))
                hist[m.base_qual] += 1
                n_err += 1
    return (idx, n_all, n_err, n_var, hist, str(err_path), str(var_path),
            calib_total_hist, calib_error_hist, analytics)


def plan_windows(bam_path: str | Path, window_size: int) -> list[tuple[int, str, int, int]]:
    if window_size < 1:
        raise ValueError("window_size must be >= 1")
    windows = []
    with pysam.AlignmentFile(str(bam_path), "rb") as bam:
        mapped = {s.contig: s.mapped for s in bam.get_index_statistics()}
        for name, length in zip(bam.references, bam.lengths):
            if not mapped.get(name):
                continue
            for start in range(0, length, window_size):
                windows.append((len(windows), name, start, min(start + window_size, length)))
    return windows


def extract_errors_parallel(
    bam_path: str | Path,
    technology: str,
    errors_csv: str | Path,
    variants_csv: str | Path,
    reference_fasta: Optional[str | Path] = None,
    variant_positions: Optional[set] = None,
    min_mapq: int = 1,
    min_base_qual: int = 0,
    threads: int = 1,
    window_size: int = 5_000_000,
    variant_sites: Optional[dict[str, list[int]]] = None,
    confident_intervals: Optional[dict[str, list[tuple[int, int]]]] = None,
) -> ExtractionResult:
    errors_csv, variants_csv = Path(errors_csv), Path(variants_csv)
    errors_csv.parent.mkdir(parents=True, exist_ok=True)
    tmp_dir = errors_csv.parent / f".{errors_csv.stem}_parts"
    shutil.rmtree(tmp_dir, ignore_errors=True)
    tmp_dir.mkdir(parents=True)

    windows = plan_windows(bam_path, window_size)
    if variant_sites is None:
        by_chrom: dict[str, set[int]] = {}
        for chrom, pos, ref, _ in variant_positions or ():
            by_chrom.setdefault(chrom, set()).update(range(pos, pos + len(ref)))
        variant_sites = {chrom: sorted(positions)
                         for chrom, positions in by_chrom.items()}
    cfg = dict(bam_path=str(bam_path), reference=str(reference_fasta) if reference_fasta else None,
               technology=technology, variant_positions=variant_positions or set(),
               min_mapq=min_mapq, min_base_qual=min_base_qual, tmp_dir=str(tmp_dir),
               variant_sites=variant_sites,
               confident_intervals=confident_intervals)

    results: dict[int, tuple] = {}
    try:
        if threads <= 1 or len(windows) <= 1:
            _init_worker(cfg)
            for w in windows:
                r = _process_window(w)
                results[r[0]] = r
            _W.clear()
        else:
            try:
                ctx = mp.get_context("fork")
            except ValueError:
                ctx = mp.get_context()
            with ctx.Pool(min(threads, len(windows)), initializer=_init_worker,
                          initargs=(cfg,)) as pool:
                done = 0
                for r in pool.imap_unordered(_process_window, windows):
                    results[r[0]] = r
                    done += 1
                    if done % 25 == 0 or done == len(windows):
                        progress(f"[extract] {technology}: {done}/{len(windows)} windows done")

        hist: Counter = Counter()
        calib_total_hist: Counter = Counter()
        calib_error_hist: Counter = Counter()
        analytics = new_analytics()
        n_all = n_err = n_var = 0
        for out_path, kind in ((errors_csv, 5), (variants_csv, 6)):
            with open(out_path, "w", newline="") as out:
                csv.writer(out).writerow(CSV_FIELDS)
                for idx in sorted(results):
                    part = Path(results[idx][kind])
                    with open(part, "r", newline="") as src:
                        shutil.copyfileobj(src, out, 1 << 20)
                    part.unlink()
        for idx in sorted(results):
            _, a, e, v, h, _, _, total_hist, error_hist, worker_analytics = results[idx]
            n_all += a; n_err += e; n_var += v
            hist.update(h)
            calib_total_hist.update(total_hist)
            calib_error_hist.update(error_hist)
            merge_analytics(analytics, worker_analytics)
    finally:
        shutil.rmtree(tmp_dir, ignore_errors=True)

    if n_err != sum(hist.values()) or n_err != sum(calib_error_hist.values()):
        raise RuntimeError(
            "eligible-error invariant failed: errors.csv, error histogram, and "
            "calibration errors disagree"
        )
    return ExtractionResult(n_all, n_err, n_var, hist, errors_csv, variants_csv,
                            calib_total_hist, calib_error_hist, analytics)


def _collect_window(task: tuple) -> list[Mismatch]:
    idx, chrom, start, end = task
    bam, fasta = _worker_handles()
    return list(_scan_region(bam, fasta, _W["technology"], chrom, start, end,
                             _W["min_mapq"], _W["min_base_qual"], True,
                             confident_intervals=_W.get("confident_intervals")))


def iter_mismatches_parallel(
    bam_path: str | Path,
    technology: str,
    reference_fasta: Optional[str | Path] = None,
    min_mapq: int = 1,
    min_base_qual: int = 0,
    threads: int = 1,
    window_size: int = 5_000_000,
    confident_intervals: Optional[dict[str, list[tuple[int, int]]]] = None,
) -> Iterator[Mismatch]:
    if threads <= 1:
        yield from iter_mismatches(bam_path, technology, reference_fasta,
                                   min_mapq=min_mapq, min_base_qual=min_base_qual,
                                   confident_intervals=confident_intervals)
        return
    windows = plan_windows(bam_path, window_size)
    cfg = dict(bam_path=str(bam_path), reference=str(reference_fasta) if reference_fasta else None,
               technology=technology, variant_positions=set(),
               min_mapq=min_mapq, min_base_qual=min_base_qual, tmp_dir="",
               confident_intervals=confident_intervals)
    try:
        ctx = mp.get_context("fork")
    except ValueError:
        ctx = mp.get_context()
    with ctx.Pool(min(threads, max(1, len(windows))), initializer=_init_worker,
                  initargs=(cfg,)) as pool:
        for chunk in pool.imap(_collect_window, windows):   # ordered
            yield from chunk

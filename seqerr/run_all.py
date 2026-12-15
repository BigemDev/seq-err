"""Run the paired-read mismatch and quality comparison pipeline."""
from __future__ import annotations

import argparse
import os
import re
import shutil
import subprocess
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

import pysam

from .bam_reader import extract_errors_parallel
from .vcf_reader import load_variant_positions, variant_sites
from .quality_stats import QualityDistribution, summarize_comparison
from .calibration import Calibration, plot_calibration, summarize_calibration
from .bqsr_compare import (
    compare_bqsr_samples,
    summarize_bam_by_sample,
    write_bqsr_comparison_json,
)


@dataclass
class TechnologyResult:
    label: str
    bam_path: Path
    n_mismatches: int
    n_errors: int
    n_variants: int
    errors_csv: Path
    variants_csv: Path
    distribution: QualityDistribution
    calibration: Calibration


_BWA_INDEX_EXT = (".amb", ".ann", ".bwt", ".pac", ".sa")


def ensure_bwa_index(reference: str | Path) -> None:
    ref = str(reference)
    if all(Path(ref + ext).exists() for ext in _BWA_INDEX_EXT):
        print(f"[index] using existing BWA index for {ref}", flush=True)
        return
    print(f"[index] building BWA index for {ref}", flush=True)
    subprocess.run(["bwa", "index", ref], check=True)
    print(f"[index] BWA index ready for {ref}", flush=True)


_PRESET_TO_BWA_OPTS = {
    "sr": [],
    "map-ont": ["-x", "ont2d"],
    "map-pb": ["-x", "pacbio"],
    "map-hifi": ["-x", "pacbio"],
    "intractg": ["-x", "intractg"],
}


def map_paired_bwa_mem(
    reads_r1: str | Path,
    reads_r2: str | Path,
    reference_fasta: str | Path,
    out_bam: str | Path,
    label: str,
    threads: int = 4,
    sort_threads: Optional[int] = None,
    sort_mem: str = "1G",
    platform: str = "ILLUMINA",
    preset: str = "sr",
) -> int:
    """Map paired reads with bwa mem and write a sorted, indexed BAM."""
    if preset not in _PRESET_TO_BWA_OPTS:
        raise ValueError(f"unknown preset {preset!r}; supported presets: "
                         f"{', '.join(sorted(_PRESET_TO_BWA_OPTS))}")
    if threads < 1:
        raise ValueError("threads must be >= 1")
    if sort_threads is None:
        sort_threads = max(1, min(8, threads // 2))
    if sort_threads < 1:
        raise ValueError("sort_threads must be >= 1")
    out_bam = Path(out_bam)
    out_bam.parent.mkdir(parents=True, exist_ok=True)
    ensure_bwa_index(reference_fasta)

    print(f"[map:{label}] starting paired-end mapping", flush=True)
    print(f"[map:{label}] R1={reads_r1} R2={reads_r2}", flush=True)
    print(f"[map:{label}] bwa threads={threads}; samtools sort threads={sort_threads}; "
          f"sort memory/thread={sort_mem}; output={out_bam}", flush=True)

    rg = f"@RG\\tID:{label}\\tSM:{label}\\tPL:{platform}"

    bwa_cmd = ["bwa", "mem", "-t", str(threads), "-R", rg,
               *_PRESET_TO_BWA_OPTS[preset], str(reference_fasta),
               str(reads_r1), str(reads_r2)]
    sort_cmd = ["samtools", "sort", "-@", str(sort_threads), "-m", sort_mem,
                "-T", str(out_bam.with_suffix("")) + ".sorttmp",
                "-o", str(out_bam), "-"]

    started = time.monotonic()
    bwa = subprocess.Popen(bwa_cmd, stdout=subprocess.PIPE)
    try:
        srt = subprocess.Popen(sort_cmd, stdin=bwa.stdout)
    except BaseException:
        bwa.stdout.close()
        bwa.terminate()
        bwa.wait()
        raise
    bwa.stdout.close()
    srt_rc = srt.wait()
    bwa_rc = bwa.wait()
    if bwa_rc != 0:
        raise RuntimeError(f"bwa mem failed with exit code {bwa_rc}")
    if srt_rc != 0:
        raise RuntimeError(f"samtools sort failed with exit code {srt_rc}")

    print(f"[map:{label}] indexing BAM using {sort_threads} threads", flush=True)
    subprocess.run(["samtools", "index", "-@", str(sort_threads), str(out_bam)], check=True)

    with pysam.AlignmentFile(str(out_bam), "rb") as bam:
        n_mapped = sum(s.mapped for s in bam.get_index_statistics())
    print(f"[map:{label}] complete: {n_mapped:,} mapped reads in "
          f"{time.monotonic() - started:.1f}s -> {out_bam}", flush=True)
    return n_mapped


def _validate_input_file(path: str | Path, description: str) -> Path:
    file_path = Path(path)
    if not file_path.is_file():
        raise FileNotFoundError(f"{description} does not exist or is not a file: {file_path}")
    if file_path.stat().st_size == 0:
        raise ValueError(f"{description} is empty: {file_path}")
    if not os.access(file_path, os.R_OK):
        raise PermissionError(f"{description} is not readable: {file_path}")
    return file_path


def _read_first_fastx(path: Path):
    try:
        with pysam.FastxFile(str(path)) as fastx:
            return next(fastx, None)
    except (OSError, ValueError) as exc:
        raise ValueError(f"Cannot read FASTA/FASTQ input {path}: {exc}") from exc


def _validate_read_pair(label: str, reads_r1: str, reads_r2: str) -> None:
    r1_path = _validate_input_file(reads_r1, f"[{label}] R1 reads")
    r2_path = _validate_input_file(reads_r2, f"[{label}] R2 reads")
    first_r1, first_r2 = _read_first_fastx(r1_path), _read_first_fastx(r2_path)
    if first_r1 is None or first_r2 is None:
        raise ValueError(f"[{label}] read pair contains an empty FASTA/FASTQ file")
    # Check a pair without imposing a full extra decompression pass over large FASTQs.
    name_r1 = first_r1.name.split()[0].removesuffix("/1")
    name_r2 = first_r2.name.split()[0].removesuffix("/2")
    if name_r1 != name_r2:
        raise ValueError(
            f"[{label}] R1/R2 first read names do not match: "
            f"{first_r1.name!r} vs {first_r2.name!r}"
        )
    if (first_r1.quality is None) != (first_r2.quality is None):
        raise ValueError(f"[{label}] R1 and R2 must both be FASTA or both be FASTQ")


def _validate_bam(path: str | Path, description: str) -> Path:
    bam_path = _validate_input_file(path, description)
    try:
        with pysam.AlignmentFile(str(bam_path), "rb") as bam:
            if not bam.has_index():
                raise ValueError(f"{description} must be indexed: {bam_path}")
    except (OSError, ValueError) as exc:
        if isinstance(exc, ValueError) and "must be indexed" in str(exc):
            raise
        raise ValueError(f"Cannot open indexed {description} {bam_path}: {exc}") from exc
    return bam_path


def _validate_run_inputs(
    label_a: str, label_b: str,
    reads_a1: Optional[str], reads_a2: Optional[str],
    reads_b1: Optional[str], reads_b2: Optional[str],
    bam_a: Optional[str], bam_b: Optional[str],
    reference: Optional[str], vcf: Optional[str],
    vcf_a: Optional[str], vcf_b: Optional[str],
    auto_gatk: bool, bqsr: bool, threads: int,
) -> None:
    if threads < 1:
        raise ValueError("--threads must be >= 1")
    if label_a in (".", "..") or label_b in (".", "..") or not re.fullmatch(
            r"[A-Za-z0-9_.-]+", label_a or "") or not re.fullmatch(
            r"[A-Za-z0-9_.-]+", label_b or ""):
        raise ValueError("Labels must contain only letters, digits, dots, underscores, or hyphens")
    if label_a == label_b:
        raise ValueError("--label-a and --label-b must be different")
    if bqsr and (not bam_a or not bam_b):
        raise ValueError(
            "--bqsr requires --bam-a and --bam-b: first map the FASTQ pairs to "
            "indexed BAMs, then provide the pre-BQSR BAM and post-BQSR BAM path"
        )

    inputs = (
        (label_a, reads_a1, reads_a2, bam_a),
        (label_b, reads_b1, reads_b2, bam_b),
    )
    for label, reads1, reads2, bam_path in inputs:
        if bool(reads1) != bool(reads2):
            raise ValueError(f"[{label}] R1 and R2 must both be provided")
        if bam_path and (reads1 or reads2):
            bam_flag = "--bam-a" if label == label_a else "--bam-b"
            raise ValueError(f"[{label}] provide either {bam_flag} or both read files, not both")
        if bam_path:
            is_bqsr_output = bqsr and label == label_b and not Path(bam_path).exists()
            if not is_bqsr_output:
                _validate_bam(bam_path, f"[{label}] BAM")
        elif reads1 and reads2:
            _validate_read_pair(label, reads1, reads2)
        else:
            raise ValueError(f"[{label}] provide both R1/R2 reads or an indexed BAM")

    if (reads_a1 or reads_a2 or reads_b1 or reads_b2) and not reference:
        raise ValueError("--reference is required when mapping from reads")
    if reference:
        _validate_input_file(reference, "Reference FASTA")
    if auto_gatk and not reference:
        raise ValueError("--reference is required with --auto-gatk")
    for path, description in ((vcf, "VCF"), (vcf_a, "VCF A"), (vcf_b, "VCF B")):
        if path:
            _validate_input_file(path, description)
    if bqsr and bam_a and bam_b:
        if Path(bam_a).resolve() == Path(bam_b).resolve():
            raise ValueError("--bam-b must be a different path from --bam-a for BQSR")
        if not Path(bam_b).exists() and not vcf:
            raise ValueError("--vcf is required as GATK known sites to create --bam-b")
        if not Path(bam_b).exists() and not reference:
            raise ValueError("--reference is required to create the post-BQSR --bam-b")


def read_fai(reference: str | Path) -> list[tuple[str, int]]:
    fai = Path(f"{reference}.fai")
    if not fai.exists():
        subprocess.run(["samtools", "faidx", str(reference)], check=True)
    contigs = []
    with open(fai) as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            contigs.append((parts[0], int(parts[1])))
    return contigs


def plan_intervals(contigs: list[tuple[str, int]], chunk_size: int) -> list[list[str]]:
    if chunk_size < 1:
        raise ValueError("chunk_size must be >= 1")
    tasks: list[list[str]] = []
    cur: list[str] = []
    cur_size = 0
    for name, length in contigs:
        if length > chunk_size:
            if cur:
                tasks.append(cur)
                cur, cur_size = [], 0
            for start in range(1, length + 1, chunk_size):
                end = min(start + chunk_size - 1, length)
                tasks.append([f"{name}:{start}-{end}"])
        else:
            cur.append(name)
            cur_size += length
            if cur_size >= chunk_size:
                tasks.append(cur)
                cur, cur_size = [], 0
    if cur:
        tasks.append(cur)
    return tasks


def _run_task(i, intervals, bam, reference, work_dir, java_options):
    shard_vcf = work_dir / f"shard_{i:05d}.vcf.gz"
    log = work_dir / f"shard_{i:05d}.log"
    cmd = ["gatk"]
    if java_options:
        cmd += ["--java-options", java_options]
    cmd += ["HaplotypeCaller", "-R", str(reference), "-I", str(bam),
            "-O", str(shard_vcf), "--native-pair-hmm-threads", "1"]
    for iv in intervals:
        cmd += ["-L", iv]
    with open(log, "w") as lf:
        rc = subprocess.run(cmd, stdout=lf, stderr=subprocess.STDOUT).returncode
    if rc != 0:
        raise RuntimeError(f"HaplotypeCaller failed on task {i} ({intervals[:3]}...), see {log}")
    return shard_vcf


def run_haplotypecaller_parallel(
    bam_path: str | Path,
    reference: str | Path,
    out_vcf: str | Path,
    threads: int = 4,
    chunk_size: int = 25_000_000,
    java_options: Optional[str] = None,
    keep_tmp: bool = False,
) -> Path:
    out_vcf = Path(out_vcf)
    out_vcf.parent.mkdir(parents=True, exist_ok=True)
    work_dir = out_vcf.parent / f"{out_vcf.stem}_hc_tmp"
    work_dir.mkdir(parents=True, exist_ok=True)

    tasks = plan_intervals(read_fai(reference), chunk_size)
    if not tasks:
        raise ValueError(f"reference has no contigs to process: {reference}")
    print(f"[gatk] {out_vcf.name}: {len(tasks)} interval tasks, {threads} parallel")

    shards: dict[int, Path] = {}
    with ThreadPoolExecutor(max_workers=max(1, threads)) as pool:
        futures = {pool.submit(_run_task, i, t, bam_path, reference, work_dir, java_options): i
                   for i, t in enumerate(tasks)}
        done = 0
        try:
            for fut in as_completed(futures):
                shards[futures[fut]] = fut.result()
                done += 1
                print(f"[gatk] {out_vcf.name}: {done}/{len(tasks)} tasks done", flush=True)
        except BaseException:
            for f in futures:
                f.cancel()
            raise

    ordered = [str(shards[i]) for i in sorted(shards)]
    if len(ordered) == 1:
        subprocess.run(["bcftools", "view", "-O", "v", "-o", str(out_vcf), ordered[0]], check=True)
    else:
        subprocess.run(["bcftools", "concat", "-a", "-O", "v", "-o", str(out_vcf)] + ordered,
                       check=True)

    if not keep_tmp:
        shutil.rmtree(work_dir, ignore_errors=True)
    return out_vcf


def _get_or_map_bam(
    label: str,
    out_dir: Path,
    reads_r1: Optional[str],
    reads_r2: Optional[str],
    bam: Optional[str],
    reference: Optional[str],
    preset: str,
    threads: int = 1,
) -> Path:
    if bam:
        if reads_r1 or reads_r2:
            raise ValueError(f"[{label}] provide either --bam or both read files, not both")
        return Path(bam)
    if not reads_r1 or not reads_r2:
        raise ValueError(f"[{label}] both R1 and R2 reads are required unless a BAM is provided")
    if not reference:
        raise ValueError(f"[{label}] --reference is required when mapping from reads")

    bam_path = out_dir / label / f"{label}.sorted.bam"
    n = map_paired_bwa_mem(
        reads_r1=reads_r1, reads_r2=reads_r2, reference_fasta=reference,
        out_bam=bam_path, label=label, threads=threads, preset=preset,
    )
    print(f"[{label}] mapped {n} alignments with bwa mem -> {bam_path}")
    return bam_path


def _extract_and_classify(
    label: str,
    bam_path: Path,
    out_dir: Path,
    reference: Optional[str],
    variant_positions: set,
    sites: dict[str, list[int]],
    min_mapq: int,
    min_base_qual: int,
    threads: int = 1,
    window_mb: int = 5,
) -> TechnologyResult:
    tech_dir = out_dir / label
    tech_dir.mkdir(parents=True, exist_ok=True)
    errors_csv = tech_dir / "errors.csv"
    variants_csv = tech_dir / "variants.csv"

    extract_started = time.monotonic()
    print(f"[extract:{label}] scanning {bam_path} with up to {threads} workers "
          f"(window={window_mb} Mb)", flush=True)
    res = extract_errors_parallel(
        bam_path=bam_path,
        technology=label,
        errors_csv=errors_csv,
        variants_csv=variants_csv,
        reference_fasta=reference,
        variant_positions=variant_positions,
        variant_sites=sites,
        min_mapq=min_mapq,
        min_base_qual=min_base_qual,
        threads=threads,
        window_size=window_mb * 1_000_000,
    )

    dist = QualityDistribution.from_histogram(label, res.error_hist)
    dist.write_histogram_csv(tech_dir / "error_qual_histogram.csv")
    calibration = Calibration(label, res.calib_total_hist, res.calib_error_hist)
    calibration.write_csv(tech_dir / "calibration.csv")

    print(f"[{label}] {res.n_mismatches:,} raw mismatches "
          f"-> {res.n_errors:,} errors, {res.n_variants:,} known variants "
          f"in {time.monotonic() - extract_started:.1f}s", flush=True)

    return TechnologyResult(
        label=label,
        bam_path=bam_path,
        n_mismatches=res.n_mismatches,
        n_errors=res.n_errors,
        n_variants=res.n_variants,
        errors_csv=errors_csv,
        variants_csv=variants_csv,
        distribution=dist,
        calibration=calibration,
    )


def _prepare_reference(reference_path: Path):
    # samtools faidx
    if not Path(f"{reference_path}.fai").exists():
        subprocess.run(["samtools", "faidx", str(reference_path)], check=True)

    # gatk CreateSequenceDictionary
    dict_path = reference_path.with_suffix(".dict")
    if not dict_path.exists():
        subprocess.run([
            "gatk", "CreateSequenceDictionary",
            "-R", str(reference_path),
            "-O", str(dict_path)
        ], check=True)


def _create_bqsr_bam(
    bam_before: Path,
    bam_after: Path,
    reference: str | Path,
    known_sites: str | Path,
    threads: int = 1,
    java_options: Optional[str] = None,
) -> Path:
    """Create and index a post-BQSR BAM using GATK, without exposing partial output."""
    if bam_before.resolve() == bam_after.resolve():
        raise ValueError("--bam-b must be a different path from --bam-a for BQSR")
    if not bam_before.is_file():
        raise FileNotFoundError(f"pre-BQSR BAM does not exist: {bam_before}")
    if not Path(known_sites).is_file():
        raise FileNotFoundError(f"BQSR known-sites VCF does not exist: {known_sites}")

    bam_after.parent.mkdir(parents=True, exist_ok=True)
    reference_path = Path(reference)
    _prepare_reference(reference_path)

    with tempfile.TemporaryDirectory(
        prefix=f".{bam_after.name}.", dir=bam_after.parent
    ) as temp_dir_name:
        temp_dir = Path(temp_dir_name)
        recal_table = temp_dir / "recal.table"
        temp_bam = temp_dir / bam_after.name
        gatk = ["gatk"]
        if java_options:
            gatk += ["--java-options", java_options]

        print(f"[bqsr] creating recalibration table from {bam_before}")
        subprocess.run(gatk + [
            "BaseRecalibrator",
            "-R", str(reference_path),
            "-I", str(bam_before),
            "--known-sites", str(known_sites),
            "-O", str(recal_table),
        ], check=True)

        print(f"[bqsr] applying recalibration -> {bam_after}")
        subprocess.run(gatk + [
            "ApplyBQSR",
            "-R", str(reference_path),
            "-I", str(bam_before),
            "--bqsr-recal-file", str(recal_table),
            "-O", str(temp_bam),
        ], check=True)
        subprocess.run([
            "samtools", "index", "-@", str(max(1, min(8, threads - 1))), str(temp_bam)
        ], check=True)

        os.replace(Path(f"{temp_bam}.bai"), Path(f"{bam_after}.bai"))
        os.replace(temp_bam, bam_after)

    print(f"[bqsr] created indexed BAM {bam_after}")
    return bam_after


def _intersect_vcfs(vcf_a: Path, vcf_b: Path, out_vcf: Path, threads: int = 1):
    t = str(max(1, threads))
    indexed = []
    for vcf in (vcf_a, vcf_b):
        if vcf.suffix == ".bcf" or vcf.name.endswith((".vcf.gz", ".vcf.bgz")):
            compressed = vcf
        else:
            compressed = Path(f"{vcf}.gz")
            with open(compressed, "wb") as out:
                subprocess.run(["bgzip", "-@", t, "-c", str(vcf)], stdout=out, check=True)
        subprocess.run(["bcftools", "index", "--threads", t, "-f", str(compressed)], check=True)
        indexed.append(str(compressed))

    subprocess.run([
        "bcftools", "isec", "--threads", t, "-n=2", "-w", "1",
        *indexed,
        "-O", "v", "-o", str(out_vcf)
    ], check=True)


def run_all(
    out_dir: str | Path,
    label_a: str,
    label_b: str,
    reads_a1: Optional[str] = None,
    reads_a2: Optional[str] = None,
    reads_b1: Optional[str] = None,
    reads_b2: Optional[str] = None,
    bam_a: Optional[str] = None,
    bam_b: Optional[str] = None,
    reference: Optional[str] = None,
    vcf: Optional[str] = None,
    min_mapq: int = 1,
    min_base_qual: int = 0,
    auto_gatk: bool = False,
    threads: int = 4,
    hc_chunk_mb: int = 25,
    gatk_java_options: Optional[str] = None,
    extract_window_mb: int = 5,
    vcf_a: Optional[str] = None,
    vcf_b: Optional[str] = None,
    consensus: bool = True,
    preset: str = "sr",
    bqsr: bool = False,
) -> tuple[TechnologyResult, TechnologyResult]:
    if bool(vcf_a) != bool(vcf_b):
        raise ValueError("Both --vcf-a and --vcf-b must be provided together")
    if vcf and (vcf_a or auto_gatk):
        raise ValueError("Use either --vcf, --vcf-a/--vcf-b, or --auto-gatk")
    if auto_gatk and (vcf_a or vcf_b):
        raise ValueError("Use either --auto-gatk or --vcf-a/--vcf-b")

    _validate_run_inputs(
        label_a, label_b, reads_a1, reads_a2, reads_b1, reads_b2,
        bam_a, bam_b, reference, vcf, vcf_a, vcf_b,
        auto_gatk, bqsr, threads,
    )
    if hc_chunk_mb < 1:
        raise ValueError("--hc-chunk-mb must be >= 1")
    if extract_window_mb < 1:
        raise ValueError("--extract-window-mb must be >= 1")

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    run_started = time.monotonic()
    print(f"[run] starting comparison: {label_a} vs {label_b}", flush=True)
    variant_mode = "auto-gatk" if auto_gatk else (
        "provided VCF" if (vcf or vcf_a) else "no VCF"
    )
    print(f"[run] output={out_dir} threads={threads} variant_mode={variant_mode} "
          f"bqsr_compare={'on' if bqsr else 'off'}", flush=True)
    print(f"[run:{label_a}] input="
          f"{bam_a if bam_a else f'{reads_a1} + {reads_a2}'}", flush=True)
    print(f"[run:{label_b}] input="
          f"{bam_b if bam_b else f'{reads_b1} + {reads_b2}'}", flush=True)

    print(f"[run] preparing {label_a} BAM", flush=True)
    bam_path_a = _get_or_map_bam(
        label_a, out_dir, reads_a1, reads_a2, bam_a, reference, preset, threads)
    if bqsr and not Path(bam_b).is_file():
        if not reference:
            raise ValueError("--reference is required to create the post-BQSR BAM")
        if not vcf:
            raise ValueError("--vcf is required as GATK BQSR known sites when --bam-b is missing")
        _create_bqsr_bam(
            bam_path_a, Path(bam_b), reference, vcf,
            threads=threads, java_options=gatk_java_options,
        )
    print(f"[run] preparing {label_b} BAM", flush=True)
    bam_path_b = _get_or_map_bam(
        label_b, out_dir, reads_b1, reads_b2, bam_b, reference, preset, threads)

    print("[run] preparing variant positions", flush=True)
    variant_started = time.monotonic()
    variant_positions_a, variant_positions_b = _variant_positions_for_samples(
        auto_gatk, reference, out_dir, label_a, label_b, bam_path_a, bam_path_b,
        vcf, vcf_a, vcf_b, consensus, threads, hc_chunk_mb, gatk_java_options)
    print(f"[run] variant preparation complete in {time.monotonic() - variant_started:.1f}s "
          f"(A={len(variant_positions_a):,}, B={len(variant_positions_b):,} sites)", flush=True)
    sites = variant_sites(variant_positions_a, variant_positions_b)

    print(f"[run] extracting and classifying {label_a}", flush=True)
    result_a = _extract_and_classify(
        label_a, bam_path_a, out_dir, reference, variant_positions_a, sites,
        min_mapq, min_base_qual, threads, extract_window_mb)
    print(f"[run] extracting and classifying {label_b}", flush=True)
    result_b = _extract_and_classify(
        label_b, bam_path_b, out_dir, reference, variant_positions_b, sites,
        min_mapq, min_base_qual, threads, extract_window_mb)

    _write_summary(out_dir, label_a, label_b, result_a, result_b)
    if bqsr:
        print(f"[bqsr compare] summarizing pre-BQSR BAM {bam_path_a}", flush=True)
        before = summarize_bam_by_sample(
            bam_path_a, reference, min_mapq=min_mapq, variant_sites=sites,
            threads=threads,
        )
        print(f"[bqsr compare] summarizing post-BQSR BAM {bam_path_b}", flush=True)
        after = summarize_bam_by_sample(
            bam_path_b, reference, min_mapq=min_mapq, variant_sites=sites,
            threads=threads,
        )
        report = compare_bqsr_samples(before, after)
        bqsr_path = out_dir / "bqsr_comparison.json"
        write_bqsr_comparison_json(report, bqsr_path)
        status_counts = {}
        for sample in report["samples"]:
            status_counts[sample["status"]] = status_counts.get(sample["status"], 0) + 1
            if sample["status"] in ("missing_before", "missing_after", "count_mismatch"):
                print(f"[bqsr compare] warning: {sample['sample']}: {sample['status']}")
        print(f"[bqsr compare] samples={len(report['samples'])} statuses={status_counts}",
              flush=True)
        print(f"[bqsr compare] wrote {bqsr_path}", flush=True)
    print(f"[run] complete in {time.monotonic() - run_started:.1f}s; results in {out_dir}",
          flush=True)
    return result_a, result_b


def _variant_positions_for_samples(
    auto_gatk: bool,
    reference: Optional[str],
    out_dir: Path,
    label_a: str,
    label_b: str,
    bam_a: Path,
    bam_b: Path,
    vcf: Optional[str],
    vcf_a: Optional[str],
    vcf_b: Optional[str],
    consensus: bool,
    threads: int,
    hc_chunk_mb: int,
    gatk_java_options: Optional[str],
) -> tuple[set, set]:
    if vcf_a and vcf_b:
        if consensus:
            _intersect_vcfs(Path(vcf_a), Path(vcf_b), out_dir / "consensus.vcf", threads)
        return (load_variant_positions(vcf_a, threads=threads),
                load_variant_positions(vcf_b, threads=threads))

    if not auto_gatk:
        positions = load_variant_positions(vcf, threads=threads) if vcf else set()
        return positions, positions
    if not reference:
        raise ValueError("--reference is required for --auto-gatk")

    _prepare_reference(Path(reference))
    paths = (out_dir / label_a / f"{label_a}.vcf", out_dir / label_b / f"{label_b}.vcf")
    for bam_path, vcf_path in zip((bam_a, bam_b), paths):
        run_haplotypecaller_parallel(
            bam_path, reference, vcf_path, threads=threads,
            chunk_size=hc_chunk_mb * 1_000_000, java_options=gatk_java_options)
    if consensus:
        _intersect_vcfs(paths[0], paths[1], out_dir / "consensus.vcf", threads)
    positions_a = load_variant_positions(str(paths[0]), threads=threads)
    positions_b = load_variant_positions(str(paths[1]), threads=threads)
    return positions_a, positions_b


def _write_summary(out_dir, label_a, label_b, result_a, result_b):
    summary = summarize_comparison({label_a: result_a.distribution,
                                    label_b: result_b.distribution})
    calibrations = {label_a: result_a.calibration, label_b: result_b.calibration}
    summary += "\n\n" + summarize_calibration(calibrations)
    plot_calibration(calibrations, out_dir / "calibration.png")
    summary_path = out_dir / "comparison_summary.txt"
    summary_path.write_text(summary + "\n")
    print()
    print(summary)
    print(f"\n[done] full report written under {out_dir}/")


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="seqerr.run_all", description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument("--reads-a1", help="technology A: R1 reads (FASTA/FASTQ, .gz OK)")
    p.add_argument("--reads-a2", help="technology A: R2 reads (FASTA/FASTQ, .gz OK)")
    p.add_argument("--reads-b1", help="technology B: R1 reads (FASTA/FASTQ, .gz OK)")
    p.add_argument("--reads-b2", help="technology B: R2 reads (FASTA/FASTQ, .gz OK)")
    p.add_argument("--bam-a", help="technology A: already-mapped, indexed BAM (skip mapping)")
    p.add_argument("--bam-b", help="technology B BAM; with --bqsr, created from --bam-a if missing")
    p.add_argument("--bqsr", action="store_true",
                   help="create missing --bam-b with GATK BQSR, then compare it with --bam-a")
    p.add_argument("--label-a", default="illumina")
    p.add_argument("--label-b", default="bgi")
    p.add_argument("--reference", help="reference FASTA (required if mapping from reads)")
    p.add_argument("--vcf", help="VCF/BCF of called variants, to separate variants from errors")
    p.add_argument("--vcf-a", help="technology A: its own called VCF (requires --vcf-b)")
    p.add_argument("--vcf-b", help="technology B: its own called VCF (requires --vcf-a)")
    p.add_argument("--consensus", action=argparse.BooleanOptionalAction, default=True,
                   help="write consensus.vcf from per-technology VCFs (default: enabled)")
    p.add_argument("--out-dir", required=True)
    p.add_argument("--preset", default="sr", help="mapping preset for mapping (default: sr)")
    p.add_argument("--min-mapq", type=int, default=1)
    p.add_argument("--min-base-qual", type=int, default=0)
    p.add_argument("--auto-gatk", action="store_true", help="Auto gen VCF with GATK")
    add_threading_args(p)
    return p


def add_threading_args(p: argparse.ArgumentParser) -> None:
    p.add_argument("--threads", type=int, default=4,
                   help="threads/processes used by mapping, variant calling, extraction and BQSR comparison")
    p.add_argument("--hc-chunk-mb", type=int, default=25,
                   help="default: 25")
    p.add_argument("--gatk-java-options", default=None,
                   help='default: no limit')
    p.add_argument("--extract-window-mb", type=int, default=5,
                   help="default: 5")


def main(argv: list[str] | None = None) -> None:
    args = build_parser().parse_args(argv)
    run_all(
        out_dir=args.out_dir,
        label_a=args.label_a,
        label_b=args.label_b,
        reads_a1=args.reads_a1,
        reads_a2=args.reads_a2,
        reads_b1=args.reads_b1,
        reads_b2=args.reads_b2,
        bam_a=args.bam_a,
        bam_b=args.bam_b,
        bqsr=args.bqsr,
        reference=args.reference,
        vcf=args.vcf,
        vcf_a=args.vcf_a,
        vcf_b=args.vcf_b,
        consensus=args.consensus,
        preset=args.preset,
        min_mapq=args.min_mapq,
        min_base_qual=args.min_base_qual,
        auto_gatk=args.auto_gatk,
        threads=args.threads,
        hc_chunk_mb=args.hc_chunk_mb,
        gatk_java_options=args.gatk_java_options,
        extract_window_mb=args.extract_window_mb,
    )


if __name__ == "__main__":
    main()

# seq-err

`seq-err` compares vendor-declared base quality (Phred Q) with observed
substitution error rates for Illumina and BGI short reads up to 300 bp. Natural
genetic variation must be excluded from the analysis, so variant-covered
positions are removed from error and calibration counts.

## Requirements

Run the project and its tests in Docker. The image includes Python dependencies,
`bwa`, `samtools`, `bcftools`, `tabix`, and GATK.

```bash
docker build -t seq-err .
docker run --rm -v "$PWD":/app seq-err python -m pytest -q
```

Pipeline logs are timestamped on stdout. To keep the log while preserving the
pipeline exit status, use Bash `set -o pipefail` before piping through `tee`:

```bash
set -o pipefail
docker run --rm -v "$PWD":/app seq-err python -m seqerr.run_all ... | tee run.log
```

Add `--quiet` to suppress progress and external-tool output while retaining
warnings, errors, and the final summary.

Tests create small synthetic references, reads, BAMs, and VCFs in temporary
directories. They do not download or process real sequencing datasets.

## Synthetic end to end run

Generate a small paired-end dataset and reference:

```bash
docker run --rm -v "$PWD":/app seq-err python tests/make_synthetic_data.py
```

Run the comparison:

```bash
docker run --rm -v "$PWD":/app seq-err \
  python -m seqerr.run_all \
  --reads-a1 synthetic_illumina_R1.fastq --reads-a2 synthetic_illumina_R2.fastq \
  --reads-b1 synthetic_bgi_R1.fastq --reads-b2 synthetic_bgi_R2.fastq \
  --label-a illumina --label-b bgi \
  --reference synthetic_ref.fa \
  --out-dir synthetic_results
```

`run_all` requires `--reference` for the analytics. By default, mapping writes
`PL:ILLUMINA` for technology A and `PL:DNBSEQ` for technology B. Override these
with `--platform-a` and `--platform-b`. An optional `--confident-bed` limits all
base counts and outputs to BED intervals (zero-based, half-open coordinates).

Without a VCF or `--auto-gatk`, the run prints a warning and records it in
`comparison_summary.txt`: natural variation cannot be excluded. A supplied VCF
must share at least one contig name with its BAM.

## Outputs and graphs

`run_all` writes `comparison_summary.txt`, an aggregate `calibration.png`, and
`reference_match_by_technology.png` with its CSV. The reference-match graph
compares technologies by substitution mismatches per 1,000,000 eligible bases;
the CSV also includes match rate and observed/expected error ratio.
Each technology directory contains `errors.csv`, `variants.csv`,
`calibration.csv`, `error_qual_histogram.csv` and `.png`, plus these graph and
CSV pairs:

- `declared_vs_empirical_q`: declared Q against smoothed empirical Q, with the
  `y = x` reference line. Points use all eligible bases in each declared-Q bin.
- `delta_q`: empirical Q minus declared Q for each Q bin; the orange line shows
  the eligible-base count for each bin.
- `cycle_r1` and `cycle_r2`: substitution error rate and delta Q by sequencing
  cycle, calculated separately for each read end.
- `substitution`: error rate for each reference-to-read-base substitution,
  oriented to the sequenced strand.
- `context_2mer`: error rate grouped by the two preceding reference bases in
  sequencing orientation. This graph is written when a reference is available.
- `error_qual_histogram`: count of observed substitution errors at each declared
  Q. This histogram describes error bases only; calibration graphs use all
  eligible bases.

`pipeline compare --out comparison.txt` also writes a combined
`comparison_error_qual_histogram.png` and per-technology histograms.
`pipeline extract` writes its single-technology error-quality histogram.

For `run_all --bqsr` and `pipeline bqsr compare`, the JSON report is accompanied
by `<report-stem>_reference_match.csv` and, when reference comparisons are
available, `<report-stem>_reference_match.png`. The graph compares each sample
(use the read-group `SM` field for technology names) before and after BQSR. Its
y-axis is substitution mismatches per 1,000,000 eligible bases, so coverage
depth is normalized. The CSV and JSON also report eligible bases, matching and
mismatching bases, reference-match rate, expected error rate from declared Q,
and observed/expected error-rate ratio. Eligible bases follow the same MAPQ,
ACGT, variant-site, and confident-region filters as calibration. This metric
needs a reference FASTA or usable BAM `MD` tags; otherwise it is marked
unavailable.

BQSR changes base qualities, not read sequences, so the reference-match rate
should usually stay the same before and after recalibration. This graph checks
reference agreement and allows normalized technology comparisons; it does not
mean BQSR repaired mismatches. Use the same reference, variant exclusions, and
confident BED when comparing technologies.

Calibration bins use all eligible bases at each declared Q. Empirical Q is smoothed as
`-10*log10((errors+1)/(bases+2))`; CSVs also include delta Q and 95% Wilson
intervals. The summary reports base-weighted mean absolute delta Q.

## Individual commands

```bash
python -m seqerr.pipeline map \
  --reads1 R1.fq --reads2 R2.fq --reference ref.fa --out sample.bam \
  --technology sample --platform DNBSEQ

python -m seqerr.pipeline extract \
  --bam sample.bam --technology sample --reference ref.fa \
  --vcf calls.vcf --confident-bed confident.bed --out-dir out

python -m seqerr.pipeline compare \
  --errors-a out/a/errors.csv --errors-b out/b/errors.csv \
  --label-a illumina --label-b bgi --out summary.txt

python -m seqerr.pipeline bqsr \
  --bam-before raw.bam --bam-after bqsr.bam --technology sample \
  --reference ref.fa --vcf calls.vcf --out deltas.csv

python -m seqerr.pipeline bqsr compare \
  --bam-before raw.bam --bam-after bqsr.bam --reference ref.fa \
  --vcf calls.vcf --out bqsr-comparison.json
```

Review sampled error sites in IGV (repeat `--sample` for each technology):

```bash
docker run --rm -v "$PWD":/app seq-err \
  python -m seqerr.pipeline igv-review \
  --sample illumina results/illumina/illumina.sorted.bam results/illumina/errors.csv \
  --sample bgi results/bgi/bgi.sorted.bam results/bgi/errors.csv \
  --reference synthetic_ref.fa --out-dir review --n 50 --seed 1
```

`--q-bin LOW-HIGH` can be repeated to sample up to `--n` rows per declared-Q
range and technology. Use `--no-screenshots --all` to write evidence for every
error without launching IGV, or set a large `--n` for a random sample. The
default automatic hint is `low_alt_support` when depth is at least 10 ACGT bases
and the alternate fraction is at most 0.1. Adjust these with
`--flag-min-depth` and `--flag-max-alt-fraction`; this flag is a review hint, not
proof that a call is a sequencing error. The selected alignment is placed in a
separate one-read BAM track loaded before the full BAM, and IGV downsampling is
disabled for snapshots.

Use `--threads` to control mapping and extraction workers. `--window-mb` on
`pipeline extract` and `--extract-window-mb` on `run_all` set the extraction
window size.

`run_all` accepts either indexed BAMs (`--bam-a` and `--bam-b`) or paired reads
for each technology. Variant sources are one shared `--vcf`, a pair of
`--vcf-a`/`--vcf-b`, or `--auto-gatk`. With `--bqsr`, `--bam-a` is pre-BQSR and
`--bam-b` is post-BQSR; if the latter is missing, GATK creates it using `--vcf`
as known sites. The normal workflow also writes `bqsr_comparison.json`.

## Analysis limits

- Only substitutions are counted as errors; insertions and deletions are not.
- Duplicate reads are skipped, but the pipeline does not mark them in output.
- Variants called from the same reads are weaker ground truth than an
  independent benchmark.
- Without a variant source, natural variation may be counted as sequencing
  error.

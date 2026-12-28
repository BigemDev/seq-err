"""
calibration.py

Compares declared base quality (Phred Q) with the empirically observed error
rate at that Q, per technology, to assess whether vendors over- or
under-state quality.

"""
from __future__ import annotations

import csv
import math
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

_WILSON_Z = 1.959963984540054


@dataclass
class Calibration:
    technology: str
    n_bases: Counter      # base_qual -> count of counted bases
    n_errors: Counter     # base_qual -> count of counted errors

    def rows(self) -> list[tuple[int, int, int, float, float, float, float, float]]:
        """Per-Q counts, observed rate, smoothed empirical Q, delta, and Wilson interval."""
        rows = []
        for q in sorted(self.n_bases):
            nb = self.n_bases[q]
            if nb == 0:
                continue
            ne = self.n_errors.get(q, 0)
            rate = ne / nb
            empirical_q = -10 * math.log10((ne + 1) / (nb + 2))
            delta_q = empirical_q - q
            denom = 1 + _WILSON_Z**2 / nb
            center = (rate + _WILSON_Z**2 / (2 * nb)) / denom
            margin = (_WILSON_Z * math.sqrt(
                rate * (1 - rate) / nb + _WILSON_Z**2 / (4 * nb**2)
            ) / denom)
            rows.append((q, nb, ne, rate, empirical_q, delta_q,
                         max(0.0, center - margin), min(1.0, center + margin)))
        return rows

    def write_csv(self, path: str | Path) -> None:
        with open(path, "w", newline="") as fh:
            writer = csv.writer(fh)
            writer.writerow(["technology", "base_qual", "n_bases", "n_errors",
                             "error_rate", "empirical_q", "delta_q",
                             "wilson_95_low", "wilson_95_high"])
            for q, nb, ne, rate, eq, delta_q, wilson_low, wilson_high in self.rows():
                writer.writerow([self.technology, q, nb, ne, rate,
                                 eq, delta_q, wilson_low, wilson_high])


def summarize_calibration(calibrations: dict[str, Calibration]) -> str:
    """One text table per technology with the observed/expected error-rate ratio."""
    lines = [f"{'technology':<12}{'n_bases':>10}{'n_errors':>10}"
             f"{'observed_error_rate':>20}{'expected_error_rate':>20}"
             f"{'observed/expected':>16}{'weighted_mean_abs_delta_q':>28}"]
    for tech, cal in calibrations.items():
        total_bases = sum(cal.n_bases.values())
        total_errors = sum(cal.n_errors.values())
        observed = total_errors / total_bases if total_bases else 0.0
        expected = (sum(nb * 10 ** (-q / 10) for q, nb in cal.n_bases.items())
                    / total_bases if total_bases else 0.0)
        ratio = observed / expected if expected else 0.0
        rows = cal.rows()
        mean_abs_delta = (sum(nb * abs(delta) for _, nb, _, _, _, delta, _, _ in rows)
                          / total_bases if total_bases else 0.0)
        lines.append(
            f"{tech:<12}{total_bases:>10}{total_errors:>10}"
            f"{observed:>20.6f}{expected:>20.6f}{ratio:>16.6f}"
            f"{mean_abs_delta:>28.6f}"
        )
    return "\n".join(lines)


def plot_calibration(calibrations: dict[str, Calibration], out_png: str | Path) -> None:
    """Declared Q (x) vs empirical Q (y), one series per technology, y=x reference."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots()
    xs_all: list[int] = []
    ys_all: list[float] = []
    for tech, cal in calibrations.items():
        xs, ys = [], []
        for q, nb, ne, rate, eq, _, _, _ in cal.rows():
            xs.append(q)
            ys.append(eq)
        if xs:
            ax.plot(xs, ys, marker="o", label=tech)
            xs_all.extend(xs)
            ys_all.extend(ys)
    if xs_all:
        lo = min(min(xs_all), min(ys_all)) - 1
        hi = max(max(xs_all), max(ys_all)) + 1
    else:
        lo, hi = 0, 40
    ax.plot([lo, hi], [lo, hi], linestyle="--", color="gray", label="y = x")
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.set_xlabel("declared base quality (Q)")
    ax.set_ylabel("empirical base quality (Q)")
    ax.set_title("Base-quality calibration: declared vs empirical Q")
    ax.legend()
    fig.tight_layout()
    fig.savefig(str(out_png))
    plt.close(fig)


def write_reference_match_comparison(
    calibrations: dict[str, Calibration], out_dir: str | Path,
) -> tuple[Path, Path]:
    """Write technology-level reference match rates normalized by eligible bases."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    csv_path = out_dir / "reference_match_by_technology.csv"
    png_path = out_dir / "reference_match_by_technology.png"
    rows = []
    with open(csv_path, "w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow([
            "technology", "eligible_bases", "reference_matches",
            "reference_mismatches", "reference_match_rate",
            "reference_mismatch_rate", "mismatches_per_million",
            "expected_error_rate", "observed_expected_error_ratio",
        ])
        for technology, calibration in calibrations.items():
            eligible = sum(calibration.n_bases.values())
            mismatches = sum(calibration.n_errors.values())
            matches = eligible - mismatches
            expected = sum(
                count * 10 ** (-quality / 10)
                for quality, count in calibration.n_bases.items()
            )
            match_rate = matches / eligible if eligible else None
            mismatch_rate = mismatches / eligible if eligible else None
            expected_rate = expected / eligible if eligible else None
            observed_expected = (
                mismatch_rate / expected_rate
                if mismatch_rate is not None and expected_rate else None
            )
            ppm = mismatch_rate * 1_000_000 if mismatch_rate is not None else None
            row = [technology, eligible, matches, mismatches, match_rate,
                   mismatch_rate, ppm, expected_rate, observed_expected]
            writer.writerow(row)
            if ppm is not None:
                rows.append((technology, ppm))

    fig, ax = plt.subplots()
    ax.bar([row[0] for row in rows], [row[1] for row in rows], color="teal")
    ax.set(xlabel="technology", ylabel="reference mismatches per 1,000,000 eligible bases",
           title="Reference mismatch rate by technology")
    fig.tight_layout()
    fig.savefig(png_path)
    plt.close(fig)
    return csv_path, png_path

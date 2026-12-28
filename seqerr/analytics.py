"""Aggregated, per-base error breakdowns and their plots."""
from __future__ import annotations

import csv
import math
from pathlib import Path

import numpy as np


MAX_CYCLE = 1024
BASES = "ACGT"
CONTEXTS = [a + b for a in BASES for b in BASES]


def new_analytics() -> dict[str, np.ndarray]:
    return {
        "cycle_bases": np.zeros((2, MAX_CYCLE), dtype=np.int64),
        "cycle_errors": np.zeros((2, MAX_CYCLE), dtype=np.int64),
        "cycle_quality": np.zeros((2, MAX_CYCLE), dtype=np.int64),
        "reference_bases": np.zeros(4, dtype=np.int64),
        "substitution_errors": np.zeros(16, dtype=np.int64),
        "context_bases": np.zeros(16, dtype=np.int64),
        "context_errors": np.zeros(16, dtype=np.int64),
    }


def merge_analytics(target: dict[str, np.ndarray], source: dict[str, np.ndarray]) -> None:
    for key in target:
        target[key] += source[key]


def _pyplot():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    return plt


def _empirical_q(errors: int, bases: int) -> float:
    return -10 * math.log10((errors + 1) / (bases + 2))


def _write_declared_plot(calibration, out_dir: Path) -> None:
    rows = calibration.rows()
    csv_path = out_dir / "declared_vs_empirical_q.csv"
    with open(csv_path, "w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["technology", "declared_q", "empirical_q", "delta_q",
                         "n_bases", "n_errors", "error_rate",
                         "wilson_95_low", "wilson_95_high"])
        for q, nb, ne, rate, empirical, delta, low, high in rows:
            writer.writerow([calibration.technology, q, empirical, delta, nb, ne,
                             rate, low, high])
    plt = _pyplot()
    fig, ax = plt.subplots()
    qs = [row[0] for row in rows]
    empirical = [row[4] for row in rows]
    if qs:
        lo = min(min(qs), min(empirical)) - 1
        hi = max(max(qs), max(empirical)) + 1
    else:
        lo, hi = 0, 40
    ax.plot(qs, empirical, marker="o", label=calibration.technology)
    ax.plot([lo, hi], [lo, hi], "--", color="gray", label="y = x")
    ax.set(xlabel="declared base quality (Q)", ylabel="smoothed empirical Q",
           title="Declared vs empirical base quality")
    ax.legend()
    fig.tight_layout()
    fig.savefig(out_dir / "declared_vs_empirical_q.png")
    plt.close(fig)


def _write_delta_q(calibration, out_dir: Path) -> None:
    rows = calibration.rows()
    with open(out_dir / "delta_q.csv", "w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["technology", "declared_q", "delta_q", "n_bases", "n_errors"])
        for q, nb, ne, _, _, delta, _, _ in rows:
            writer.writerow([calibration.technology, q, delta, nb, ne])
    plt = _pyplot()
    fig, ax = plt.subplots()
    qs = [row[0] for row in rows]
    deltas = [row[5] for row in rows]
    bases = [row[1] for row in rows]
    ax.bar(qs, deltas, color="steelblue", alpha=0.8, label="delta Q")
    ax.axhline(0, color="black", linewidth=0.8)
    ax.set(xlabel="declared base quality (Q)", ylabel="delta Q",
           title="Quality calibration residual by declared Q")
    twin = ax.twinx()
    twin.plot(qs, bases, color="darkorange", marker=".", label="base count")
    twin.set_ylabel("eligible bases")
    fig.tight_layout()
    fig.savefig(out_dir / "delta_q.png")
    plt.close(fig)


def _write_cycle(analytics, calibration, out_dir: Path, read_index: int) -> None:
    name = "R1" if read_index == 0 else "R2"
    path = out_dir / f"cycle_{name.lower()}.csv"
    rows = []
    with open(path, "w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["technology", "read", "cycle", "n_bases", "n_errors",
                         "error_rate", "declared_q", "empirical_q", "delta_q"])
        for cycle in np.flatnonzero(analytics["cycle_bases"][read_index]):
            nb = int(analytics["cycle_bases"][read_index, cycle])
            ne = int(analytics["cycle_errors"][read_index, cycle])
            declared = analytics["cycle_quality"][read_index, cycle] / nb
            empirical = _empirical_q(ne, nb)
            delta = empirical - declared
            rate = ne / nb
            row = [calibration.technology, name, int(cycle), nb, ne, rate,
                   declared, empirical, delta]
            writer.writerow(row)
            rows.append(row)

    plt = _pyplot()
    fig, ax = plt.subplots()
    cycles = [r[2] for r in rows]
    rates = [r[5] for r in rows]
    deltas = [r[8] for r in rows]
    ax.plot(cycles, rates, color="firebrick", label="error rate")
    ax.set(xlabel="sequencing cycle", ylabel="error rate",
           title=f"{name}: error rate and delta Q by cycle")
    twin = ax.twinx()
    twin.plot(cycles, deltas, color="navy", label="delta Q")
    twin.axhline(0, color="gray", linewidth=0.8)
    twin.set_ylabel("delta Q")
    fig.tight_layout()
    fig.savefig(out_dir / f"cycle_{name.lower()}.png")
    plt.close(fig)


def _write_substitutions(analytics, calibration, out_dir: Path) -> None:
    path = out_dir / "substitution.csv"
    rows = []
    with open(path, "w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["technology", "substitution", "n_reference_bases",
                         "n_errors", "error_rate"])
        for ref_index, ref in enumerate(BASES):
            denominator = int(analytics["reference_bases"][ref_index])
            for alt_index, alt in enumerate(BASES):
                if alt_index == ref_index:
                    continue
                errors = int(analytics["substitution_errors"][ref_index * 4 + alt_index])
                rate = errors / denominator if denominator else 0.0
                row = [calibration.technology, f"{ref}>{alt}", denominator,
                       errors, rate]
                writer.writerow(row)
                rows.append(row)
    plt = _pyplot()
    fig, ax = plt.subplots()
    ax.bar([r[1] for r in rows], [r[4] for r in rows], color="teal")
    ax.set(xlabel="substitution (sequencing orientation)", ylabel="error rate",
           title="Error rate by substitution type")
    fig.tight_layout()
    fig.savefig(out_dir / "substitution.png")
    plt.close(fig)


def _write_context(analytics, calibration, out_dir: Path) -> None:
    rows = []
    with open(out_dir / "context_2mer.csv", "w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["technology", "preceding_reference_bases", "n_bases",
                         "n_errors", "error_rate"])
        for index, context in enumerate(CONTEXTS):
            nb = int(analytics["context_bases"][index])
            ne = int(analytics["context_errors"][index])
            if not nb:
                continue
            row = [calibration.technology, context, nb, ne, ne / nb]
            writer.writerow(row)
            rows.append(row)
    plt = _pyplot()
    fig, ax = plt.subplots()
    ax.bar([r[1] for r in rows], [r[4] for r in rows], color="darkcyan")
    ax.set(xlabel="two preceding reference bases (sequencing orientation)",
           ylabel="error rate", title="Error rate by preceding 2-base context")
    fig.tight_layout()
    fig.savefig(out_dir / "context_2mer.png")
    plt.close(fig)


def write_analytics(analytics, calibration, out_dir: str | Path,
                    include_context: bool) -> None:
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    _write_declared_plot(calibration, out_dir)
    _write_delta_q(calibration, out_dir)
    _write_cycle(analytics, calibration, out_dir, 0)
    _write_cycle(analytics, calibration, out_dir, 1)
    _write_substitutions(analytics, calibration, out_dir)
    if include_context:
        _write_context(analytics, calibration, out_dir)

"""Generate a hopping-ratio sweep with numerical physics checks."""

import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from .model import analyze


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cells", type=int, default=16)
    parser.add_argument("--output", type=Path, default=Path("results"))
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    ratios = np.linspace(0.2, 1.8, 65)
    diagnostics = [analyze(args.cells, float(ratio), 1.0)
                   for ratio in ratios]
    rows = []
    for ratio, d in zip(ratios, diagnostics):
        rows.append({"intracell_over_intercell": float(ratio),
                     "winding": "undefined" if d.winding is None else d.winding,
                     "bulk_gap": d.bulk_gap,
                     "near_zero_abs_energy": d.near_zero_abs_energy,
                     "near_zero_boundary_weight": d.near_zero_boundary_weight,
                     "chiral_residual": d.chiral_residual,
                     "spectral_symmetry_residual": d.spectral_symmetry_residual})
    with (args.output / "sweep.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    fig, axes = plt.subplots(2, 1, figsize=(7, 7), sharex=True)
    for ratio, d in zip(ratios, diagnostics):
        axes[0].plot(np.full_like(d.eigenvalues, ratio), d.eigenvalues,
                     ".", color="0.55", markersize=2)
        near = np.argsort(np.abs(d.eigenvalues))[:2]
        axes[0].plot(np.full(2, ratio), d.eigenvalues[near],
                     ".", color="crimson", markersize=4)
    axes[0].set_ylabel("open-chain eigenenergy (w = 1)")
    axes[0].set_title(f"SSH one-particle spectrum, {args.cells} unit cells")
    axes[1].plot(ratios, [d.near_zero_boundary_weight for d in diagnostics],
                 color="navy")
    axes[1].set_ylabel("central-pair boundary weight")
    axes[1].set_xlabel("intracell / intercell hopping (v / w)")
    axes[1].set_ylim(0, 1.05)
    for ax in axes:
        ax.axvline(1.0, linestyle="--", color="black", linewidth=1)
    fig.tight_layout()
    fig.savefig(args.output / "spectrum_and_edges.png", dpi=170)
    plt.close(fig)

    topological = analyze(args.cells, 0.6, 1.0)
    trivial = analyze(args.cells, 1.4, 1.0)
    summary = {
        "method": "classical dense exact diagonalization; no VQE or quantum hardware",
        "cells": args.cells,
        "topological_v_over_w_0_6": {
            "winding": topological.winding,
            "near_zero_abs_energy": topological.near_zero_abs_energy,
            "boundary_weight": topological.near_zero_boundary_weight},
        "trivial_v_over_w_1_4": {
            "winding": trivial.winding,
            "near_zero_abs_energy": trivial.near_zero_abs_energy,
            "boundary_weight": trivial.near_zero_boundary_weight},
        "maximum_chiral_residual": max(d.chiral_residual for d in diagnostics),
        "maximum_spectral_symmetry_residual": max(
            d.spectral_symmetry_residual for d in diagnostics),
    }
    (args.output / "summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()

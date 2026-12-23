"""Finite-chain and bulk diagnostics for a nearest-neighbor SSH model."""

from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray


@dataclass(frozen=True)
class Diagnostics:
    eigenvalues: NDArray[np.float64]
    winding: int | None
    bulk_gap: float
    near_zero_abs_energy: float
    near_zero_boundary_weight: float
    chiral_residual: float
    spectral_symmetry_residual: float


def hamiltonian(cells: int, intracell: float, intercell: float) -> NDArray[np.float64]:
    """Open-chain one-particle hopping matrix, ordered A1,B1,A2,B2,..."""
    if cells < 2:
        raise ValueError("cells must be at least 2")
    if not np.isfinite([intracell, intercell]).all():
        raise ValueError("hopping amplitudes must be finite")
    n = 2 * cells
    bonds = np.where(np.arange(n - 1) % 2 == 0, intracell, intercell)
    h = np.zeros((n, n), dtype=float)
    indices = np.arange(n - 1)
    h[indices, indices + 1] = bonds
    h[indices + 1, indices] = bonds
    return h


def winding_number(intracell: float, intercell: float, samples: int = 2049) -> int:
    """Winding of q(k)=v+w exp(ik); undefined when the bulk gap closes."""
    if samples < 17:
        raise ValueError("samples must be at least 17")
    if np.isclose(abs(intracell), abs(intercell), rtol=0, atol=1e-12):
        raise ValueError("winding is undefined at the gap closing")
    k = np.linspace(0.0, 2.0 * np.pi, samples)
    q = intracell + intercell * np.exp(1j * k)
    phase = np.unwrap(np.angle(q))
    return int(np.rint((phase[-1] - phase[0]) / (2.0 * np.pi)))


def analyze(cells: int, intracell: float, intercell: float) -> Diagnostics:
    h = hamiltonian(cells, intracell, intercell)
    values, vectors = np.linalg.eigh(h)
    gamma = np.diag(np.where(np.arange(2 * cells) % 2 == 0, 1.0, -1.0))
    center = np.argsort(np.abs(values))[:2]
    edge_sites = min(4, cells)
    boundary = np.r_[0:edge_sites, 2 * cells - edge_sites:2 * cells]
    weight = float(np.mean(np.sum(np.abs(vectors[boundary][:, center])**2,
                                  axis=0)))
    try:
        winding = winding_number(intracell, intercell)
    except ValueError:
        winding = None
    return Diagnostics(
        eigenvalues=values,
        winding=winding,
        bulk_gap=float(2 * abs(abs(intracell) - abs(intercell))),
        near_zero_abs_energy=float(np.mean(np.abs(values[center]))),
        near_zero_boundary_weight=weight,
        chiral_residual=float(np.linalg.norm(h @ gamma + gamma @ h)),
        spectral_symmetry_residual=float(np.max(np.abs(values + values[::-1]))),
    )

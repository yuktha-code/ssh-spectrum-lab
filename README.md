# SSH Spectrum Lab

An original, **new portfolio demonstration** of classical numerical checks
on the one-dimensional Su–Schrieffer–Heeger (SSH) tight-binding model. It
constructs an open-chain hopping matrix, diagonalizes it, calculates the bulk
winding number, and checks edge localization and chiral symmetry. This is
**classical exact diagonalization**, not a Variational Quantum Eigensolver,
quantum hardware run, or a materials-property prediction. Developed with
coding-agent assistance; the documented checks were run before publication.

## Question

As the intracell/intercell hopping ratio changes, do the finite-chain spectrum
and boundary eigenstates behave consistently with the bulk topological phase?

The SSH model and winding/edge-state relationship are described in these
[lecture notes](https://theorie.physik.uni-konstanz.de/burkard/sites/default/files/ts15/Asbot-LectureNotes-1509.02295v1.pdf).
The user's supplied [SSH preprint](https://preprints.opticaopen.org/articles/preprint/Variational_Quantum_Eigensolver_Simulation_of_a_1D_Topological_Insulator_Ansatz_Benchmarking_and_Spectral_Targeting_on_the_SSH_Chain/33005459)
motivated a separate, independently written validation exercise. This
repository does not claim authorship of that preprint or reuse its code.

## Method

For `N` unit cells, the `2N × 2N` open-chain Hamiltonian has alternating
nearest-neighbor hopping `v, w, v, w, ...`. Dense Hermitian diagonalization
returns the one-particle spectrum and eigenvectors. The bulk off-diagonal
element `q(k) = v + w exp(ik)` traces a loop; its phase winding is 1 for
`|w| > |v|` and 0 for `|w| < |v|`. It is undefined at the gap closing
`|v| = |w|`.

The two eigenvectors closest to zero are checked for boundary weight in the
first and last two unit cells. The program also computes `||HΓ + ΓH||` for
the alternating-sublattice chiral operator `Γ`, and checks eigenvalue pairing
around zero.

## Run

```bash
python -m pip install -e .
python -m unittest discover -s tests -v
ssh-spectrum --cells 16 --output results
```

Outputs are `sweep.csv`, `spectrum_and_edges.png`, and `summary.json`.
No external dataset or quantum account is needed.

![Open-chain SSH spectrum and boundary weights](results/spectrum_and_edges.png)

For the included 16-cell example, `v/w = 0.6` gives winding **1** and a
central-pair boundary weight of **0.870**; `v/w = 1.4` gives winding **0** and
boundary weight **0.085**. Maximum spectral-pairing residual across the sweep
is **2.2 × 10⁻¹⁵**. These are one-particle model results, not measurements.

## Validation and interpretation

- At `v = 0`, the open chain has two exact zero-energy end sites and
  `N−1` dimers with energies `±w`.
- Chiral symmetry implies a spectrum symmetric about zero.
- For `v/w = 0.6`, the central pair is close to zero and concentrated at
  the boundaries; for `v/w = 1.4` it is not similarly localized.
- The finite-chain near-zero splitting is size dependent. The bulk invariant
  is not defined at the transition, even though the finite matrix still has
  well-defined eigenvalues.

This exercise demonstrates Python numerical modeling and independent physical
checks. It does not demonstrate atomistic simulation, electronic-structure
calculations, VQE implementation, or astronomical modeling.

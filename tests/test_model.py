import unittest

import numpy as np

from ssh_spectrum import analyze, hamiltonian, winding_number


class SSHTests(unittest.TestCase):
    def test_fully_dimerized_open_chain(self):
        values = np.linalg.eigvalsh(hamiltonian(8, 0.0, 1.0))
        np.testing.assert_allclose(values, [-1] * 7 + [0, 0] + [1] * 7,
                                   atol=1e-12)

    def test_winding_and_gap_closing(self):
        self.assertEqual(winding_number(0.6, 1.0), 1)
        self.assertEqual(winding_number(1.4, 1.0), 0)
        with self.assertRaises(ValueError):
            winding_number(1.0, 1.0)

    def test_chiral_symmetry_and_edge_localization(self):
        topological = analyze(16, 0.6, 1.0)
        trivial = analyze(16, 1.4, 1.0)
        self.assertLess(topological.chiral_residual, 1e-12)
        self.assertLess(topological.spectral_symmetry_residual, 1e-12)
        self.assertLess(topological.near_zero_abs_energy, 0.001)
        self.assertGreater(topological.near_zero_boundary_weight, 0.8)
        self.assertLess(trivial.near_zero_boundary_weight, 0.5)


if __name__ == "__main__":
    unittest.main()

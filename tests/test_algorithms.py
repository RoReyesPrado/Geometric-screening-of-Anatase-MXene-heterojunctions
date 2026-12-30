"""Independent checks against direct vector residuals and singular stretches."""

import runpy
import unittest
from pathlib import Path

import numpy as np

from lattice_metrics import A, B, CANONICAL, principal_strains, candidate, mismatch, optimum, pairs

scan = runpy.run_path(str(Path(__file__).resolve().parents[1] / "rot_exp-sy.py"))["scan"]


class Algorithms(unittest.TestCase):
    def test_continuous_solution(self):
        angle, ratio, floor = optimum()
        self.assertAlmostEqual(np.degrees(angle), 45)
        self.assertAlmostEqual(ratio, 3.057 / (3.784 * np.cos(np.pi / 12)))
        self.assertAlmostEqual(floor, 100 * np.sin(np.pi / 12))
        self.assertAlmostEqual(mismatch(angle, 1), 30.326107277745)

    def test_direct_scan_and_singular_stretches(self):
        # Encode planar vectors as complex numbers, independent of matrix rotation.
        a = 3.784 * np.array([1, 1j])
        b = 3.057 * np.exp(1j * np.array([-np.pi / 3, np.pi / 3]))
        angles = np.arange(-1800, 1800) / 10
        rotated = np.exp(1j * np.radians(angles[:, None])) * b
        rows = scan()
        self.assertEqual(len(rows), 100)
        for row in rows:
            n, m = row["n"], row["m"]
            residual = np.linalg.norm(n*a - m*rotated, axis=1)
            idx = residual.argmin()
            self.assertAlmostEqual(row["theta_deg"], angles[idx])
            self.assertAlmostEqual(row["mismatch_pct"], 100 * residual[idx] / np.linalg.norm(n*a))
            cell = m * np.vstack((rotated[idx].real, rotated[idx].imag))
            stretches = np.linalg.svd(n * A @ np.linalg.inv(cell), compute_uv=False)
            np.testing.assert_allclose([row["strain_min_pct"], row["strain_max_pct"]],
                                       50 * (stretches[::-1]**2 - 1), atol=1e-10, rtol=1e-12)

    def test_coarse_grid(self):
        row = scan(1, 8)[0]
        self.assertAlmostEqual(row["grid_theta_deg"], 44)
        self.assertGreater(row["grid_mismatch_pct"], row["mismatch_pct"])
        self.assertAlmostEqual(row["grid_mismatch_pct"], mismatch(np.radians(44), 1))

    def test_distinct_objectives(self):
        for rows, expected in [(pairs(10, 0), (7, 6)), (scan(), (5, 6))]:
            for key, pair in [("mismatch_pct", expected), ("max_abs_strain_pct", (7, 10))]:
                best = min(rows, key=lambda r: r[key])
                self.assertEqual((best["n"], best["m"]), pair)
        self.assertEqual(candidate(5, 6, 0)["atoms"], 480)

    def test_equivalent_ratios_and_rotation(self):
        small = candidate(1, 2, 0)
        large = candidate(3, 6, 0)
        self.assertEqual(small["mismatch_pct"], large["mismatch_pct"])
        self.assertEqual(large["atoms"], 9 * small["atoms"])
        self.assertAlmostEqual(candidate(1, 2, 1)["strain_min_pct"], small["strain_min_pct"])

    def test_principal_strains_over_rotation_grid(self):
        angles = np.radians(np.linspace(-180, 180, 3601))
        rows = [candidate(1, 1, angle) for angle in angles]
        for key in ("strain_min_pct", "strain_max_pct"):
            values = [r[key] for r in rows]
            np.testing.assert_allclose(values, values[0], rtol=0, atol=1e-10)
        self.assertGreater(np.ptp([r["mismatch_pct"] for r in rows]), 100)

    def test_invalid_inputs(self):
        for bad in (True, 0, -1, 1.2):
            with self.assertRaises(ValueError):
                candidate(bad, 1, 0)
        for bad in (0, -1, np.nan, np.inf):
            with self.assertRaises(ValueError):
                scan(1, bad)
            with self.assertRaises(ValueError):
                mismatch(0, bad)

    def test_basis_conventions(self):
        angle = optimum(CANONICAL)[0]
        self.assertAlmostEqual(np.degrees(angle), -15)
        self.assertAlmostEqual(mismatch(angle, 1, CANONICAL), mismatch(np.pi / 4, 1))
        self.assertAlmostEqual(candidate(7, 6, 0)["mismatch_pct"], 73.0467648683)
        self.assertAlmostEqual(candidate(6, 7, 0, CANONICAL)["mismatch_pct"], 35.99690383)

    def test_known_strains(self):
        np.testing.assert_allclose(principal_strains(A, A), 0., atol=1e-12)
        np.testing.assert_allclose(principal_strains(np.diag([0.9, 1.1]), np.eye(2)),
                                   [-9.5, 10.5])

    def test_surface(self):
        angles = np.array([0., 0.5, -1.])
        ratios = np.array([[1.], [2.]])
        surface = mismatch(angles, ratios)
        self.assertEqual(surface.shape, (2, 3))
        self.assertAlmostEqual(surface[0, 0], 100 * np.linalg.norm(A-B) / np.linalg.norm(A))


if __name__ == "__main__":
    unittest.main()

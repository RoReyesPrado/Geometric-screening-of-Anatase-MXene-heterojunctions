"""Regression tests for determinant grids, limits and figure generation."""

import io
from itertools import product
import runpy
import unittest
from contextlib import redirect_stdout
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from figures import CAP, CMAP, COLOR_LIMIT, rotation_plot, expansion_plot, joint_plot, matrix_plot
from lattice_metrics import A, B, candidate, mismatch, optimum, pairs, principal_strains, rotation
from rot_exp_2x2 import column_hnf, integer_matrices, scan


class MatrixScreening(unittest.TestCase):
    def test_determinants_and_sublattices(self):
        matrices = list(integer_matrices(2, 8))
        self.assertEqual(len(matrices), 248)
        for matrix, d in matrices:
            self.assertAlmostEqual(np.linalg.det(A @ matrix) / np.linalg.det(A), d)
            self.assertEqual(column_hnf(matrix), column_hnf(matrix @ [[1, 2], [0, 1]]))

    def test_independent_small_grid(self):
        maps = scan(1, 2)[0]
        reference = np.full_like(maps, np.inf)
        matrices = list(integer_matrices(1, 2))
        for m, dm in matrices:
            for n, dn in matrices:
                x, y = A @ m, B @ n
                u, _, vt = np.linalg.svd(x @ y.T)
                aligned = u @ vt @ y
                self.assertAlmostEqual(np.linalg.det(u @ vt), 1.)
                s = np.linalg.svd(x @ np.linalg.inv(y), compute_uv=False)
                peak = max(abs(50 * (s**2 - 1)))
                np.testing.assert_allclose(principal_strains(x, aligned),
                                           principal_strains(x, y), atol=1e-9)
                values = [100 * np.linalg.norm(x - b) / np.linalg.norm(x)
                          for b in (y, aligned)] + [peak]
                cell = reference[:, dm - 1, dn - 1]
                cell[:] = np.minimum(cell, values)
        np.testing.assert_allclose(maps, reference, atol=1e-9)

    def test_full_grid_by_svd(self):
        matrices = np.array(list(product(range(-2, 3), repeat=4))).reshape(-1, 2, 2)
        det = np.rint(np.linalg.det(matrices)).astype(int)
        keep = (det > 0) & (det <= 8)
        matrices, det = matrices[keep], det[keep]
        target = 3.784 * matrices[:, None]
        parent = 3.057 * np.array([[.5, .5], [-np.sqrt(3)/2, np.sqrt(3)/2]])
        source = parent @ matrices[None, :]
        u, _, vt = np.linalg.svd(target @ source.swapaxes(-1, -2))
        rotations = u @ vt
        np.testing.assert_allclose(np.linalg.det(rotations), 1., rtol=0, atol=1e-12)
        aligned = rotations @ source

        def residual(y):
            axes = (-1, -2)
            return 100 * np.sqrt(np.sum((target-y)**2, axis=axes) / np.sum(target**2, axis=axes))

        def peak(y):
            ft = np.linalg.solve(y.swapaxes(-1, -2), target.swapaxes(-1, -2))
            stretches = np.linalg.svd(ft, compute_uv=False)
            return np.max(abs(50 * (stretches**2 - 1)), axis=-1)

        strain = peak(source)
        np.testing.assert_allclose(strain, peak(aligned), rtol=0, atol=1e-9)
        direct = np.array([residual(source), residual(aligned), strain])
        reference = np.full((3, 8, 8), np.nan)
        for i, j in product(set(det), repeat=2):
            block = direct[:, det == i][:, :, det == j]
            reference[:, i-1, j-1] = block.min(axis=(1, 2))
        np.testing.assert_allclose(scan()[0], reference, rtol=0, atol=1e-9, equal_nan=True)

    def test_default_grid(self):
        maps, winners, count, unique = scan()
        self.assertEqual((count**2, unique**2), (61504, 324))
        self.assertTrue(np.isnan(maps[:, 6, :]).all())
        self.assertTrue(np.isnan(maps[:, :, 6]).all())
        self.assertTrue(np.all(maps[1][np.isfinite(maps[1])] <= maps[0][np.isfinite(maps[0])] + 1e-9))
        self.assertEqual(winners[1]["atoms"], 61)
        self.assertEqual(winners[1]["det"], (3, 5))
        np.testing.assert_allclose(np.nanmin(maps, axis=(1, 2)),
                                   [20.01870, 3.80664, 5.15868], atol=1e-5)
        for row in winners:
            x = A @ row["M"]
            y = rotation(np.radians(row["theta"])) @ B @ row["N"]
            np.testing.assert_allclose(principal_strains(x, y), row["strains"], atol=1e-9)

    def test_display_cap(self):
        self.assertEqual(CAP, 105)
        rows = pairs(10, 0)
        maps = scan()[0]
        before = maps.copy()
        for fig in (expansion_plot(rows, 10), joint_plot(pairs(10, optimum()[0]), 10, B),
                    matrix_plot(maps)):
            fig.canvas.draw()
            for ax in fig.axes:
                if ax.name == "3d":
                    self.assertEqual(ax.get_zlim()[1], CAP)
                for image in ax.images:
                    self.assertEqual(image.get_clim(), (0, COLOR_LIMIT))
            plt.close(fig)
        np.testing.assert_equal(maps, before)
        self.assertGreater(max(r["max_abs_strain_pct"] for r in rows), CAP)

    def test_rotation_and_palette(self):
        self.assertEqual(CMAP.name, "RdYlBu_r")
        self.assertEqual(COLOR_LIMIT, 100.)
        angles = np.linspace(-180., 180., 3601)
        values = mismatch(np.radians(angles), 1.)
        for paper in (False, True):
            fig = rotation_plot(angles, values, candidate(1, 1, np.pi/4), paper=paper)
            self.assertEqual(len(fig.axes), 1 if paper else 2)
            self.assertGreater(fig.axes[0].get_ylim()[1], values.max())
            plt.close(fig)

    def test_notebook_entry_points(self):
        for name in ["rotation", "expansion_sy", "rot_exp-sy", "rot_exp_2x2"]:
            with redirect_stdout(io.StringIO()) as output:
                entry = runpy.run_path(str(Path(__file__).resolve().parents[1] / (name + ".py")))
                entry["main"](["--no-plot"])
            self.assertIn("atoms", output.getvalue())


if __name__ == "__main__":
    unittest.main()

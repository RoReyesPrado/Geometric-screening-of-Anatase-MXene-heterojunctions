"""Bounded, ordered integer basis search for TiO2 and Ti3C2."""

import argparse
from itertools import product

import numpy as np

from lattice_metrics import A, B


def extended_gcd(a: int, b: int) -> tuple[int, int, int]:
    """Return positive g and integers u,v such that u*a + v*b = g."""
    old_r, r = a, b
    old_s, s = 1, 0
    old_t, t = 0, 1
    while r:
        quotient = old_r // r
        old_r, r = r, old_r - quotient * r
        old_s, s = s, old_s - quotient * s
        old_t, t = t, old_t - quotient * t
    if old_r < 0:
        old_r, old_s, old_t = -old_r, -old_s, -old_t
    return old_r, old_s, old_t


def column_hnf(matrix: np.ndarray) -> tuple[int, int, int]:
    """Canonical 2D column-HNF key (h11, h12, h22) for a sublattice.

    The represented HNF matrix is [[h11, h12], [0, h22]], with
    h11,h22 > 0 and 0 <= h12 < h11. This groups integer bases that
    generate the same sublattice without conflating distinct sublattices.
    """
    a, b = (int(x) for x in matrix[0, :])
    c, d = (int(x) for x in matrix[1, :])
    det = a * d - b * c
    if det <= 0:
        raise ValueError("Column HNF requires a positive determinant")
    h22, u, v = extended_gcd(c, d)
    if h22 == 0:
        raise ValueError("Singular integer matrix")
    h11 = det // h22
    x_at_h22 = a * u + b * v
    h12 = x_at_h22 % h11
    return h11, h12, h22


def integer_matrices(max_index: int, max_det: int):
    """Yield positive-determinant integer 2x2 matrices within both bounds."""
    values = range(-max_index, max_index + 1)
    for entries in product(values, repeat=4):
        matrix = np.asarray(entries, dtype=int).reshape(2, 2)
        det = int(matrix[0, 0] * matrix[1, 1] - matrix[0, 1] * matrix[1, 0])
        if 1 <= det <= max_det:
            yield matrix, det


def scan(max_index=2, max_det=8):
    """Minimize each metric independently within every determinant pair."""
    if any(type(k) is not int or k < 1 for k in (max_index, max_det)):
        raise ValueError("Bounds must be positive integers")
    matrices, det = zip(*integer_matrices(max_index, max_det))
    matrices, det = np.stack(matrices), np.array(det)
    keys = {column_hnf(m) for m in matrices}
    source = B @ matrices
    inverse = np.linalg.inv(source)
    size = min(max_det, 2 * max_index**2)
    maps = np.full((3, size, size), np.inf)
    winners = [None] * 3
    for m, dm in zip(matrices, det):
        target = A @ m
        norm = np.linalg.norm(target)
        p = np.sum(source * target, axis=(1, 2))
        q = source[:, 0] @ target[1] - source[:, 1] @ target[0]
        angles = np.arctan2(q, p)
        c, s = np.cos(angles), np.sin(angles)
        rotations = np.stack((c, -s, s, c), axis=1).reshape(-1, 2, 2)
        aligned = rotations @ source
        fixed = 100 * np.linalg.norm(target - source, axis=(1, 2)) / norm
        optimal = 100 * np.linalg.norm(target - aligned, axis=(1, 2)) / norm
        f = target @ inverse
        green = (f.transpose(0, 2, 1) @ f - np.eye(2)) / 2
        strains = 100 * np.linalg.eigvalsh(green)
        peak = np.max(abs(strains), axis=1)
        for k, values in enumerate((fixed, optimal, peak)):
            np.minimum.at(maps[k, dm - 1], det - 1, values)
            for j in np.flatnonzero(values <= values.min() + 1e-10):
                atoms = int(12 * dm + 5 * det[j])
                rank = (round(float(values[j]), 9), atoms, abs(float(angles[j])))
                if winners[k] is None or rank < winners[k]["rank"]:
                    winners[k] = dict(rank=rank, M=m, N=matrices[j], det=(int(dm), int(det[j])),
                                      theta=float(np.degrees(angles[j])), atoms=atoms,
                                      fixed=float(fixed[j]), optimal=float(optimal[j]),
                                      strains=strains[j], peak=float(peak[j]))
    maps[~np.isfinite(maps)] = np.nan
    return maps, winners, len(matrices), len(keys)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-index", type=int, default=2)
    parser.add_argument("--max-det", type=int, default=8)
    parser.add_argument("--no-plot", action="store_true")
    parser.add_argument("--save", metavar="PATH", help="Save a new PNG, PDF or SVG")
    args = parser.parse_args(argv)
    maps, winners, count, unique = scan(args.max_index, args.max_det)
    print(f"|entry| <= {args.max_index}, 1 <= determinant <= {args.max_det}")
    print(f"{count**2:,} ordered pairs, {unique**2:,} sublattice pairs (column HNF)")
    for label, row in zip(("Zero-angle mismatch", "Optimal mismatch", "Peak strain"), winners):
        e1, e2 = row["strains"]
        print(f"\n{label} minimum | det(M,N) = {row['det']} | {row['atoms']} atoms")
        print(f"M = {row['M'].tolist()}   N = {row['N'].tolist()}")
        print(f"Mismatch: {row['fixed']:.5f}% at 0 deg, {row['optimal']:.5f}% "
              f"at {row['theta']:+.5f} deg")
        print(f"E1 = {e1:+.5f}%   E2 = {e2:+.5f}%   max |E| = {row['peak']:.5f}%")
    if not args.no_plot or args.save:
        from figures import matrix_plot, present

        present(matrix_plot(maps), args)
    return maps, winners


if __name__ == "__main__":
    main()

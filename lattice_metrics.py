"""Square/hexagonal screening. Columns are vectors in angstrom, angles in radians."""

import argparse

import numpy as np

A = 3.784 * np.eye(2)
CANONICAL = 3.057 * np.array([[1., -0.5], [0., np.sqrt(3) / 2]])


def rotation(theta):
    c, s = np.cos(theta), np.sin(theta)
    return np.array([[c, -s], [s, c]])


B = rotation(-np.pi / 3) @ CANONICAL


def mismatch(theta, rho, basis=B):
    """Frobenius mismatch (%) for broadcastable angles and rho = n/m."""
    theta, rho = np.broadcast_arrays(np.asarray(theta, float), np.asarray(rho, float))
    if not (np.isfinite(theta).all() and np.isfinite(rho).all() and (rho > 0).all()):
        raise ValueError("Require finite angles and finite positive n/m")
    rb = np.einsum("ij...,jk->...ik", rotation(theta), basis)
    return 100 * np.linalg.norm(A - rb / rho[..., None, None], axis=(-2, -1)) / np.linalg.norm(A)


def optimum(basis=B):
    """Maximize <A, R B> then minimize the squared residual over m/n > 0."""
    # Proper rotation, least-squares alignment: Kabsch (1976), doi:10.1107/S0567739476001873
    p = np.sum(A * basis)
    q = A[1] @ basis[0] - A[0] @ basis[1]
    overlap = np.hypot(p, q)
    if overlap == 0:
        raise ValueError("No unique optimum")
    theta = np.arctan2(q, p)
    rho = np.sum(basis * basis) / overlap
    return theta, rho, mismatch(theta, rho, basis)


def principal_strains(target, source):
    """Signed principal Green-Lagrange strains (%), Clayton (2025), Eq. 2.
    doi:10.1107/S2053273324011021
    """
    f = np.linalg.solve(source.T, target.T).T
    green = 0.5 * (f.T @ f - np.eye(2))
    return 100 * np.linalg.eigvalsh(green)


def candidate(n, m, theta, basis=B):
    """Deform rotated Ti3C2 onto fixed TiO2. Principal Green-Lagrange strains in %."""
    if any(isinstance(i, bool) or not isinstance(i, (int, np.integer)) or i < 1
           for i in (n, m)):
        raise ValueError("Expected positive integer multipliers")
    n, m = int(n), int(m)
    error = float(mismatch(theta, n / m, basis))
    strains = principal_strains(n * A, m * rotation(theta) @ basis)
    return dict(n=n, m=m, n_over_m=n / m, theta_deg=float(np.degrees(theta)),
                mismatch_pct=error, strain_min_pct=float(strains[0]),
                strain_max_pct=float(strains[1]), max_abs_strain_pct=float(max(abs(strains))),
                atoms=12 * n**2 + 5 * m**2)


def pairs(limit, theta, basis=B):
    if type(limit) is not int or limit < 1:
        raise ValueError("Expected a positive integer limit")
    return [candidate(n, m, theta, basis) for n in range(1, limit + 1)
            for m in range(1, limit + 1)]


def options(name, expansion=True):
    parser = argparse.ArgumentParser(description=name)
    if expansion:
        parser.add_argument("--limit", type=int, default=10)
    parser.add_argument("--basis", choices=("coordinates", "canonical"), default="coordinates")
    parser.add_argument("--no-plot", action="store_true")
    args = parser.parse_args()
    print(f"TiO2 3.784 A | Ti3C2 3.057 A | {args.basis} basis")
    return args, B if args.basis == "coordinates" else CANONICAL


def report(rows):
    choices = [("Mismatch", "mismatch_pct")]
    if len({row["n_over_m"] for row in rows}) > 1:
        choices.append(("Max |E|", "max_abs_strain_pct"))
    print("Minimize     n   m   deg   mismatch (%)    E1 (%)    E2 (%)  max |E| (%)  atoms")
    for label, key in choices:
        row = min(rows, key=lambda r: (r[key], r["atoms"], abs(r["theta_deg"])))
        print(f"{label:10} {row['n']:3} {row['m']:3} {row['theta_deg']:6.1f}"
              f" {row['mismatch_pct']:13.4f} {row['strain_min_pct']:+9.4f}"
              f" {row['strain_max_pct']:+9.4f} {row['max_abs_strain_pct']:12.4f}"
              f" {row['atoms']:6}")


def heatmaps(rows, limit):
    import matplotlib.pyplot as plt

    ticks = np.arange(0, limit, max(1, limit // 10))
    for key, title in (("mismatch_pct", "Relative Frobenius mismatch"),
                       ("max_abs_strain_pct", "Maximum absolute principal Green-Lagrange strain")):
        fig, ax = plt.subplots(figsize=(8, 6), layout="constrained")
        data = np.array([r[key] for r in rows]).reshape(limit, limit)
        strain = key == "max_abs_strain_pct"
        cmap = plt.get_cmap("viridis").copy()
        cmap.set_over("#962d38")
        image = ax.imshow(data, origin="lower", cmap=cmap, vmin=0,
                          vmax=100 if strain else data.max())
        fig.colorbar(image, ax=ax, label="%", extend="max" if strain else "neither")
        ax.set_xticks(ticks, labels=ticks + 1)
        ax.set_yticks(ticks, labels=ticks + 1)
        ax.set(xlabel="Ti3C2 multiplier m", ylabel="TiO2 multiplier n", title=title)
        if limit <= 10:
            for (i, j), value in np.ndenumerate(data):
                over = strain and value > 100
                color = "white" if over or image.norm(value) < 0.5 else "black"
                ax.text(j, i, ">100" if over else f"{value:.2f}", ha="center",
                        va="center", fontsize=7, color=color)
        best = min(rows, key=lambda r: (r[key], r["atoms"]))
        ax.scatter(best["m"] - 1, best["n"] - 1, s=950, marker="s",
                   facecolors="none", edgecolors="orange", linewidths=1.8)

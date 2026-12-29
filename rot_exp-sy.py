"""Joint rotation and isotropic expansion of square and hexagonal cells."""

import numpy as np

from lattice_metrics import A, B, heatmaps, mismatch, options, optimum, pairs, report


def scan(limit=10, step_deg=0.5, basis=B):
    if not np.isfinite(step_deg) or step_deg <= 0:
        raise ValueError("Expected a finite positive angular step")
    rows = pairs(limit, optimum(basis)[0], basis)
    angles = -180 + step_deg * np.arange(int(360 / step_deg) + 1)
    grid = np.radians(angles)
    for row in rows:
        errors = mismatch(grid, row["n_over_m"], basis)
        index = errors.argmin()
        row.update(grid_theta_deg=float(angles[index]), grid_mismatch_pct=float(errors[index]))
    return rows


def main():
    args, basis = options(__doc__)
    theta, rho, floor = optimum(basis)
    scale = np.linalg.norm(basis[:, 0]) / np.linalg.norm(A[:, 0])
    print(f"Continuous bound {floor:.6f}% at {np.degrees(theta):.2f} deg, "
          f"r = {scale/rho:.6f}, n/m = {rho:.6f}")
    rows = scan(args.limit, basis=basis)
    grid = min(rows, key=lambda r: (r["grid_mismatch_pct"], r["atoms"]))
    print(f"Grid minimum {grid['grid_mismatch_pct']:.6f}% at {grid['grid_theta_deg']:.1f} deg"
          f" (step 0.5 deg, 1 <= n,m <= {args.limit})")
    report(rows)
    if args.no_plot:
        return
    import matplotlib.pyplot as plt

    angles = np.linspace(-180, 180, 721)
    ratios = np.linspace(0.5, 1.6, 221)
    errors = mismatch(np.radians(angles), scale / ratios[:, None], basis)
    fig, ax = plt.subplots(figsize=(8, 5), layout="constrained")
    image = ax.contourf(angles, ratios, errors, levels=40, cmap="viridis")
    for key, marker, label in (("mismatch_pct", "o", "Minimum mismatch"),
                               ("max_abs_strain_pct", "x", "Minimum peak strain")):
        best = min(rows, key=lambda r: (r[key], r["atoms"]))
        ax.scatter(best["theta_deg"], scale / best["n_over_m"], marker=marker,
                   color="white", label=label)
    ax.set(xlabel="Rotation (deg)", ylabel="Length ratio r = m a2 / (n a1)")
    ax.legend(facecolor="black", labelcolor="white")
    fig.colorbar(image, ax=ax, label="Relative Frobenius mismatch (%)")
    heatmaps(rows, args.limit)
    plt.show()


if __name__ == "__main__":
    main()

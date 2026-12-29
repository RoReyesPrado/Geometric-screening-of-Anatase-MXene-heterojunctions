"""Joint rotation and isotropic expansion of square and hexagonal cells."""

import numpy as np

from lattice_metrics import A, B, mismatch, options, optimum, pairs, report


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


def main(argv=None):
    args, basis = options(__doc__, argv)
    theta, rho, floor = optimum(basis)
    scale = np.linalg.norm(basis[:, 0]) / np.linalg.norm(A[:, 0])
    print(f"Continuous bound {floor:.6f}% at {np.degrees(theta):.2f} deg, "
          f"r = {scale/rho:.6f}, n/m = {rho:.6f}")
    rows = scan(args.limit, basis=basis)
    grid = min(rows, key=lambda r: (r["grid_mismatch_pct"], r["atoms"]))
    print(f"Grid minimum {grid['grid_mismatch_pct']:.6f}% at {grid['grid_theta_deg']:.1f} deg"
          f" (step 0.5 deg, 1 <= n,m <= {args.limit})")
    report(rows)
    if not args.no_plot or args.save:
        from figures import joint_plot, present

        present(joint_plot(rows, args.limit, basis), args)
    return rows


if __name__ == "__main__":
    main()

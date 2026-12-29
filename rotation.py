"""Rigid rotation of the primitive Ti3C2 cell relative to fixed TiO2."""

import numpy as np

from lattice_metrics import candidate, mismatch, options, optimum, report


def main():
    args, basis = options(__doc__, expansion=False)
    angles = np.linspace(-180, 180, 3601)
    errors = mismatch(np.radians(angles), 1., basis)
    theta = optimum(basis)[0]
    best = candidate(1, 1, theta, basis)
    print(f"Grid minimum at {angles[errors.argmin()]:.1f} deg (step 0.1 deg)")
    print(f"Maximum mismatch {errors.max():.4f}% at {angles[errors.argmax()]:.1f} deg")
    report([best])
    print("Both principal strains are invariant under rigid rotation.")
    if args.no_plot:
        return
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(layout="constrained")
    ax.plot(angles, errors)
    ax.scatter(best["theta_deg"], best["mismatch_pct"], color="darkred", zorder=3)
    ax.set(xlabel="Rotation (deg)", ylabel="Relative Frobenius mismatch (%)", xlim=(-180, 180))

    fig, ax = plt.subplots(layout="constrained")
    for i, key in enumerate(("strain_min_pct", "strain_max_pct"), 1):
        value = best[key]
        ax.axhline(value, color=f"C{i}", label=f"E{i} = {value:+.2f}%")
    ax.axhspan(100, 110, color="grey", alpha=0.15, label="Above 100%")
    ax.set(xlabel="Rotation (deg)", ylabel="Principal Green-Lagrange strain (%)",
           xlim=(-180, 180), ylim=(-5, 110))
    ax.legend(loc="center")
    plt.show()


if __name__ == "__main__":
    main()

"""Rigid rotation of the primitive Ti3C2 cell relative to fixed TiO2."""

import numpy as np

from lattice_metrics import candidate, mismatch, options, optimum, report


def main(argv=None):
    args, basis = options(__doc__, argv, expansion=False)
    angles = np.linspace(-180, 180, 3601)
    errors = mismatch(np.radians(angles), 1., basis)
    theta = optimum(basis)[0]
    best = candidate(1, 1, theta, basis)
    print(f"Grid minimum at {angles[errors.argmin()]:.1f} deg (step 0.1 deg)")
    print(f"Maximum mismatch {errors.max():.4f}% at {angles[errors.argmax()]:.1f} deg")
    report([best])
    print("Both principal strains are invariant under rigid rotation.")
    if not args.no_plot or args.save:
        from figures import rotation_plot, present

        present(rotation_plot(angles, errors, best, paper=args.paper), args)
    return best


if __name__ == "__main__":
    main()

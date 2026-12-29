"""Integer isotropic supercells at zero relative rotation."""

from lattice_metrics import heatmaps, options, pairs, report


def main():
    args, basis = options(__doc__)
    rows = pairs(args.limit, 0., basis)
    print(f"Zero rotation | 1 <= n,m <= {args.limit}")
    report(rows)
    if not args.no_plot:
        import matplotlib.pyplot as plt

        heatmaps(rows, args.limit)
        plt.show()


if __name__ == "__main__":
    main()

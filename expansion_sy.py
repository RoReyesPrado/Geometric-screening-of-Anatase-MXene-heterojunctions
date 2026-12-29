"""Integer isotropic supercells at zero relative rotation."""

from lattice_metrics import options, pairs, report


def main(argv=None):
    args, basis = options(__doc__, argv)
    rows = pairs(args.limit, 0., basis)
    print(f"Zero rotation | 1 <= n,m <= {args.limit}")
    report(rows)
    if not args.no_plot or args.save:
        from figures import expansion_plot, present

        present(expansion_plot(rows, args.limit), args)
    return rows


if __name__ == "__main__":
    main()

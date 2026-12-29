"""Figures for in-plane lattice screening. All display limits are in percent."""

from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.patches import Rectangle
import numpy as np

from lattice_metrics import A, mismatch, optimum

CAP = 105.
INK, BLUE, RED = "#10243d", "#313695", "#a50026"
COLOR_LIMIT = 100.
OVER = "#e4e8eb"
CMAP = plt.get_cmap("RdYlBu_r").copy()
CMAP.set_over(OVER)
NORM = Normalize(0, COLOR_LIMIT)
TICKS = [0, 25, 50, 75, 105]


def present(fig, args):
    if args.save:
        path = Path(args.save)
        fmt = path.suffix.lower().lstrip(".")
        if fmt not in {"png", "svg", "pdf"}:
            raise ValueError("Choose a .png, .svg or .pdf filename")
        with path.open("xb") as stream:
            fig.savefig(stream, format=fmt, dpi=300, bbox_inches="tight")
    if not args.no_plot:
        plt.show()
    plt.close(fig)


def panels(titles, width=12, height=5.6, spatial=()):
    fig = plt.figure(figsize=(width, height), layout="constrained")
    axes = []
    for i, title in enumerate(titles):
        projection = "3d" if i in spatial else None
        ax = fig.add_subplot(1, len(titles), i + 1, projection=projection)
        ax.set_title(f"({chr(97+i)})  {title}", loc="left", color=INK,
                     fontsize=12, weight="semibold", pad=13)
        ax.tick_params(colors=INK, labelsize=9)
        if projection is None:
            ax.spines[["right", "top"]].set_visible(False)
            ax.spines[["left", "bottom"]].set_color("#a3b4c2")
        axes.append(ax)
    return fig, axes


def rotation_plot(angles, errors, best, *, paper=False):
    if paper:
        fig, (left,) = panels(["Relative mismatch"], width=7, height=4)
        left.set_title("", loc="left")
    else:
        fig, (left, right) = panels(["Relative mismatch", "Principal Green–Lagrange strains"],
                                    height=4.3)
    for ax in fig.axes:
        ax.set(xlim=(-180, 180), xlabel="Rotation angle (deg)", xticks=np.arange(-180, 181, 60))
        ax.grid(color=OVER, linewidth=.7)
        ax.set_axisbelow(True)
    left.set(ylabel="Frobenius mismatch (%)", ylim=(0, 190), yticks=np.arange(0, 181, 30))
    left.plot(angles, errors, color=BLUE, lw=2.3)
    x, y = best["theta_deg"], best["mismatch_pct"]
    left.scatter(x, y, s=42, color=RED, zorder=3)
    left.annotate(f"{x:+.0f}°   {y:.2f}%", (x, y), xytext=(0, -19),
                  textcoords="offset points", ha="center", color=RED, weight="bold")
    if not paper:
        right.set(ylabel="Principal strain (%)", ylim=(0, CAP), yticks=TICKS)
        right.axhspan(COLOR_LIMIT, CAP, color=OVER)
        for i, key in enumerate(("strain_min_pct", "strain_max_pct"), 1):
            value = best[key]
            color = "#576370" if value > COLOR_LIMIT else BLUE
            right.axhline(value, lw=2.3, color=color)
            right.text(-166, value + (6 if i == 1 else -10), f"E{i}   {value:+.2f}%",
                       color=color, weight="bold")
    return fig


def heatmap(ax, rows, limit, key):
    values = np.array([r[key] for r in rows]).reshape(limit, limit)
    image = ax.imshow(values, origin="lower", interpolation="none", norm=NORM, cmap=CMAP)
    ticks = np.arange(0, limit, max(1, int(np.ceil(limit / 12))))
    ax.set_xticks(ticks, labels=ticks + 1)
    ax.set_yticks(ticks, labels=ticks + 1)
    ax.set(xlabel="Ti₃C₂ multiplier m", ylabel="TiO₂ multiplier n")
    if limit <= 10:
        for (i, j), v in np.ndenumerate(values):
            label = "" if v > COLOR_LIMIT else f"{v:.1f}"
            color = "white" if v < 18 or v > 82 else INK
            ax.text(j, i, label, ha="center", va="center", fontsize=8, color=color)
    best = min(rows, key=lambda row: (row[key], row["atoms"]))
    ax.add_patch(Rectangle((best["m"] - 1.47, best["n"] - 1.47), .94, .94,
                           fill=False, edgecolor=INK, linewidth=2.3))
    return image


def scale(fig, axes, image):
    fig.colorbar(image, ax=axes, ticks=[0, 25, 50, 75, 100], shrink=.84, pad=.025, label="Percent (%)")
    fig.supxlabel("Gray: above 100%     ·     Navy outline: minimum in each map",
                  fontsize=9, color=INK)


def expansion_plot(rows, limit):
    fig, axes = panels(["Relative mismatch", "Maximum absolute principal strain"])
    heatmap(axes[0], rows, limit, "mismatch_pct")
    image = heatmap(axes[1], rows, limit, "max_abs_strain_pct")
    scale(fig, axes, image)
    return fig


def spatial_axes(ax, xlabel, ylabel):
    ax.set(xlabel=xlabel, ylabel=ylabel, zlim=(0, CAP), zticks=TICKS)
    ax.view_init(elev=31, azim=-58)
    ax.set_box_aspect((1.12, 1, .8), zoom=.92)
    for axis in (ax.xaxis, ax.yaxis, ax.zaxis):
        axis.set_pane_color((.96, .97, .98, 1))


def joint_plot(rows, limit, basis):
    fig, axes = panels(["Relative mismatch (%)", "Maximum absolute principal strain"],
                       spatial=(0,))
    ax = axes[0]
    angles, ratios = np.meshgrid(np.linspace(-180, 180, 181), np.linspace(.5, 1.6, 81))
    rho = np.linalg.norm(basis[:, 0]) / np.linalg.norm(A[:, 0]) / ratios
    z = mismatch(np.radians(angles), rho, basis)
    # Parameterize the visible angular interval so the upper edge is exactly 105%.
    theta, _, floor = optimum(basis)
    overlap = np.sqrt(1 - (floor / 100)**2)
    radius = ratios[:, :1]
    half_width = np.arccos(np.clip((1 + radius**2 - (CAP/100)**2)
                                   / (2 * radius * overlap), -1, 1))
    visible = theta + half_width * np.linspace(-1, 1, angles.shape[1])
    surface = mismatch(visible, rho, basis)
    ax.plot_surface(np.degrees(visible), ratios, surface, cmap=CMAP, norm=NORM, rstride=1,
                    cstride=1, linewidth=0, antialiased=False)
    ax.contourf(angles, ratios, z, levels=[COLOR_LIMIT, z.max()+1], colors=[OVER],
                zdir="z", offset=0)
    spatial_axes(ax, "Angle (deg)", "Length ratio r")
    ax.set(xlim=(-180, 180), ylim=(.5, 1.6), xticks=[-180, -90, 0, 90, 180])
    image = heatmap(axes[1], rows, limit, "max_abs_strain_pct")
    scale(fig, axes, image)
    return fig


def matrix_plot(maps):
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection

    fig, axes = panels(["Mismatch at 0° (%)", "Optimal mismatch (%)",
                        "Maximum absolute strain (%)"], width=15, height=5, spatial=(0, 1, 2))
    size = maps.shape[1]
    ticks = np.arange(1, size + 1, max(1, int(np.ceil(size / 10))))
    for ax, data in zip(axes, maps):
        i, j = np.where(np.isfinite(data))
        values = data[i, j]
        heights = np.minimum(values, CAP)
        tiles = [[(x + dx, y + dy, z) for dx, dy in
                  ((-.42, -.42), (.42, -.42), (.42, .42), (-.42, .42))]
                 for x, y, z in zip(i + 1, j + 1, heights)]
        ax.add_collection3d(Poly3DCollection(tiles, facecolors=CMAP(NORM(values)),
                                             edgecolors=INK, linewidths=.35))
        for x, y, z in zip(i + 1, j + 1, heights):
            ax.plot([x, x], [y, y], [0, z], color=INK, lw=.55, alpha=.32)
        spatial_axes(ax, "det(M)", "det(N)")
        ax.view_init(elev=44, azim=123)
        ax.set(xlim=(.5, size + .5), ylim=(.5, size + .5), xticks=ticks, yticks=ticks)
        u, v = np.unravel_index(np.nanargmin(data), data.shape)
        ax.text2D(.01, .985, f"Minimum {data[u,v]:.2f}%   ·   ({u+1}, {v+1})",
                  transform=ax.transAxes, ha="left", color=INK, weight="semibold")
    fig.supxlabel("Independent minima at integer determinant pairs     ·     Gray: above 100%     ·     Gaps: no admissible matrix",
                  fontsize=10, color=INK)
    return fig

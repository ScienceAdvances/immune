"""Render the immune banner from the built-in synthetic bulk TCR cohort."""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import to_rgb
from matplotlib.patches import FancyBboxPatch, PathPatch
from matplotlib.path import Path as Curve

import immune as iu

BACKGROUND = "#061c30"
MINT = "#60edd0"
OUTPUT = Path(__file__).resolve().parents[1] / "docs/images/readme/banner.png"


def draw_pairing(ax):
    cohort = iu.datasets.toy_bulk_cohort(seed=0)
    pairs = iu.tl.vj_pairing(cohort, normalize=False).sum().unstack(fill_value=0)
    # Use one scale for both margins so every ribbon conserves its width.
    counts = pairs.to_numpy()
    widths = counts * (216 / counts.sum())
    v_colors = [MINT, "#39c8ef", "#88acff", "#b89af8", "#fa83a9", "#ffae75"]
    j_colors = ["#79baff", MINT, "#f9ca71", "#f58fb6"]
    left, right = 568, 1141

    def segments(x, heights, colors):
        gap = (264 - heights.sum()) / (len(heights) - 1)
        starts = np.cumsum(heights + gap) - heights - gap + 18
        for y, height, color in zip(starts, heights, colors):
            ax.add_patch(
                FancyBboxPatch(
                    (x, y),
                    15,
                    height,
                    boxstyle="round,pad=0,rounding_size=3",
                    fc=color,
                    ec="none",
                    zorder=4,
                )
            )
        return starts

    v = segments(left - 12, widths.sum(axis=1), v_colors)
    j = segments(right - 3, widths.sum(axis=0), j_colors)
    t = np.linspace(0, 1, 600)
    smooth = t**2 * (3 - 2 * t)
    # Cubic Bezier handles give each band a horizontal tangent at both ends.
    x = left + (right - left) * (3 * t * (1 - t) * (0.48 + 0.04 * t) + t**3)
    for (row, col), width in np.ndenumerate(widths):
        y = v[row] + (j[col] - v[row]) * smooth
        band = ax.fill_between(
            x, y, y + width, facecolor="none", edgecolor=BACKGROUND, lw=0.5, zorder=2
        )
        gradient = np.linspace(to_rgb(v_colors[row]), to_rgb(j_colors[col]), len(x))
        strip = ax.imshow(
            gradient[None, :, :], extent=(left, right, 300, 0), aspect="auto", alpha=0.79, zorder=2
        )
        strip.set_clip_path(band.get_paths()[0], ax.transData)
        v[row] += width
        j[col] += width


def banner(output):
    fig = plt.figure(figsize=(12, 3), facecolor=BACKGROUND)
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, 1200), ylim=(300, 0))
    ax.set_axis_off()
    draw_pairing(ax)

    # Keep the bifurcating receptor mark from the documentation logo.
    for side, color in [(-1, "#8eb7ff"), (1, MINT)]:
        tip = 99 + side * 32
        branch = Curve(
            [(99, 113), (99, 132), (tip, 135), (tip, 145)], [Curve.MOVETO] + [Curve.CURVE4] * 3
        )
        ax.add_patch(PathPatch(branch, fc="none", ec=color, lw=10, capstyle="round"))
        ax.plot([tip, tip], [164, 169], lw=10, color=color, solid_capstyle="round")
    ax.plot([99, 99], [91, 114], color="white", lw=10, solid_capstyle="round")
    title = {"fontsize": 46, "weight": "bold", "va": "center", "family": "DejaVu Sans"}
    ax.text(161, 129, "immu", color="white", **title)
    ax.text(362, 129, "ne", color=MINT, **title)
    ax.text(
        57,
        211,
        "Immune repertoires in Python",
        fontsize=21,
        va="center",
        color="#d9eaf5",
        family="DejaVu Sans",
    )
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output, dpi=180, facecolor=BACKGROUND)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUTPUT)
    banner(parser.parse_args().out)

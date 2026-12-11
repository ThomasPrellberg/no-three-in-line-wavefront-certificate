"""Draw the two panels from the archived integer files. Requires NumPy and Matplotlib.

    python3 figure.py ../baseline wavefront-fields.pdf

Optional --preview path.png writes a large PNG for inspection.
"""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np


def read_table(directory, name, side, denominator):
    integers = np.loadtxt(directory / name, dtype=np.int64)
    if integers.shape != (side, side):
        raise ValueError(f"{name} must have {side} rows and columns")
    return integers / denominator


def correction(phi, x, y):
    """Interpolate on triangles cut by each cell's southwest-to-northeast diagonal."""
    side = len(phi) - 1
    i = np.minimum((side * x).astype(int), side - 1)
    j = np.minimum((side * y).astype(int), side - 1)
    u, v = side * x - i, side * y - j
    return ((1 - np.maximum(u, v)) * phi[i, j]
            + np.maximum(u - v, 0) * phi[i + 1, j]
            + np.maximum(v - u, 0) * phi[i, j + 1]
            + np.minimum(u, v) * phi[i + 1, j + 1])


def draw(directory, output, preview=None):
    density = read_table(directory, "h.in", 40, 10_000_000)
    phi = read_table(directory, "t.in", 41, 100_000_000)

    plt.rcParams.update({"font.family": "serif", "font.serif": ["STIXGeneral"],
                         "mathtext.fontset": "stix", "font.size": 9,
                         "axes.linewidth": .5, "xtick.major.width": .5,
                         "ytick.major.width": .5, "pdf.fonttype": 42})
    fig = plt.figure(figsize=(6.18, 2.25))
    height = .785
    width = height * fig.get_figheight() / fig.get_figwidth()
    panels = [fig.add_axes([left, .18, width, height]) for left in (.085, .567)]
    caxes = [fig.add_axes([left + width + .015, .18, .014, height])
             for left in (.085, .567)]

    density_colors = LinearSegmentedColormap.from_list(
        "density", ["#faf8f0", "#cce8d4", "#76bcaf", "#358996", "#205774", "#182c4a"])
    clock_colors = LinearSegmentedColormap.from_list(
        "clock", ["#335c91", "#80a8c6", "#f8f5ec", "#dca68e", "#a94736"])

    image = panels[0].imshow(density.T, origin="lower", extent=(0, 1, 0, 1),
                             interpolation="nearest", cmap=density_colors, vmin=0, vmax=5.6)
    fig.colorbar(image, cax=caxes[0], ticks=[0, 1, 2, 3, 4, 5])

    # Pixel centres, so the displayed field and axes coincide on the cell boundaries.
    samples = 800
    locations = (np.arange(samples) + .5) / samples
    x, y = np.meshgrid(locations, locations)
    image = panels[1].imshow(correction(phi, x, y), origin="lower",
                             extent=(0, 1, 0, 1), interpolation="nearest",
                             cmap=clock_colors, vmin=-.14, vmax=.14)
    bar = fig.colorbar(image, cax=caxes[1], ticks=[-.14, -.07, 0, .07, .14])
    bar.set_ticklabels(["−0.14", "−0.07", "0", "0.07", "0.14"])

    # The time-one contours are illustrations. The analytic unwarped curve is
    # parametrised by sqrt(x); the warped contour is drawn on a fine uniform mesh.
    u = np.linspace(0, 1, 1601)
    x, y = np.meshgrid(np.linspace(0, 1, samples + 1), np.linspace(0, 1, samples + 1))
    panels[1].contour(x, y, np.sqrt(x) + np.sqrt(y) + correction(phi, x, y),
                      levels=[1], colors="#171a1d", linewidths=.95)
    panels[1].plot(u*u, (1-u)**2, color="#171a1d", linewidth=.8,
                   linestyle=(0, (3, 2.6)))

    for ax, title in zip(panels, ["Density  $H$", "Clock correction  $\\Phi$"]):
        ax.set_title(title, loc="left", pad=3, fontsize=10)
        ax.set(xlim=(0, 1), ylim=(0, 1), aspect="equal")
        ax.set_xticks([0, .5, 1], ["0", "0.5", "1"])
        ax.set_yticks([0, .5, 1], ["0", "0.5", "1"])
        ax.set_xlabel("$x$", labelpad=-1)
        ax.set_ylabel("$y$", rotation=0, labelpad=2)
        ax.tick_params(length=2.3, pad=2)
    for ax in caxes:
        ax.tick_params(length=2.1, pad=2, labelsize=8.2)
    fig.savefig(output, dpi=450, pad_inches=.01, bbox_inches="tight",
                metadata={"CreationDate": None, "ModDate": None})
    if preview:
        fig.savefig(preview, dpi=220, pad_inches=.01, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--preview", type=Path)
    args = parser.parse_args()
    draw(args.directory, args.output, args.preview)

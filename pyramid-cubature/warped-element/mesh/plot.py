"""Draw the frozen pipe temperature field and the all-cell quadrature error census."""

from pathlib import Path
from collections import defaultdict
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.ticker import ScalarFormatter
from pipe import assembled, pyramid_matrices, tet_matrices, solve
from census import moments

HERE = Path(__file__).resolve().parent


def boundary(tet, pyr):
    found = {}

    def toggle(face):
        key = tuple(sorted(face))
        if key in found:
            del found[key]
        else:
            found[key] = face

    for a, b, c, d in tet:
        for face in [(a, b, c), (a, b, d), (a, c, d), (b, c, d)]:
            toggle(face)
    for a, b, c, d, e in pyr:
        for face in [(a, b, c, d), (a, b, e), (b, c, e), (c, d, e), (d, a, e)]:
            toggle(face)
    return list(found.values())


def main():
    with np.load(HERE / "t19.npz") as data:
        all_pts = data["xyz"][
            data["nodes"][~np.isin(data["ids"], data["gmsh_bad_ids"])]
        ]
        tet = data["pipe_tets"]
        pyr = data["nodes"][np.isin(data["ids"], data["pipe_pyr_ids"])]
        used = np.unique(np.r_[tet.ravel(), pyr.ravel()])
        coords = data["xyz"][used]
        tet = np.searchsorted(used, tet)
        pyr = np.searchsorted(used, pyr)
        cold, hot = (np.searchsorted(used, data[k]) for k in ("cold", "hot"))
    K = assembled(tet, tet_matrices(coords[tet]), len(used)) + assembled(
        pyr, pyramid_matrices(coords[pyr], 4, True), len(used)
    )
    _, temp = solve(K, cold, hot)
    fig, (ax, image) = plt.subplots(
        1,
        2,
        figsize=(10.8, 4.1),
        layout="constrained",
        gridspec_kw={"width_ratios": [1.04, 1]},
    )
    axis = np.array([0.62, -1.0, 0.37])
    axis /= np.linalg.norm(axis)
    right = np.cross([0.0, 0.0, 1.0], axis)
    right /= np.linalg.norm(right)
    up = np.cross(axis, right)
    screen = coords @ np.stack((right, up)).T
    depth = coords @ axis
    faces = sorted(boundary(tet, pyr), key=lambda face: np.mean(depth[list(face)]))
    color = plt.get_cmap("viridis")
    colors = np.array(
        [color(np.clip(np.mean(temp[list(face)]), 0, 1)) for face in faces]
    )
    ax.add_collection(
        PolyCollection(
            [screen[list(f)] for f in faces],
            facecolors=colors,
            edgecolors="#2b313a44",
            linewidths=0.17,
        )
    )
    ax.autoscale_view()
    ax.set_aspect("equal")
    ax.set_axis_off()
    ax.set_title(
        "Dirichlet test on the swept pipe",
        loc="left",
        fontsize=14,
        fontweight="semibold",
    )
    sm = matplotlib.cm.ScalarMappable(
        norm=matplotlib.colors.Normalize(0, 1), cmap=color
    )
    cb = fig.colorbar(
        sm, ax=ax, orientation="horizontal", shrink=0.73, aspect=45, pad=0.02
    )
    cb.set_ticks([0, 0.25, 0.5, 0.75, 1], labels=["0", ".25", ".50", ".75", "1"])
    cb.set_label("Nodal temperature")
    low = moments(all_pts, 2)[0]
    ref = moments(all_pts, 48)[0]
    error = np.sort(100 * (1 - low / ref))
    image.step(error, np.arange(len(error), 0, -1), where="pre", c="#176a73", lw=2)
    image.scatter([error[-1]], [1], color="#b3481b", s=30, zorder=3)
    image.annotate(
        "26.48% maximum",
        (error[-1], 1),
        xytext=(-10, 14),
        textcoords="offset points",
        ha="right",
        fontsize=9,
    )
    image.scatter([1], [np.count_nonzero(error > 1)], color="#176a73", s=24, zorder=3)
    image.annotate(
        "1,336 above 1%",
        (1, np.count_nonzero(error > 1)),
        xytext=(8, 7),
        textcoords="offset points",
        fontsize=9,
    )
    image.set_xscale("log")
    image.set_yscale("log")
    image.set_xlim(0.012, 34)
    image.set_ylim(0.8, 14000)
    image.set_xticks(
        [0.03, 0.1, 0.3, 1, 3, 10, 30], labels=[".03", ".1", ".3", "1", "3", "10", "30"]
    )
    image.set_yticks(
        [1, 10, 100, 1000, 10000], labels=["1", "10", "100", "1,000", "10,000"]
    )
    image.grid(axis="y", which="major", color=".90")
    image.spines[["top", "right"]].set_visible(False)
    image.set_xlabel("Worst relative energy underestimate per element (%)")
    image.set_ylabel("Number of elements at or above threshold")
    image.set_title(
        "2 × 2 Gauss across 8,014 valid pyramids",
        loc="left",
        fontsize=14,
        fontweight="semibold",
    )
    fig.savefig(HERE / "pipe-and-census.png", dpi=175, facecolor="white")


if __name__ == "__main__":
    main()

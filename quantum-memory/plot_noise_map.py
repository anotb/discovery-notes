"""Plot BB90 schedules minimizing the silent-event coefficient in noise_channels.json.

Run from any directory with NumPy and Matplotlib, e.g.
    uv run --with numpy --with matplotlib python plot_noise_map.py
"""

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.ticker import FixedLocator, NullFormatter
import numpy as np


HERE = Path(__file__).resolve().parent
FAMILIES = ("A", "B", "C")
COLORS = {"A": "#afd4df", "B": "#efbe81", "C": "#b7a7d1"}
MARKERS = {"A": "o", "B": "s", "C": "D"}
WITNESSES = {"A": (1, 1, 1), "B": (1, 2, 1), "C": (8, 1, 50)}
INK = "#202b35"
SECONDARY = "#45525e"


def evaluate(terms, g, i, s):
    return sum(c * g**a * i**b * s**e for (a, b, e), c in terms.items())


def load_and_check():
    classes = json.loads((HERE / "noise_channels.json").read_text())["uniform_classes"]
    assert len(classes) == 13 and sum(len(c["schedules"]) for c in classes.values()) == 160
    polynomials = {
        name: {tuple(map(int, m.split(","))): c for m, c in cls["coefficients"].items()}
        for name, cls in sorted(classes.items())
    }
    for terms in polynomials.values():
        assert all(sum(powers) == 9 and c > 0 for powers, c in terms.items())
    for name, candidate in polynomials.items():
        if name in FAMILIES:
            assert len(classes[name]["schedules"]) == 8
            continue
        # A strict difference in at least one monomial implies a strict
        # difference in the total at every strictly positive noise mixture.
        assert any(
            winner != candidate and all(c <= candidate.get(m, 0) for m, c in winner.items())
            for winner in (polynomials[key] for key in FAMILIES)
        )
    for winner, rates in WITNESSES.items():
        order = sorted((evaluate(p, *rates), name) for name, p in polynomials.items())
        assert order[0][1] == winner and order[0][0] < order[1][0]
    return polynomials


def main():
    polynomials = load_and_check()
    axis = np.linspace(-2, 2, 801)
    idle, readout = np.meshgrid(10.0**axis, 10.0**axis, sparse=True)
    names = list(polynomials)
    scores = np.stack([evaluate(poly, 1, idle, readout) for poly in polynomials.values()])
    winners = scores.argmin(axis=0)
    assert {names[n] for n in np.unique(winners)} == set(FAMILIES)
    area = np.zeros_like(winners)
    for idx, label in enumerate(FAMILIES):
        area[winners == names.index(label)] = idx

    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 11, "text.color": INK,
        "axes.labelcolor": INK, "axes.edgecolor": INK, "xtick.color": INK, "ytick.color": INK,
    })
    fig = plt.figure(figsize=(10.5, 6), facecolor="white")
    fig.text(.08, .934, "Optimal BB90 gate orders across noise mixtures", fontsize=22, weight="bold")
    fig.text(.08, .875, "One noisy syndrome cycle  ·  160 uniform distance-nine schedules", fontsize=12, color=SECONDARY)
    ax = fig.add_axes([.10, .195, .51, .60])
    # Both display axes are logarithmic. With equal spacing in log coordinates
    # a raster cell is one sampled ratio pair, regardless of the decade.
    half = (axis[1] - axis[0]) / 2
    ax.imshow(area, origin="lower", interpolation="nearest", aspect="auto",
              extent=(-2-half, 2+half, -2-half, 2+half),
              cmap=ListedColormap([COLORS[n] for n in FAMILIES]), vmin=-.5, vmax=2.5)
    for j, n in enumerate(FAMILIES):
        for m in FAMILIES[j+1:]:
            p, q = scores[names.index(n)], scores[names.index(m)]
            other = np.minimum.reduce([scores[names.index(k)] for k in FAMILIES if k not in (n, m)])
            # Pair equalities above the lower envelope are not phase boundaries.
            log_ratio = np.ma.array(np.log(p/q), mask=np.minimum(p, q) > other)
            ax.contour(axis, axis, log_ratio, levels=[0], colors=[INK], linewidths=1.05)
    ticks = [-2, -1, 0, 1, 2]
    labels = ["0.01", "0.1", "1", "10", "100"]
    minor = [n + np.log10(i) for n in range(-2, 2) for i in range(2, 10)]
    ax.set(xticks=ticks, yticks=ticks, xticklabels=labels, yticklabels=labels,
           xlim=(-2, 2), ylim=(-2, 2))
    for a in (ax.xaxis, ax.yaxis):
        a.set_minor_locator(FixedLocator(minor))
        a.set_minor_formatter(NullFormatter())
    ax.grid(color="white", linewidth=.65, alpha=.40)
    ax.tick_params(which="minor", length=2)
    ax.tick_params(which="major", length=4)
    ax.set_xlabel("Idle rate / CNOT rate", labelpad=8)
    ax.set_ylabel("Reset–readout rate / CNOT rate", labelpad=7)
    for n, pos in {"A": (-.90, -.78), "B": (1.10, .67), "C": (-1.48, 1.47)}.items():
        ax.text(*pos, n, fontsize=23, weight="bold", ha="center", va="center")

    def mark(a, x, y, name, size=7):
        a.plot(x, y, marker=MARKERS[name], markersize=size, markerfacecolor="white",
               markeredgewidth=1.45, markeredgecolor=INK, linestyle="none", zorder=5)

    for n, (g, i, s) in WITNESSES.items():
        mark(ax, np.log10(i/g), np.log10(s/g), n)

    legend = fig.add_axes([.665, .195, .305, .60])
    legend.set(xlim=(0, 1), ylim=(0, 1))
    legend.axis("off")
    legend.text(0, .936, "Marked test points", fontsize=15, weight="bold")
    legend.text(0, .82, "Family", color=SECONDARY)
    legend.text(.46, .82, "Idle / CNOT", ha="center", color=SECONDARY)
    legend.text(.85, .82, "Reset / CNOT", ha="center", color=SECONDARY)
    for row, n in enumerate(FAMILIES):
        y = .70 - .133 * row
        g, i, s = WITNESSES[n]
        mark(legend, .033, y, n)
        legend.text(.102, y, n, va="center", weight="bold")
        legend.text(.46, y, f"{i/g:g}", ha="center", va="center")
        legend.text(.85, y, f"{s/g:g}", ha="center", va="center")
    legend.plot([0, 1], [.34, .34], color="#bec6ca", linewidth=.8)
    legend.text(0, .27, "Each color minimizes the leading\ncoefficient for a logical flip with\nno detector flags. Each family\ncontains eight schedules.", va="top", linespacing=1.45, color=SECONDARY)
    fig.text(.08, .058, "All three physical error rates approach zero at fixed ratios. X- and Z-memory experiments are weighted equally.",
             fontsize=10.1, color=SECONDARY)
    out = HERE / "noise-map.png"
    fig.savefig(out, dpi=175, facecolor="white")
    plt.close(fig)
    print(f"{out.name}: 13 families; 160 schedules; all three exact witnesses and global dominance verified.")


if __name__ == "__main__":
    main()

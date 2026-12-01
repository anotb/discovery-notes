"""Draw three observed final-time patterns from the released hardware histograms."""
import csv
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from score import EDGES, SOURCE, TARGET, graph_events

HERE = Path(__file__).resolve().parent


def main():
    prefix = HERE / "data" / "fig5bc_raw_bitstrings_initial_string"
    conditions = json.loads(prefix.with_suffix(".hist.json").read_text())["conditions"]
    row = next(r for r in conditions if r["step"] == 9 and r["lambda"] == 0.5)
    with np.load(prefix.with_suffix(".hist.npz")) as archive:
        counts = archive["ancillas_zero"][row["row"]]
    assert sum(map(int, counts)) == row["shots_after"] == 12416
    with (HERE / "series.csv").open(newline="") as stream:
        summary = next(r for r in csv.DictReader(stream) if r["initial_state"] == "wala+string"
                       and int(r["step"]) == 9 and float(r["lambda"]) == 0.5)
    _, events = graph_events()
    groups = [
        ("Original route", events["original"], float(summary["original"])),
        ("Another route", events["connected_original_absent"], float(summary["connected_original_absent"])),
        ("No connection", ~events["connected"], 1 - float(summary["connected"])),
    ]
    assert abs(sum(rate for _, _, rate in groups) - 1) < 1e-12
    bg, ink, teal, faint = "#faf9f5", "#162c32", "#006c72", "#c8d1cc"
    fig, axes = plt.subplots(1, 3, figsize=(9.4, 2.6), facecolor=bg)
    fig.subplots_adjust(left=.032, right=.968, top=.94, bottom=.04, wspace=.15)
    positions = [(v // 3, 2 - v % 3) for v in range(12)]
    for ax, (title, eligible, rate) in zip(axes, groups):
        word = int(np.argmax(np.where(eligible, counts, 0)))
        assert eligible[word] and counts[word] > 0
        ax.set(xlim=(-.36, 3.36), ylim=(-.36, 3.18), aspect="equal")
        ax.set_axis_off()
        for i, (_, u, v) in enumerate(EDGES):
            occupied = (word >> i) & 1
            ax.plot(*zip(positions[u], positions[v]), color=teal if occupied else faint,
                    linewidth=4.8 if occupied else 1.1, solid_capstyle="round", zorder=1+occupied)
        for v, (x, y) in enumerate(positions):
            endpoint = v in (SOURCE, TARGET)
            ax.scatter(x, y, s=90 if endpoint else 12, c=ink if endpoint else faint,
                       edgecolors=bg if endpoint else "none", linewidth=1.5, zorder=3)
        ax.text(1.5, 2.88, title, ha="center", color=ink, weight="bold", fontsize=14)
        ax.text(1.5, 2.43, f"{rate:.2%} of accepted shots", ha="center", color=teal, fontsize=11)
    fig.savefig(HERE / "measured-paths.png", dpi=125, facecolor=bg)
    plt.close(fig)


if __name__ == "__main__":
    main()

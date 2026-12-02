"""Draw the field-line section and excursion count from the fine-resolution run."""

import json
from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from verify import ROOT, coils, path, surface, centroid, radial


def main():
    data = json.loads((ROOT / "results.json").read_text())["designs"]
    fig, (section, counts) = plt.subplots(
        1, 2, figsize=(8, 3.3), gridspec_kw={"width_ratios": [1, 1.4]}
    )
    fig.subplots_adjust(left=0.095, right=0.98, top=0.86, bottom=0.19, wspace=0.39)
    p = surface(64, 384)[0]
    c = centroid(p)
    seed = c + np.array([0.98 * radial(p, c, 0), 0])
    colors = {
        "reference": "#87909a",
        "candidate": "#9a7643",
        "candidate-short": "#047a7a",
        "trimmed": "#be513c",
    }
    labels = {
        "reference": "Order 7",
        "candidate": "Order 5",
        "candidate-short": "Short order 5",
        "trimmed": "Same coils, trimmed",
    }
    section.plot(*np.r_[p, p[:1]].T, color="#252c35", lw=1, label="Target boundary")
    for name in ["candidate-short", "trimmed"]:
        t = path(*seed, coils(name, 128), 64, 192)[::64]
        section.scatter(
            t[:, 0],
            t[:, 1],
            s=9,
            linewidths=0,
            alpha=0.80,
            color=colors[name],
            label=labels[name],
        )
    section.scatter(*seed, marker="x", s=20, color="black", linewidths=0.9)
    section.set_aspect("equal", adjustable="box")
    section.set(xlim=(.947,1.008),ylim=(.155,.225),xticks=[.95,.975,1.0])
    section.set(xlabel="R (m)", ylabel="Z (m)", title="One launch at the upper edge")
    section.title.set_fontsize(10)
    for name in ["reference", "candidate", "candidate-short", "trimmed"]:
        worst = np.sort(data[name]["excursions_capped_mm"])
        x = np.r_[0, worst[(worst > 0) & (worst < 24.9999)], 25]
        counts.step(
            x,
            [
                np.count_nonzero(worst > v) if v < 25 else np.count_nonzero(worst >= 25)
                for v in x
            ],
            where="post",
            color=colors[name],
            lw=1.8,
            label=labels[name],
        )
    counts.set(
        xlabel="Distance past target surface (mm)",
        ylabel="Number of 64 launches",
        title="Largest sampled excursion",
        xlim=(0, 25),
        ylim=(-0.55, 24),
    )
    counts.title.set_fontsize(10)
    counts.legend(frameon=False, fontsize=8, loc="upper right")
    for ax in (counts, section):
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(labelsize=8)
        ax.xaxis.label.set_fontsize(9)
        ax.yaxis.label.set_fontsize(9)
    fig.savefig(ROOT / "section-and-excursions.png", dpi=170)


if __name__ == "__main__":
    main()

"""Render the two certified LiH schedules at the same scale."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.colors import ListedColormap
import numpy as np

here = Path(__file__).resolve().parent
original = json.loads((here / "certificates/LiHJW.json").read_bytes())["bases"]
swapped = json.loads((here / "orbital-order/settings.json").read_bytes())
colors = ["#186d80", "#db8c37", "#b2c5d6"]
fig, axes = plt.subplots(1, 2, figsize=(9.8, 6.9), sharey=True)
fig.subplots_adjust(left=.105, right=.97, bottom=.18, top=.77, wspace=.19)
fig.text(.105, .942, "Lithium hydride in 100 readout settings", fontsize=23,
         fontweight="semibold", color="#172d35")
fig.text(.105, .887, "Each row is one measurement setting. Color shows which Pauli axis is measured on each qubit.",
         fontsize=11, color="#38505a")
for ax, words, title in zip(axes, (original, swapped), ("Original order", "Two spatial orbitals exchanged")):
    ordered = sorted(range(len(words)), key=words.__getitem__)
    data = np.array([["XYZ".index(ch) for ch in words[i]] for i in ordered])
    ax.imshow(data, cmap=ListedColormap(colors), vmin=0, vmax=2, interpolation="nearest",
              aspect="auto", extent=(-.5, 11.5, len(words)+.5, .5))
    ax.set_ylim(131.5, .5)
    ax.set_xlim(-.5, 11.5)
    ax.set_title(f"{title}\n{len(words)} settings", loc="left", pad=9,
                 fontsize=13, fontweight="semibold", color="#172d35")
    ax.set_xticks(range(12))
    ax.set_xlabel("Qubit position", color="#38505a", labelpad=7)
    ax.set_yticks([1, 25, 50, 75, 100, 131])
    ax.tick_params(length=0, colors="#38505a", labelsize=9)
    for spine in ax.spines.values():
        spine.set_visible(False)
axes[0].set_ylabel("Setting", labelpad=9, color="#38505a")
axes[1].axhline(100.5, color="#172d35", lw=.75)
axes[1].text(5.5, 118, "31 fewer settings", ha="center", color="#38505a", fontsize=12)
fig.legend([Patch(facecolor=c) for c in colors], ["X", "Y", "Z"], loc="lower left",
           bbox_to_anchor=(.095, .065), frameon=False, ncol=3, handlelength=1.15)
fig.text(.105, .035, "All 479,001,600 mode orderings require at least 100 settings for this Hamiltonian.",
         fontsize=10, color="#38505a")
fig.savefig(here / "lih-settings.png", dpi=160, facecolor="white", metadata={"Title": "Certified LiH readout schedules"})

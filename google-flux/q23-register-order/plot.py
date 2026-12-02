"""Overlay the two held-out field traces with the authors' deposited values."""
import json
from pathlib import Path
import matplotlib.pyplot as plt

here = Path(__file__).resolve().parent
runs = json.loads((here / "slots.json").read_bytes())
fig, axes = plt.subplots(1, 2, figsize=(8, 3.7), sharey=True)
for ax, field in zip(axes, (0.6, 1.4)):
    run = next(r for r in runs if r["qubit"] == 23 and r["he"] == field)
    rows = run["rows"]
    steps = [r["step"] for r in rows]
    ax.axhline(0, color="#cad3d2", lw=0.8)
    ax.plot(steps, [r["estimate"]["30"] for r in rows], "--", color="#ae512e", label="Stored order (30)")
    ax.plot(steps, [r["estimate"]["25"] for r in rows], color="#007479", lw=2.3, label="Auxiliary at 25")
    ax.plot(steps, [r["reference"] for r in rows], "o", markerfacecolor="none", markeredgewidth=1.4,
            markersize=6, color="#152e35", label="Published values")
    ax.set_title(f"Electric field {field:g}", loc="left", fontsize=13, weight="bold")
    ax.set_xlabel("Circuit step")
    ax.set_xticks([0, 3, 6, 9])
    ax.spines[["top", "right"]].set_visible(False)
axes[0].set_ylabel("Qubit 23 autocorrelation")
handles, labels = axes[0].get_legend_handles_labels()
fig.legend(handles, labels, loc="lower center", ncol=3, frameon=False)
fig.subplots_adjust(left=.10,right=.98,top=.89,bottom=.27,wspace=.17)
fig.savefig(here / "held-out-traces.png", dpi=130, facecolor="white")

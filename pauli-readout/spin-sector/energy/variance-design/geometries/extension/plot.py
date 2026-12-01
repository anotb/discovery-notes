"""Plot the two held-fixed schedules on the full ideal LiH bond-length series."""
import csv
from pathlib import Path
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
with (HERE / "all-42.csv").open() as f:
    rows = list(csv.DictReader(f))

fig, ax = plt.subplots(figsize=(7, 3.9), layout="constrained")
x = [float(r["bond_angstrom"]) for r in rows]
for count, color in [("131", "#8f5143"), ("32", "#175d7d")]:
    y = [float(r[f"uniform_rmse_{count}_mha"]) for r in rows]
    ax.plot(x, y, color=color, lw=2, label=f"{count} settings")
    ax.scatter(x, y, s=9, color=color, linewidths=0)
    for i, row in enumerate(rows):
        if row["batch"] == "prespecified":
            ax.scatter(x[i], y[i], s=36, facecolor="white", edgecolor=color, linewidth=1.4, zorder=4)
ax.set_xlabel("Li–H distance (Å)")
ax.set_ylabel("Ground-state energy RMSE (mHa)")
ax.set_title("One million ideal shots, split equally across settings", loc="left", fontsize=12)
ax.set_ylim(0.42, 0.9)
ax.grid(axis="y", color="#dddddd", linewidth=0.7)
ax.set_axisbelow(True)
ax.spines[["top", "right"]].set_visible(False)
ax.legend(frameon=False, loc="upper left")
fig.savefig(HERE / "equal-shot-rmse.png", dpi=170)

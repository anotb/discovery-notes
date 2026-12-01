"""Draw the three X2 sheets whose cuts changed relative to the published layout."""

import csv
import io
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Rectangle

from verify import read_baseline


HERE = Path(__file__).resolve().parent
FILL = {"Required piece": "#83b4c4", "Scrap": "#ecd3b9", "Reusable strip": "#23775f"}


def load(text, delimiter):
    return list(csv.DictReader(io.StringIO(text), delimiter=delimiter))


def draw(ax, rows, plate):
    nodes = [row for row in rows if int(row["PLATE_ID"]) == plate]
    parents = {row["PARENT"] for row in nodes}
    for row in nodes:
        if row["NODE_ID"] in parents:
            continue
        x, y, width, height, kind = (
            int(row[key]) for key in ("X", "Y", "WIDTH", "HEIGHT", "TYPE")
        )
        label = "Required piece" if kind >= 0 else ("Reusable strip" if kind == -3 else "Scrap")
        ax.add_patch(Rectangle((x, y), width, height, facecolor=FILL[label], edgecolor="#28444e", linewidth=.45))
        if kind == -3:
            ax.text(x + width / 2, height / 2, f"{width}\nmm", ha="center", va="center",
                    color="white", fontsize=11, fontweight="bold")
    ax.set(aspect="equal", xlim=(0, 6000), ylim=(0, 3210), xticks=[], yticks=[])


def main():
    baseline = load(read_baseline(), ",")
    submitted = load((HERE / "X2_solution.csv").read_text(encoding="ascii"), ";")
    fig, axes = plt.subplots(3, 2, figsize=(10, 9))
    fig.subplots_adjust(left=.1, right=.975, top=.84, bottom=.13, hspace=.14, wspace=.075)
    fig.text(.1, .945, "A wider reusable strip on the last sheet", fontsize=22, weight="bold", color="#193841")
    fig.text(.1, .902, "Saint-Gobain X2   /   247 pieces   /   8 sheets   /   sheets 2–6 have identical cuts",
             fontsize=11, color="#44626d")
    for row, plate in enumerate((0, 6, 7)):
        for col, (name, data) in enumerate((("Published layout", baseline), ("Submitted layout", submitted))):
            ax = axes[row, col]
            draw(ax, data, plate)
            if row == 0:
                ax.set_title(name, loc="left", fontsize=12, weight="bold", color="#193841")
            if col == 0:
                ax.set_ylabel(f"Sheet {plate + 1}", rotation=90, labelpad=8, fontsize=11, color="#193841")
    fig.legend([Patch(color=color) for color in FILL.values()], FILL.keys(), loc="lower left",
               bbox_to_anchor=(.095, .059), ncol=3, frameon=False, fontsize=10)
    fig.text(.1, .037, "Each glass sheet measures 6,000 × 3,210 mm. Layouts are drawn to scale.",
             fontsize=9, color="#44626d")
    fig.savefig(HERE / "cut-layouts.png", dpi=160, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()

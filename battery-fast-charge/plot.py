"""Compare candidate thermal responses and the 45 separately measured cell lifetimes."""

import argparse
import csv
from fractions import Fraction as F
from io import StringIO
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from validation import get
from verify import make_menu


def draw(folder, output):
    policies, _ = make_menu()
    first = (F(26, 5), F(24, 5), F(24, 5), F(156, 35))
    other = [
        (F(24, 5), F(26, 5), F(24, 5), F(156, 35)),
        (F(24, 5), F(24, 5), F(26, 5), F(156, 35)),
    ]
    rates = np.array(policies, dtype=float)
    tau = np.geomspace(5, 30000, 2401)
    z = np.zeros((len(rates), len(tau)))
    peak = z.copy()
    for k in range(4):
        v = rates[:, k, None]
        d = -(720 / v) / tau
        z = z * np.exp(d) - v * v * np.expm1(d)
        peak = np.maximum(peak, z)
    regret = 100 * (peak / peak.min(axis=0) - 1)
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(10.5, 4.5), layout="constrained")
    green = "#0a7165"
    for p, lab, col, lw in [
        (first, "First", green, 2.8),
        (other[0], "Second", "#b57922", 1.8),
        (other[1], "Third", "#6c6c94", 1.8),
    ]:
        ax.plot(tau, regret[policies.index(p)], label=lab, color=col, lw=lw)
    ax.scatter([386.4438], [8.03962], s=28, color=green, zorder=4)
    ax.annotate(
        "8.04%",
        (386.4438, 8.03962),
        xytext=(10, -14),
        textcoords="offset points",
        color=green,
    )
    ax.set_xscale("log")
    ax.set(
        xlabel="Cooling time constant (seconds)",
        ylabel="Peak rise above the best for that cooling time (%)",
        title="Same integrated heat, different peaks",
    )
    ax.legend(title="Stage at 5.2C", loc="upper right", frameon=False)
    raw = list(
        csv.DictReader(StringIO(get("final_results.csv", folder).decode("utf-8-sig")))
    )
    codes = {p[:3]: p for p in policies}
    groups = []
    for row in raw:
        p = codes[tuple(F(row[c]) for c in ("C1", "C2", "C3"))]
        groups.append((sum(p), [int(row["P" + str(j)]) for j in range(1, 6)]))
    floor = float(sum(first))
    for x, y in groups:
        bx.scatter(
            [float(x)] * len(y), y, s=28, alpha=0.56, color="#596778", edgecolors="none"
        )
        bx.plot(
            [float(x) - 0.05, float(x) + 0.05], [np.mean(y)] * 2, color="#282b35", lw=2
        )
    bx.axvline(floor, color=green, lw=1.5, ls="--")
    bx.annotate(
        "Minimum stress\n(no validation cells)",
        xy=(floor, 485),
        xytext=(19.75, 425),
        color=green,
        fontsize=9,
        arrowprops=dict(arrowstyle="-", color=green),
    )
    bx.set(
        xlabel="Sum of four stage C-rates (proportional to heat)",
        ylabel="Measured cycles to 80% capacity",
        title="Validation cells from Attia et al.",
        xlim=(19, 23.2),
        ylim=(390, 1250),
    )
    for a in (ax, bx):
        a.spines[["top", "right"]].set_visible(False)
        a.grid(axis="y", color="#cfd6da", alpha=0.45)
        a.set_axisbelow(True)
    fig.savefig(output, dpi=180, facecolor="white")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--inputs", type=Path)
    ap.add_argument(
        "--output", type=Path, default=Path(__file__).with_name("protocols.png")
    )
    args = ap.parse_args()
    draw(args.inputs, args.output)

#!/usr/bin/env python3
"""Plot eight-step physical and zero-hopping connectivity trajectories."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, LogLocator


def load_json(path: Path) -> dict:
    with path.open(encoding="utf-8") as stream:
        return json.load(stream)


def percent_tick(value: float, _position: int) -> str:
    return f"{100 * value:g}%"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--physical",
        type=Path,
        default=Path(__file__).with_name("cap192.json"),
        help="physical-model trajectory JSON (default: %(default)s)",
    )
    parser.add_argument(
        "--no-matter",
        type=Path,
        default=Path(__file__).resolve().parents[2] / "no-matter/results.json",
        help="zero-hopping control JSON (default: %(default)s)",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=Path(__file__).with_name("connectivity-trajectories.png"),
        help="output PNG path (default: %(default)s)",
    )
    args = parser.parse_args()

    physical = load_json(args.physical)
    control = load_json(args.no_matter)
    physical_steps = physical["steps"]
    control_steps = control["steps"]
    x_physical = [0, *[row["step"] for row in physical_steps]]
    x_control = [0, *[row["step"] for row in control_steps]]

    def trajectory(key: str) -> list[float]:
        return [1.0, *[row["full"][key] for row in physical_steps]]

    p_any = trajectory("any")
    p_original = trajectory("original")
    p_independent = [
        1.0,
        *[row["matched_independent"]["any"] for row in physical_steps],
    ]
    p_control_original = [1.0, *[row["p_original"] for row in control_steps]]
    p_control_connected = [1.0, *[row["p_connected"] for row in control_steps]]

    colors = {
        "connected": "#0072B2",  # blue
        "original": "#D55E00",  # vermilion
        "independent": "#009E73",  # bluish green
        "control": "#CC79A7",  # reddish purple
        "black": "#333333",
    }
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10,
            "axes.titlesize": 12,
            "axes.labelsize": 10,
            "legend.fontsize": 9,
            "figure.dpi": 150,
            "savefig.dpi": 220,
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )

    fig, (ax_main, ax_control) = plt.subplots(
        1,
        2,
        figsize=(11.8, 5.3),
        constrained_layout=True,
        gridspec_kw={"width_ratios": [1.45, 1]},
    )
    fig.suptitle(
        "Connected paths persist after the original string fades",
        fontsize=15,
        fontweight="bold",
    )

    for ax in (ax_main, ax_control):
        ax.set_yscale("log")
        ax.set_ylim(1e-6, 1.5)
        ax.set_xlim(0, 8.25)
        ax.set_xticks(range(0, 9, 1))
        ax.set_xlabel("Trotter step")
        ax.yaxis.set_major_locator(LogLocator(base=10, numticks=7))
        ax.yaxis.set_major_formatter(FuncFormatter(percent_tick))
        ax.grid(axis="y", which="major", color="#D9DEE5", linewidth=0.8)
        ax.grid(axis="y", which="minor", color="#EEF1F4", linewidth=0.45)
        ax.tick_params(axis="both", length=0, pad=5)

    ax_main.set_title("Physical model · frontier MPS, bond cap 192", loc="left", pad=11)
    ax_main.set_ylabel("Probability")
    ax_main.plot(
        x_physical,
        p_any,
        color=colors["connected"],
        marker="o",
        markersize=5,
        linewidth=2.2,
        label="Any occupied path connects the endpoints",
    )
    ax_main.plot(
        x_physical,
        p_original,
        color=colors["original"],
        marker="s",
        markersize=4.6,
        linewidth=2,
        label="Original 9-link path occupied",
    )
    ax_main.plot(
        x_physical,
        p_independent,
        color=colors["independent"],
        marker="D",
        markersize=4.3,
        linewidth=2,
        linestyle="--",
        label="Any path · independent links matched to marginals",
    )
    ax_main.axvline(4, color="#7D8792", linewidth=0.9, linestyle=":", zorder=0)
    ax_main.annotate(
        "Step 4\n25.64% connected\n6.19% original\n3.19% independent",
        xy=(4, p_any[4]),
        xytext=(4.35, 0.55),
        textcoords="data",
        ha="left",
        va="top",
        fontsize=8.5,
        color=colors["black"],
        bbox={"boxstyle": "round,pad=0.35", "facecolor": "white", "edgecolor": "#C7CDD4"},
        arrowprops={"arrowstyle": "-", "color": "#7D8792", "lw": 0.9},
    )
    ax_main.legend(loc="lower left", frameon=False, labelspacing=0.65, handlelength=2.3)
    ax_main.text(
        0.01,
        -0.19,
        "Model calculation, not hardware data. Step 0 is the common prepared string.",
        transform=ax_main.transAxes,
        ha="left",
        va="top",
        fontsize=8.2,
        color="#505862",
    )

    ax_control.set_title("Zero hopping · endpoint-connectivity control", loc="left", pad=11)
    ax_control.plot(
        x_control,
        p_control_connected,
        color=colors["connected"],
        marker="o",
        markersize=5,
        linewidth=2.2,
        label="Any occupied path connects endpoints",
    )
    ax_control.plot(
        x_control,
        p_control_original,
        color=colors["control"],
        marker="s",
        markersize=4.6,
        linewidth=2,
        label="Original 9-link path occupied",
    )
    ax_control.annotate(
        "Connected at every step",
        xy=(6.5, 1.0),
        xytext=(4.15, 0.42),
        fontsize=8.7,
        ha="left",
        color=colors["connected"],
        arrowprops={"arrowstyle": "->", "color": colors["connected"], "lw": 1.0},
    )
    ax_control.legend(loc="lower left", frameon=False, labelspacing=0.65, handlelength=2.3)
    ax_control.text(
        0.01,
        -0.19,
        "With matter hopping off, vertex parity keeps the two static charges connected.",
        transform=ax_control.transAxes,
        ha="left",
        va="top",
        fontsize=8.2,
        color="#505862",
    )

    args.output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.output, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"Wrote {args.output}")


if __name__ == "__main__":
    main()

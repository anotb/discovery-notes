#!/usr/bin/env python3
"""Plot equal-compiled-circuit connectivity means from compiled.json."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter


def load_rows(path: Path) -> list[dict]:
    with path.open(encoding="utf-8") as stream:
        return json.load(stream)["rows"]


def get_series(rows: list[dict], lam: float, state: str, metric: str) -> tuple[list[int], list[float], list[tuple[float, float]]]:
    selected = sorted(
        (
            row
            for row in rows
            if row["lambda"] == lam and row["initial_state"] == state
        ),
        key=lambda row: row["step"],
    )
    if not selected:
        raise ValueError(f"No rows for lambda={lam}, initial_state={state!r}")
    steps = [row["step"] for row in selected]
    means = [row["compiled_mean"][metric]["mean"] for row in selected]
    intervals = [tuple(row["compiled_mean"][metric]["t95"]) for row in selected]
    return steps, means, intervals


def draw_means_with_t95(ax, x: list[float], means: list[float], intervals: list[tuple[float, float]], **kwargs) -> None:
    low = [mean - bounds[0] for mean, bounds in zip(means, intervals)]
    high = [bounds[1] - mean for mean, bounds in zip(means, intervals)]
    ax.errorbar(x, means, yerr=[low, high], capsize=2.5, elinewidth=1, **kwargs)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input",
        type=Path,
        default=Path(__file__).with_name("compiled.json"),
        help="compiled means JSON (default: %(default)s)",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=Path(__file__).with_name("google-hardware-connectivity.png"),
        help="output PNG path (default: %(default)s)",
    )
    args = parser.parse_args()
    rows = load_rows(args.input)

    colors = {"string": "#0072B2", "original": "#D55E00", "control": "#009E73"}
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 9.5,
            "axes.titlesize": 11.5,
            "axes.labelsize": 9.5,
            "legend.fontsize": 8.5,
            "savefig.dpi": 220,
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )

    fig, (ax_time, ax_lambdas) = plt.subplots(
        1,
        2,
        figsize=(12.1, 5.15),
        constrained_layout=True,
        gridspec_kw={"width_ratios": [1.55, 1]},
    )
    fig.suptitle(
        "Connected paths in measured Google hardware snapshots",
        fontsize=14.5,
        fontweight="bold",
    )

    def get(lam: float, state: str, metric: str):
        return get_series(rows, lam, state, metric)

    x_string, y_string, ci_string = get(0.5, "wala+string", "connected")
    x_original, y_original, ci_original = get(0.5, "wala+string", "original")
    x_control, y_control, ci_control = get(0.5, "wala+no_string", "connected")

    plot_specs = [
        (x_string, y_string, ci_string, colors["string"], "o", "String-prepared: any path connects"),
        (x_original, y_original, ci_original, colors["original"], "s", "String-prepared: original path occupied"),
        (
            x_control,
            y_control,
            ci_control,
            colors["control"],
            "D",
            "No-string control: any path connects",
        ),
    ]
    for x, mean, ci, color, marker, label in plot_specs:
        draw_means_with_t95(
            ax_time,
            x,
            mean,
            ci,
            color=color,
            marker=marker,
            markersize=4.3,
            linewidth=1.8,
            label=label,
            zorder=3,
        )
    ax_time.set_title("Evolution at strongest coupling · λ = 0.5", loc="left", pad=10)
    ax_time.set_xlabel("Trotter step")
    ax_time.set_ylabel("Compiled-circuit mean")
    ax_time.set_xlim(-0.25, 10.4)
    ax_time.set_ylim(0, 1.02)
    ax_time.set_xticks(range(0, 10))
    ax_time.yaxis.set_major_formatter(PercentFormatter(xmax=1, decimals=0))
    ax_time.grid(axis="y", color="#D9DEE5", linewidth=0.8)
    ax_time.tick_params(length=0, pad=4)
    ax_time.legend(loc="upper right", frameon=False, labelspacing=0.55, handlelength=2.1)

    endpoint_labels = [
        (y_string[-1], "20.51%", colors["string"], 4),
        (y_control[-1], "7.36%", colors["control"], 0),
        (y_original[-1], "1.68%", colors["original"], -2),
    ]
    for y, label, color, offset in endpoint_labels:
        ax_time.annotate(
            label,
            xy=(9, y),
            xytext=(7, offset),
            textcoords="offset points",
            ha="left",
            va="center",
            color=color,
            fontsize=8.5,
            fontweight="bold",
        )

    lambdas = [0.0, 0.25, 0.5]
    x_positions = list(range(len(lambdas)))
    offset = 0.075
    for state, color, marker, label, dx in [
        ("wala+string", colors["string"], "o", "String-prepared", -offset),
        ("wala+no_string", colors["control"], "D", "No-string control", offset),
    ]:
        means = []
        intervals = []
        for lam in lambdas:
            x, y, ci = get(lam, state, "connected")
            idx = x.index(9)
            means.append(y[idx])
            intervals.append(ci[idx])
        draw_means_with_t95(
            ax_lambdas,
            [position + dx for position in x_positions],
            means,
            intervals,
            color=color,
            marker=marker,
            markersize=5,
            linewidth=0,
            label=label,
            zorder=3,
        )
    ax_lambdas.set_title("Endpoint connectivity at step 9", loc="left", pad=10)
    ax_lambdas.set_xlabel("Matter–gauge coupling λ")
    ax_lambdas.set_ylabel("Compiled-circuit mean")
    ax_lambdas.set_xticks(x_positions, ["0", "0.25", "0.5"])
    ax_lambdas.set_xlim(-0.35, 2.35)
    ax_lambdas.set_ylim(0, 0.62)
    ax_lambdas.yaxis.set_major_formatter(PercentFormatter(xmax=1, decimals=0))
    ax_lambdas.grid(axis="y", color="#D9DEE5", linewidth=0.8)
    ax_lambdas.tick_params(length=0, pad=4)
    ax_lambdas.legend(loc="upper right", frameon=False, labelspacing=0.55)

    fig.text(
        0.01,
        -0.035,
        "30 random compilations weighted equally; bars show 95% t intervals across compilations (not shot-level intervals).  "
        "Cochran et al., Nature (2025), Fig. 5b,c · paper DOI 10.1038/s41586-025-08999-9 · "
        "data: Zenodo 10.5281/zenodo.15008487.  "
        "All curves use hardware measurements after the same ancilla selection.",
        ha="left",
        va="top",
        fontsize=7.7,
        color="#505862",
        wrap=True,
    )
    args.output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.output, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"Wrote {args.output}")


if __name__ == "__main__":
    main()

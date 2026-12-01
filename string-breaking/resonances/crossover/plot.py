"""Plot the estimated curves together with roundoff-aware proof intervals."""
import json
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter

HERE = Path(__file__).resolve().parent


def read(name):
    return json.loads((HERE / name).read_bytes())


def difference_bounds():
    folder = HERE.parent / "graph-certified"
    records = {}
    for path in folder.glob("*.json"):
        row = json.loads(path.read_bytes())
        if "lower_outward" not in row:
            continue
        key = row["star_coupling"], row["steps"]
        scale = row["decimal_scale"]
        lo, hi = row["lower_outward"]/scale, row["upper_outward"]/scale
        old_lo, old_hi = records.get(key, (0, 1))
        records[key] = max(old_lo, lo), min(old_hi, hi)
    for j in (2, 4, 5):
        p4, p8 = records[j, 4], records[j, 8]
        yield j, p8[0]-p4[1], p8[1]-p4[0]


def main():
    estimates = {}
    for file in ("sweep48.json", "refine128.json", "refine192.json"):
        for row in read(file)["rows"]:
            estimates[row["coupling"]] = row
    rows = [estimates[j] for j in sorted(estimates)]
    x = [row["coupling"] for row in rows]
    fig, (upper, lower) = plt.subplots(2, 1, sharex=True, figsize=(8.3, 6.9),
                                      gridspec_kw={"height_ratios":[1.3, 1]})
    fig.subplots_adjust(left=.13, right=.97, bottom=.13, top=.89, hspace=.18)
    fig.suptitle("Can a path still connect the two corners?", x=.13, y=.97,
                 ha="left", weight="bold", fontsize=18)
    upper.plot(x, [r["P4"] for r in rows], ".-", color="#385f84", label="After 4 steps")
    upper.plot(x, [r["P8"] for r in rows], ".-", color="#b05421", label="After 8 steps")
    upper.set_ylabel("Any occupied path")
    upper.yaxis.set_major_formatter(PercentFormatter(1))
    upper.legend(frameon=False, loc="upper left")
    lower.axhline(0, color="#384146", lw=.8)
    lower.plot(x, [100*r["difference"] for r in rows], ".-", color="#485860", label="Simulation estimate")
    for i, (j, lo, hi) in enumerate(difference_bounds()):
        assert lo <= hi and (hi < 0 or lo > 0)
        lower.vlines(j, 100*lo, 100*hi, color="#8d2c61", lw=3.5,
                     label="Verified interval" if i == 0 else None)
        lower.plot([j,j], [100*lo,100*hi], "_", color="#8d2c61", ms=9)
    lower.legend(frameon=False, fontsize=9, loc="lower right")
    lower.set_xlabel(r"Matter coupling $J_s$")
    lower.set_ylabel("8 minus 4 steps\n(percentage points)")
    for ax in (lower, upper):
        ax.spines[["right","top"]].set_visible(False)
        ax.grid(axis="y", color="#d9dee0", lw=.65)
        ax.set_axisbelow(True)
    fig.text(.13,.027,"Noiseless 49-link circuit reconstructed from Xu et al. (2026). Lines connect sampled couplings.",
             color="#484f53", fontsize=9)
    fig.savefig(HERE / "crossings.png", dpi=180)


if __name__ == "__main__":
    main()

"""Plot the published current and its peak penalty against a known-cooling schedule."""

from pathlib import Path
import json
import numpy as np
from matplotlib import pyplot as plt


root = Path(__file__).resolve().parent
weights = np.asarray(json.loads((root / "upper/witness1024.json").read_text())["weights"], dtype=float)
current = weights / weights.mean()
n = len(current)
time = (np.arange(n) + 0.5) / n
rate = np.geomspace(0.035, 800, 390)
known = rate / (rate + 1 - np.log(2))**2
slow = rate <= np.log(2)
known[slow] = rate[slow] / np.expm1(rate[slow])


def regret(values):
    alive = np.exp(-rate / len(values))
    gain = -np.expm1(-rate / len(values)) / (rate * known)
    temp, peak = np.zeros_like(rate), np.zeros_like(rate)
    for value in values:
        temp = temp * alive + gain * value**2
        peak = np.maximum(peak, temp)
    return 100 * (peak - 1)


plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.spines.right": False,
                     "axes.spines.top": False, "axes.labelcolor": "#2e3540",
                     "axes.edgecolor": "#626a70", "xtick.color": "#47515c", "ytick.color": "#47515c"})
fig, (shape, thermal) = plt.subplots(1, 2, figsize=(9.4, 3.55), layout="constrained")
profiles = [(np.ones(n), "#696866", "Constant", (0, (4, 3))),
            (np.where(time < 0.51, 1.02864, (1-0.51*1.02864)/0.49), "#ad5910", "One switch", "-."),
            (current, "#17687a", "Near-optimal taper", "-")]
for values, color, label, style in profiles:
    shape.plot(time, values, color=color, lw=2.2, ls=style, label=label)
    # Evaluate the single switch at its exact location.
    if label == "One switch":
        a, b = values[0], values[-1]
        first = a*a*(-np.expm1(-rate*.51))/(rate*known)
        last = np.exp(-rate*.49)*first+b*b*(-np.expm1(-rate*.49))/(rate*known)
        cost = 100*(np.maximum(first,last)-1)
    else:
        cost = regret(values)
    thermal.semilogx(rate, cost, color=color, lw=2.2, ls=style)
shape.set(title="The same charge in the same time", xlabel="Fraction of the time available",
          ylabel="Current / required average", xlim=(0, 1), ylim=(0.89, 1.07))
shape.legend(frameon=False, loc="lower left", fontsize=9)
thermal.set(title="Cost of choosing before cooling is known", xlabel="Deadline / cooling time",
            ylabel="Excess peak temperature rise (%)", ylim=(0, 17))
thermal.set_xticks([.1, 1, 10, 100], labels=["0.1","1","10","100"])
for ax in (shape, thermal):
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#dce1e2", lw=0.7)
fig.savefig(root / "cooling.png", dpi=170, facecolor="white")

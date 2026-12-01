"""Plot the low-rank survey and indicate the seven couplings with proved signs."""
import json
from math import pi
from pathlib import Path

import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
rows = []
for source in ("fullperiod-a.json", "fullperiod-b.json"):
    record = json.loads((HERE/source).read_bytes())
    assert record["cap"] == 32
    rows.extend(record["rows"])
data = {r["coupling"]:100*r["difference"] for r in rows}
data[5*pi] = data[0]
samples = sorted(data)
anchors = (0,2,4,5,8,14,5*pi)
signs = (1,-1,1,-1,1,-1,1)
assert all(data[j]*s > 0 for j,s in zip(anchors,signs))

fig, ax = plt.subplots(figsize=(9,4.6))
fig.subplots_adjust(left=.11, right=.97, top=.82, bottom=.19)
fig.suptitle("The four- and eight-step curves cross at least six times",
             x=.11, y=.96, ha="left", fontsize=16, weight="bold")
ax.axhline(0, color="#495052", lw=.9)
ax.plot(samples, [data[j] for j in samples], color="#385f84", marker=".", linewidth=1.75)
ax.scatter(anchors, [data[j] for j in anchors], s=48, facecolors="white",
           edgecolors="#8d2c61", linewidths=2, zorder=3)
ax.set_xticks([0,2,4,6,8,10,12,14,5*pi], ["0","2","4","6","8","10","12","14",r"$5\pi$"])
ax.set_xlabel(r"Matter coupling $J_s$")
ax.set_ylabel("8 minus 4 steps\n(percentage points)")
ax.spines[["right","top"]].set_visible(False)
ax.grid(axis="y",color="#d9dee0",lw=.6)
ax.set_axisbelow(True)
fig.text(.11,.04, "Line: simulation estimates. Circles: the sign at this coupling is independently certified.",
         fontsize=9.5, color="#3a4244")
fig.savefig(HERE/"full-period.png",dpi=180)

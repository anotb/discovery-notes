# /// script
# requires-python = ">=3.13,<3.14"
# dependencies = ["matplotlib==3.10.8"]
# ///
"""Render the probability trajectory from the archived dimension-256 runs."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter

root=Path(__file__).resolve().parent
data=json.loads((root/"results/sweeps.json").read_text())
both=[data[f"order-{tree}-256-8"]["steps"] for tree in ("none","vertical-2")]
depth=list(range(1,9))
y=[1e6*(a["p"]+b["p"])/2 for a,b in zip(*both)]
fig,ax=plt.subplots(figsize=(7.0,4.2),layout="constrained")
ax.set_yscale("log")
ax.plot(depth,y,color="#12675e",lw=2,marker="o",ms=4.5,label="Noiseless MPS estimate")
ax.scatter(depth[:2],[843432,506267],marker="D",s=51,facecolors="white",edgecolors="#293c62",
           zorder=4,label="Published exact-contraction controls")
ax.axhline(5000,ls=(0,(3,3)),color="#93999e",lw=1)
ax.text(1.05,6050,"One event per 200 ideal shots",color="#555e64",fontsize=9)
for i,label,offset in [(6,"428 per million",(44,6)),(8,"9.6 per million",(-21,15))]:
    ax.annotate(label,(i,y[i-1]),xytext=offset,textcoords="offset points",ha="center",
                fontsize=9,weight="bold",color="#115f56")
ax.set_xlim(.65,8.40)
ax.set_ylim(3.5,1.65e6)
ax.set_xticks(depth)
ax.set_xlabel("Trotter steps")
ax.set_ylabel("Original-string events per million ideal shots")
ax.set_yticks([10,100,1000,10000,100000,1000000])
ax.yaxis.set_major_formatter(FuncFormatter(lambda v,_:f"{v:,.0f}"))
ax.grid(axis="y",which="major",color="#e1e5e7",lw=.7)
ax.set_axisbelow(True)
ax.spines[["right","top"]].set_visible(False)
ax.legend(frameon=False,loc="lower left",fontsize=8.5)
ax.set_title("Nine-link string occupation in the 49-link reconstruction",loc="left",
             fontsize=13,weight="bold",pad=12)
fig.savefig(root/"trajectory.png",dpi=180)

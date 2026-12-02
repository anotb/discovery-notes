"""Draw the held-out changes from the packed shot-level data."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
from verify import counts

root=Path(__file__).resolve().parent
with np.load(root/"shots.npz") as z:
    duration=np.arange(6,51,4)
    fig,ax=plt.subplots(figsize=(8.2,3.6),layout="constrained")
    for basis,offset,color in (("X",-.65,"#277a9e"),("Z",.65,"#c97532")):
        values=[]
        for r in duration:
            row=counts(z[f"tuned_{basis}_r{r:03}"],.5)
            values.append(row["rescues"]-row["regressions"])
        ax.bar(duration+offset,values,width=1.22,color=color,label=f"{basis} basis")
    ax.axhline(0,color="#343c43",linewidth=.8)
    ax.set_xticks(duration)
    ax.set_xlabel("Error-correction cycles")
    ax.set_ylabel("Rescued calls minus new errors")
    ax.set_title("What changed in each 10,000-shot Willow run",loc="left",fontsize=13,pad=10)
    ax.legend(frameon=False,ncols=2,loc="lower right")
    ax.spines[["top","right"]].set_visible(False)
    ax.grid(axis="y",color="#6f787c",alpha=.14);ax.set_axisbelow(True)
    fig.savefig(root/"heldout.png",dpi=165)

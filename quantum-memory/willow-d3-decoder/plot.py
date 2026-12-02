"""Per-run changes in the prespecified even/odd-neural comparison."""
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
import numpy as np
from verify import row

root=Path(__file__).parent
rounds=sorted([*range(3,30,2),20])
regions=[(p,b) for p in ("east","north","west") for b in ("X","Z")]
v=np.zeros((6,len(rounds)),int)
with np.load(root/"decisions.npz") as data:
    for i,(p,b) in enumerate(regions):
        for j,r in enumerate(rounds):
            stats=row(data[f"dataset_3/d3_{p}/{b}/r{r:02}"])
            v[i,j]=stats[1]-stats[2]
fig,ax=plt.subplots(figsize=(10.6,3.45),layout="constrained")
norm=TwoSlopeNorm(vmin=-100,vcenter=0,vmax=300)
ax.imshow(v,aspect="auto",cmap="RdBu",norm=norm)
for i in range(6):
    for j in range(len(rounds)):
        val=v[i,j]
        ax.text(j,i,f'{val:+,}' if val else '0',ha="center",va="center",fontsize=8,
                color="white" if val>175 or val< -70 else "#191f24")
ax.set_xticks(range(len(rounds)),rounds)
ax.set_yticks(range(6),[f"{p.capitalize()}  {b}" for p,b in regions])
ax.set_xlabel("Error-correction cycles")
ax.set_title("Logical calls rescued minus new errors in each 50,000-shot run",loc="left",fontsize=13)
ax.tick_params(length=0,pad=6)
for s in ax.spines.values():s.set_visible(False)
fig.savefig(root/"by-run.png",dpi=156)

"""Draw measured and predicted spatial responses to a perturbation of link 17."""
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.collections import LineCollection
from matplotlib.cm import ScalarMappable
from verify import read, response

HERE=Path(__file__).resolve().parent
def main():
    data=read()
    h=list(data["fields"]).index(.4);q=list(data["probes"]).index(17)
    z=response(data["counts"][:,:,:,:,1])[h,q].imag
    models=np.load(HERE/"ideal.npz")
    parts=(z,models["p000"][h,q,:,:17].imag,models["p111"][h,q,:,:17].imag)
    # Nonlocal response only; mark the probe without displaying its autocorrelation.
    edges=sorted([(10*x+2*y+5,(x,2-y),(x+1,2-y)) for x in range(3) for y in range(3)]
                 +[(10*x+2*y+1,(x,2-y),(x,1-y)) for x in range(4) for y in range(2)])
    style=LinearSegmentedColormap.from_list("signed",["#084d80","#6ca9c4","#d9e0dd","#e49a5c","#983900"])
    norm=Normalize(-.32,.32,clip=True)
    fig,axes=plt.subplots(3,4,figsize=(8,4.85),facecolor="#faf9f5")
    fig.subplots_adjust(left=.20,right=.97,top=.87,bottom=.20,hspace=.42,wspace=.19)
    labels=['Hardware','Methods circuit','ReCirq circuit']
    for row,(name,arr) in enumerate(zip(labels,parts)):
        for col,step in enumerate((1,2,3,4)):
            ax=axes[row,col];ax.set_aspect("equal");ax.axis("off");ax.set(xlim=(-.15,3.15),ylim=(-.17,2.17))
            if row==0:ax.set_title(f"t = {0.3*step:.1f}",fontsize=11,fontweight="bold",color="#182c36")
            if col==0:ax.text(-.17,.5,name,fontsize=11,fontweight="bold",ha="right",va="center",color="#182c36",transform=ax.transAxes)
            for j,(idx,a,b) in enumerate(edges):
                xy=np.array((a,b)).T
                if idx==17:
                    ax.plot(*xy,color="#45515a",lw=1.3,ls=":",zorder=1)
                    ax.scatter(*xy.mean(axis=1),s=40,c="#253543",marker="x",lw=1.8,zorder=3)
                else:
                    ax.plot(*xy,color=style(norm(arr[step,j])),lw=5.2,solid_capstyle="round",zorder=1)
            ax.scatter(*zip(*[(x,y) for x in range(4) for y in range(3)]),s=8,c="#7d8889",zorder=2)
    cax=fig.add_axes([.30,.101,.55,.025])
    bar=fig.colorbar(ScalarMappable(norm=norm,cmap=style),cax=cax,orientation='horizontal',extend='both',ticks=[-.3,-.15,0,.15,.3])
    bar.set_label("Signed response to the central probe (×)",fontsize=10)
    bar.outline.set_visible(False)
    fig.savefig(HERE/"spatial-response.png",dpi=150,facecolor=fig.get_facecolor())
    plt.close(fig)
if __name__=='__main__':main()

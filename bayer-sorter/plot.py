"""Plot the mask registration and direct six-wavelength simulation results."""
import base64
import json
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
import numpy as np

HERE=Path(__file__).resolve().parent


def mask(label):
    m=json.loads((HERE/f"{label}.json").read_bytes())["density_metasurface"][1]["array"][1]
    return np.frombuffer(base64.b64decode(m["bytes"]),dtype=np.dtype(m["dtype"])).reshape(m["shape"])


def main():
    parent=mask("parent").astype(int)
    candidate=mask("candidate").astype(int)
    assert np.array_equal(np.roll(parent,(5,5),axis=(0,1)),candidate)
    data=json.loads((HERE/"measured.json").read_bytes())["designs"]
    def values(key):
        row=data[key]
        return 100*np.array(row["benchmark"]["blue_green_red"]+[row["held_out_midpoints"]["worst_color"]])
    p,c=values("parent"),values("candidate")
    fig,(geometry,performance)=plt.subplots(1,2,figsize=(10.2,5.25),gridspec_kw={"width_ratios":[1.02,1.23]})
    fig.subplots_adjust(left=.06,right=.94,top=.80,bottom=.21,wspace=.44)
    fig.suptitle("Aligning a silicon-nitride color router with its detector",x=.06,y=.96,ha="left",weight="bold",fontsize=17)
    fig.text(.06,.875,"50 nm lateral shift in each axis  ·  detector plane 70.5 nm deeper in silica",fontsize=11)
    geometry.imshow((parent+2*candidate).T,origin="lower",extent=(0,2,0,2),interpolation="nearest",
                    cmap=ListedColormap(["#f4f2ec","#39769c","#c95a24","#323c47"]))
    geometry.set_xticks([0,1,2]);geometry.set_yticks([0,1,2]);geometry.set_xlabel("Mask position (µm)")
    geometry.set_title("One periodic unit cell",fontsize=11)
    colors=["#39769c","#c95a24"]
    y=np.arange(4)[::-1]
    performance.hlines(y,np.minimum(p,c),np.maximum(p,c),color="#94999b",lw=2)
    performance.scatter(p,y,facecolor="white",edgecolor=colors[0],s=57,lw=2,zorder=3,label="Parent")
    performance.scatter(c,y,color=colors[1],s=40,zorder=4,label="Candidate")
    performance.set_yticks(y,["Blue","Green","Red","Midpoint trio\nworst color"])
    performance.set_ylim(-.55,3.55);performance.set_xlim(48.7,58.1)
    performance.set_xticks([49,51,53,55,57]);performance.grid(axis="x",color="#d4d9db",lw=.65)
    performance.set_xlabel("Power collected by the intended subpixel (%)")
    performance.set_axisbelow(True);performance.spines[["top","right","left"]].set_visible(False)
    performance.legend(frameon=False,loc="upper left",bbox_to_anchor=(0,1.05),ncol=2,fontsize=9)
    fig.text(.06,.04,"The masks overlap in dark gray. Blue and orange mark the displaced edges. Both layouts retain 100 nm features and gaps.",
             fontsize=8.5,color="#49515b")
    fig.savefig(HERE/"color-router.png",dpi=170)


if __name__=="__main__":
    main()

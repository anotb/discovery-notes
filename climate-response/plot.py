"""Plot the annual-resolution counterexample and withheld CNRM-CM6-1 temperatures."""
from fractions import Fraction
from pathlib import Path
import json
import numpy as np
from matplotlib import pyplot as plt
from source.longrun_source import annual_anomalies


root=Path(__file__).resolve().parent
model="CNRMCM61"
example=json.loads((root/"independent/annual-pairs.json").read_bytes())[model]["pair"]
start=float(Fraction(example["intercept"]))
year=np.arange(1000)
trajectories=[]
for measure in example["spectra"]:
    z,w=np.asarray([[float(Fraction(v)) for v in row] for row in measure]).T
    equilibrium=start+sum(w/(1-z))
    q=np.exp(np.log(z)/25)
    yearly=equilibrium-np.sum((25*w*(1-q)/(1-z)**2)[:,None]*q[:,None]**year,axis=0)
    trajectories.append(yearly)
actual=annual_anomalies(end_year=1000)[model]
ink="#164b65"; orange="#b65327"; grey="#586069"
plt.rcParams.update({"font.size":10,"axes.spines.top":False,"axes.spines.right":False})
fig,(a,b)=plt.subplots(1,2,figsize=(10.1,3.65),layout="constrained")
a.plot(year[:150]+1,actual[:150],color=grey,alpha=.62,lw=1,label="Archived annual mean")
b.plot(np.arange(12.5,1000,25),actual.reshape(-1,25).mean(1),color=grey,marker="o",
       markersize=2.4,lw=1.1,label="Archived 25-year mean")
for x,series,label,color,style in [(0,trajectories[0],"Response A",ink,"-"),
                                    (1,trajectories[1],"Response B",orange,"--")]:
    a.plot(year[:150]+1,series[:150],label=label,color=color,ls=style,lw=2)
    b.plot(year+1,series,label=label,color=color,ls=style,lw=2)
b.axvspan(0,150,color="#c4c7c9",alpha=.2,zorder=-1)
b.axvspan(950,1000,color="#ebd49e",alpha=.38,zorder=-1)
a.set(title="First 150 years",xlabel="Year after CO₂ quadrupling",ylabel="Warming above control (K)",xlim=(0,152))
b.set(title="The same responses over 1,000 years",xlabel="Year after CO₂ quadrupling",
      ylabel="Warming above control (K)",xlim=(0,1010))
for ax in (a,b):
    ax.grid(axis="y",color="#d4d7d9",lw=.65)
    ax.set_axisbelow(True)
    ax.legend(loc="lower right",fontsize=8.6,frameon=False)
fig.savefig(root/"cnrm.png",dpi=175,facecolor="white")

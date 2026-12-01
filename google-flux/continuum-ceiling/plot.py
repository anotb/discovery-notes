"""Draw the continuously evolved vacuum, digital snapshots and their time-uniform ceiling."""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE/"check_ground"))
from ground import geometry


def main():
    lengths, event=geometry()
    h=np.diag(14*np.array(lengths)/5)
    ix=np.arange(64)
    for i in range(6):
        h[ix,ix^(1<<i)]=-1
    e,V=np.linalg.eigh(h)
    r=np.tan(.17868203085819057/2)
    psi=np.array([r**i.bit_count()/(1+r*r)**3 for i in range(64)])
    times=np.linspace(0,2.7,601)
    model=V@(np.exp(-1j*e[:,None]*times)*(V.T@psi)[:,None])
    p=(abs(model[event,:])**2).sum(axis=0)
    angle=.3
    phase=np.exp(-1j*angle*14*np.array(lengths)/5)
    circuit=psi.astype(complex)
    digital=[]
    for step in range(10):
        digital.append(float(sum(abs(circuit[event])**2)))
        for i in range(6):
            circuit=np.cos(angle)*circuit+1j*np.sin(angle)*circuit[ix^(1<<i)]
        circuit*=phase
    assert abs(digital[-1]-.0143820352)<2e-10 and abs(p[-1]-.00001137885)<1e-10
    fig,ax=plt.subplots(figsize=(9.0,4.8))
    fig.subplots_adjust(left=.12,right=.96,bottom=.2,top=.82)
    fig.suptitle("A path across the vacuum in the 17-link model",x=.12,y=.96,ha="left",fontsize=17,weight="bold")
    ax.plot(times,100*p,c="#315f82",lw=1.8,label="Continuous Hamiltonian")
    ax.axhline(100*.000022352370406611,c="#315f82",ls="--",lw=1,label="Continuous all-time supremum")
    ax.plot(np.arange(10)*angle,100*np.array(digital),"o",c="#b1592e",ms=5.5,label="Nine-step digital circuit")
    ax.set_yscale("log")
    ax.set_xlim(-.065,2.85)
    ax.set_xticks(np.arange(10)*angle)
    ax.set_yticks([.0001,.001,.01,.1,1], ["0.0001%","0.001%","0.01%","0.1%","1%"])
    ax.set_ylim(.00007,3)
    ax.set_ylabel("Probability of a connected path")
    ax.set_xlabel("Evolution time")
    ax.grid(axis="y",color="#d5dadc",lw=.55)
    ax.spines[["top","right"]].set_visible(False)
    ax.legend(loc="center right",frameon=False,fontsize=9)
    fig.text(.12,.045,"No-string preparation, λ = 0 and hE = 1.4. Both curves are noiseless predictions.",fontsize=9,color="#444")
    fig.savefig(HERE/"continuum-ceiling.png",dpi=175)


if __name__=="__main__":
    main()

"""Distance-three per-cycle replay on the 2025 colour-code paper's plotted durations.

Install NumPy. Pass the distance-three results.json.
"""
import argparse
import json
from pathlib import Path
import numpy as np

ROUNDS=np.arange(5,30,2)
ANCHORS=("neural_network_decoder_even_odd","neural_network_decoder")
N=50000


def rate(counts):
    """Ordinary least-squares fit of fidelity F(r)=A exp(k r) with free A."""
    y=1-2*counts/N
    k=np.polyfit(ROUNDS,np.log(y).reshape(-1,len(ROUNDS)).T,1)[0]
    k=k.reshape(y.shape[:-1])
    for _ in range(8):
        power=np.exp(k[...,None]*ROUNDS)
        amplitude=np.sum(y*power,axis=-1)/np.sum(power**2,axis=-1)
        predicted=amplitude[...,None]*power
        w=predicted*predicted
        x_bar=np.sum(w*ROUNDS,axis=-1)/np.sum(w,axis=-1)
        dx=ROUNDS-x_bar[...,None]
        k+=np.sum(dx*predicted*(y-predicted),axis=-1)/np.sum(w*dx**2,axis=-1)
    return -.5*np.expm1(k)*100


def parse(rows,anchor):
    cells=[]
    for patch in ("d3_east","d3_north","d3_west"):
        for basis in "XZ":
            for r in ROUNDS:
                name=f"dataset_3/{patch}/{basis}/r{r:02d}"
                base,rescues,regressions,wrapper=rows[name][anchor]
                assert base-rescues+regressions==wrapper
                both=base-rescues
                cells.append([N-both-rescues-regressions,rescues,regressions,both])
    return np.array(cells).reshape(6,len(ROUNDS),4)


def run(file,repeats):
    source=json.loads(Path(file).read_text())
    rows={r["run"]:r for r in source["rows"]}
    assert len(rows)==90
    out={}
    for anchor in ANCHORS:
        cells=parse(rows,anchor)
        base=cells[...,1]+cells[...,3]
        wrapper=cells[...,2]+cells[...,3]
        r0=rate(base);r1=rate(wrapper)
        grouped=np.array([r[anchor] for key,r in rows.items() if key.endswith('/X/r20')])
        assert len(grouped)==3
        b,g,a,h=grouped.sum(axis=0).tolist()
        all_counts=np.array([r[anchor] for r in rows.values()]).sum(0)
        total=int(all_counts[1]-all_counts[2])
        pooled0=rate(base.reshape(3,2,len(ROUNDS)).mean(1))
        pooled1=rate(wrapper.reshape(3,2,len(ROUNDS)).mean(1))
        boot=[]
        boot_pool=[]
        boot_patch=[]
        boot_before=[]
        boot_after=[]
        rng=np.random.default_rng(20251202)
        for offset in range(0,repeats,200):
            draws=rng.multinomial(N,cells/N,size=(min(200,repeats-offset),6,len(ROUNDS)))
            e0=rate(draws[...,1]+draws[...,3]);e1=rate(draws[...,2]+draws[...,3])
            boot.extend((e1-e0).mean(-1))
            by_basis=draws.reshape(-1,3,2,len(ROUNDS),4)
            pooled=by_basis.mean(2)
            ebp=rate(pooled[...,1]+pooled[...,3])
            ewp=rate(pooled[...,2]+pooled[...,3])
            pp=ewp-ebp
            boot_before.extend(ebp.mean(-1))
            boot_after.extend(ewp.mean(-1))
            boot_pool.extend(pp.mean(-1))
            boot_patch.extend(pp.tolist())
        q=np.quantile(boot,[.025,.975])
        out[anchor]=dict(
            figure_pooled=dict(before_percent=pooled0.mean(),after_percent=pooled1.mean(),
                               change_pp=(pooled1-pooled0).mean(),paired_interval=np.quantile(boot_pool,[.025,.975]).tolist(),
                               patch_before_percent=pooled0.tolist(),patch_after_percent=pooled1.tolist(),
                               before_interval_percent=np.quantile(boot_before,[.025,.975]).tolist(),
                               after_interval_percent=np.quantile(boot_after,[.025,.975]).tolist(),
                               by_patch_change_pp=(pooled1-pooled0).tolist(),
                               by_patch_95_pp=np.quantile(boot_patch,[.025,.975],axis=0).T.tolist()),
            grid_shots=6*len(ROUNDS)*N, before=int(base.sum()),after=int(wrapper.sum()),
            net=int(base.sum()-wrapper.sum()),rate_before_percent=float(r0.mean()),
            rate_after_percent=float(r1.mean()),delta_pp=float((r1-r0).mean()),
            pair_bootstrap_95_pp=q.tolist(),rates_by_patch_xz_percent_before=r0.reshape(3,2).tolist(),
            rates_by_patch_xz_percent_after=r1.reshape(3,2).tolist(),
            x_round20=dict(shots=3*N,before=b,rescues=g,regressions=a,after=h,net=g-a,
            share_all_net=(g-a)/total,net_without=total-(g-a)))
    return out


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument("results",type=Path)
    parser.add_argument("--repeats",type=int,default=30000)
    args=parser.parse_args()
    print(json.dumps(run(args.results,args.repeats),indent=2))

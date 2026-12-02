"""Re-fit the 2025 Fig 2c cycle grid to each acquisition and basis separately."""
import argparse
import json
from pathlib import Path
import numpy as np
from fit import fit

ROUNDS=np.arange(5,30,2)
def run(path,simulations):
    rows = []
    for counts in json.loads(Path(path).read_text()):
        dataset, patch, basis, duration = counts["run"].split("/")
        assert patch == "d5"
        rows.append(dict(dataset=dataset, basis=basis, rounds=int(duration[1:]), counts=counts))
    rows.sort(key=lambda row: (row["dataset"], row["basis"], row["rounds"]))
    # 2025 Figure 2c shows thirteen odd cycle counts from 5 through 29.
    chosen=[r for r in rows if r['rounds'] in ROUNDS]
    assert [(r['dataset'],r['basis'],r['rounds']) for r in chosen]==[
        (f'dataset_{i}', b, int(j)) for i in range(4) for b in 'XZ' for j in ROUNDS]
    assert all(r['counts']['shots']==50000 for r in chosen)
    cells=[]
    n=50000
    for r in chosen:
        d=r['counts']; both_wrong=d['calibrated']-d['rescues']
        assert d['hybrid']==both_wrong+d['regressions']
        cells.append((n-both_wrong-d['rescues']-d['regressions'],d['rescues'],d['regressions'],both_wrong))
    cells=np.array(cells).reshape(8,len(ROUNDS),4)
    def rates(wrong,log=False,weights=False):
        return 100*fit(1-2*wrong/n,n,cycles=ROUNDS,log_fit=log,weights=weights)[0]
    old=cells[...,1]+cells[...,3]
    new=cells[...,2]+cells[...,3]
    def informative(k):
        return np.array([r['counts'][k] for r in chosen]).reshape(8,len(ROUNDS))
    causal=json.loads(Path(__file__).with_name('causal-2025.json').read_text())
    neural=np.array([r['errors'] for r in causal]).reshape(2,len(ROUNDS))
    assert all((r['basis'],r['rounds'])==(b,int(t)) for r,(b,t) in zip(causal,[(b,t) for b in 'XZ' for t in ROUNDS],strict=True))
    for name,wrong in [('Simplex',old),('Combined',new),('SI1000',informative('si')),('Neural even/odd',informative('neural')),('Causal neural, dataset 3 only',neural)]:
        e=rates(wrong)
        print(name,'mean % per cycle',e.mean(),'by dataset X/Z average',e.reshape(-1,2).mean(1))
    print('Mean change, pp',np.mean(rates(new)-rates(old)))
    print('Sensitivity: weighted log fit difference, pp',np.mean(rates(new,True,True)-rates(old,True,True)))
    print('Decisions on the plotted grid',int(old.sum()),int(new.sum()),'rescues',int(cells[...,1].sum()),'regressions',int(cells[...,2].sum()))
    print('Dataset 3 on plotted grid, Simplex, combined, causal neural errors',old[-2:].sum(),new[-2:].sum(),neural.sum())
    rng=np.random.default_rng(20251201)
    boot=[]
    for start in range(0,simulations,100):
        size=min(simulations-start,100)
        joint=rng.multinomial(n,cells/n,size=(size,8,len(ROUNDS)))
        eb=rates(joint[...,1]+joint[...,3]);ew=rates(joint[...,2]+joint[...,3])
        boot.extend(np.mean(ew-eb,axis=-1))
    print('95% paired bootstrap interval, median and upper, pp',np.quantile(boot,[.025,.5,.975]))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('results',type=Path)
    p.add_argument('--repeats',type=int,default=20000)
    args=p.parse_args()
    run(args.results,args.repeats)

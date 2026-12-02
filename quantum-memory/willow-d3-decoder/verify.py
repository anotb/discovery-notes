"""Recount signed prediction changes from all 4,500,000 held-out shots."""
from pathlib import Path
import json
import numpy as np
from scipy.stats import binomtest

HERE=Path(__file__).resolve().parent


def row(packed):
    assert packed.dtype==np.uint8 and packed.shape==(50000,) and (packed<128).all()
    bits=np.unpackbits(packed[:,None],axis=1,bitorder='little').astype(bool)
    bad=bits!=bits[:,:1]
    values=[]
    for before,after in ((1,2),(3,4)):
        rescues=bad[:,before]&~bad[:,after]
        regressions=~bad[:,before]&bad[:,after]
        values.extend(int(v) for v in (bad[:,before].sum(),rescues.sum(),regressions.sum(),bad[:,after].sum()))
    values.extend([int(bad[:,5].sum()),int(bad[:,6].sum())])
    return np.array(values)


def groups(run):
    _,patch,basis,duration=run.split('/')
    names=['all',patch,basis,patch+'_'+basis]
    names.append('X/r03' if (basis,duration)==('X','r03') else 'other')
    if duration not in ('r03','r20'):names.append('paper durations')
    return names


def main():
    with np.load(HERE/'decisions.npz') as data:
        results={k:row(data[k]) for k in data}
    assert len(results)==90
    keys=sorted(set(name for run in results for name in groups(run)))
    sums={name:np.sum([r for k,r in results.items() if name in groups(k)],axis=0) for name in keys}
    assert sums['all'].tolist()==[949634,84022,71750,937362,943203,85340,75413,933276,979638,960517]
    for name,(base,fix,regress,end,held,fix2,regress2,end2,simplex,map_) in sums.items():
        print(f'{name:16}: {base} -> {end} ({fix-regress:+}); held-out neural {held} -> {end2} ({fix2-regress2:+})')
    for i in (0,4):
        b,f,r,e=sums['all'][i:i+4]
        ci=binomtest(int(f),int(f+r)).proportion_ci()
        gains=[int(v[i+1]-v[i+2]) for v in results.values()]
        print('rescues',f,'regressions',r,'relative reduction',1-e/b,
              'positive/tied/negative runs',sum(x>0 for x in gains),gains.count(0),sum(x<0 for x in gains),
              'leave-one-run net range',(f-r-max(gains),f-r-min(gains)),
              'changed-shot rescue fraction CI',tuple(ci))
    assert sums['paper durations'][0]-sums['paper durations'][3]==7334
    assert sums['paper durations'][4]-sums['paper durations'][7]==4699
    print('All 90 basis/patch/duration groups checked.')


if __name__=='__main__':main()

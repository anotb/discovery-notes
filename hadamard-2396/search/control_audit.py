"""Replay the length-11 positive controls and independently screen relative pairs with CPU bitsets."""

import argparse
from collections import Counter
from itertools import combinations_with_replacement, product
import json
from pathlib import Path

import numpy as np

from join import ROOT, catalogue, choose_splits, paf, unpack, canonical


def verify_matrix(rows):
    p=len(rows[0])
    assert len(rows)==4 and np.isin(rows,[-1,1]).all()
    assert np.all(sum(paf(row,np.arange(1,p//2+1)) for row in rows)==0)
    i=np.arange(p)
    def circ(row): return row[(i[None,:]-i[:,None])%p].astype(np.int64)
    a,b,c,d=map(circ,rows)
    r=np.eye(p,dtype=np.int64)[::-1]
    mat=np.block([[a,b@r,c@r,d@r],[-b@r,a,-d.T@r,c.T@r],
                  [-c@r,d.T@r,a,-b.T@r],[-d@r,-c.T@r,b.T@r,a]])
    assert np.isin(mat,[-1,1]).all() and np.array_equal(mat@mat.T,4*p*np.eye(4*p,dtype=np.int64))


def control():
    source=['++--------+','++-+-++-+-+','++-++--++-+','+-++----++-']
    sage=[np.array([1 if x=='+' else -1 for x in v]) for v in source]
    verify_matrix(sage)
    dirs=[ROOT/'runs/control']
    ac,_,items,g=catalogue(11,dirs)
    spectrum={canonical(v) for v in ac}
    residue=np.array([pow(g,i,11) for i in range(5)])
    assert all(canonical(paf(w,residue)) in spectrum for w in sage)
    out=next((ROOT/'runs/control_join').glob('*/result.json'))
    verify_matrix([np.asarray(row) for row in json.loads(out.read_text())['solution']])
    # Additional control tests the fixed-Paley construction specifically.
    first=unpack(11,[1,0],1)
    remainder=[(unpack(11,[1,0,10,0,5],14),1),(unpack(11,[1,0,9,1,0],15),5),
               (unpack(11,[1,0,9,1,0],15),2)]
    verify_matrix([first]+[r[np.arange(11)*s%11] for r,s in remainder])
    print('Sage H(44), four matching individual profiles, free-join H(44), and fixed-Paley H(44) passed.')


def bitset_audit():
    p=599; n=p//2; cap=4*p; mask=(1<<n)-1
    ac,lower,items,_=catalogue(p,[ROOT/'runs/cubic',ROOT/'runs/quartic'])
    order=np.argsort(-lower,axis=1).tolist()
    thresholds=(cap-lower).tolist()
    ans={}
    sizes=Counter(r[2] for r in items)
    pairs=sorted({c for split in choose_splits(p,sizes).values() for c in split})
    expected=next((ROOT/'runs/join599').glob('*/result.json'))
    gpu=json.loads(expected.read_text())['stats']
    for u,v in pairs:
        indices1=[i for i,x in enumerate(items) if x[2]==u]
        indices2=[i for i,x in enumerate(items) if x[2]==v]
        tried=0;kept=0
        for j in indices2:
            # For each threshold collect every frequency at which row j is admissible.
            possible=[0]*(cap+1)
            for t,bound in enumerate(lower[j]):
                possible[bound] |= 1<<t
            for k in range(1,cap+1): possible[k]|=possible[k-1]
            for i in indices1:
                if u==v and i>j: continue
                relative=mask
                for t in order[i]:
                    allowed=possible[thresholds[i][t]]
                    relative &= (allowed>>t)|((allowed<<(n-t))&mask)
                    if relative==0: break
                kept+=relative.bit_count()
                tried+=n
        key=f'{u}_{v}';ans[key]=[tried,kept]
        assert ans[key]==gpu[key], (key,ans[key],gpu[key])
    result={'pair_types':len(pairs),'tested_relative_pairs':sum(t for t,k in ans.values()),
            'admissible_relative_pairs':sum(k for t,k in ans.values()),
            'all_cuda_counts_match':True}
    (ROOT/'cpu_pair_audit.json').write_text(json.dumps(result,indent=2)+'\n')
    print(result)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--audit599',action='store_true')
    args=parser.parse_args()
    control()
    if args.audit599: bitset_audit()

"""Look for an exact Paley-plus-three GS tuple among saved polynomial candidates."""

from collections import defaultdict
from itertools import permutations, product
import argparse
import json
from pathlib import Path

import numpy as np

from character_search import patterns
from join import canonical, generator, paf, unpack


def search(p,folders):
    g=generator(p);n=p//2
    shifts=np.array([pow(g,t,p) for t in range(n)])
    blocks=defaultdict(dict)
    for folder in folders:
        for f in folder.glob(f'p{p}-*.json'):
            for coef,mask,m,possible in json.loads(f.read_text())['accepted']:
                if not possible: continue
                r=unpack(p,coef,mask)
                v=paf(r,shifts)
                blocks[m].setdefault(canonical(v),(v,coef,mask))
    first=unpack(p,[1,0],1)
    assert all(paf(first,shifts)==-1)
    work=0
    for t in patterns(p):
        if t[0]!=1 or any(not blocks[s] for s in t[1:]): continue
        a,b,c=min(permutations(t[1:]),key=lambda x:len(blocks[x[0]])*len(blocks[x[1]]))
        for (A,aco,am),(B,bco,bm) in product(blocks[a].values(),blocks[b].values()):
            for j in range(n):
                work+=1
                needed=1-A-np.roll(B,j)
                C=blocks[c].get(canonical(needed))
                if C is None:continue
                cv,cco,cm=C
                k=next(k for k in range(n) if np.array_equal(np.roll(cv,k),needed))
                rows=[first]+[unpack(p,co,ms)[np.arange(p)*pow(g,-r,p)%p]
                              for co,ms,r in ((aco,am,0),(bco,bm,j),(cco,cm,k))]
                assert not np.any(sum(paf(w,np.arange(1,n+1)) for w in rows))
                return {'p':p,'solution':[w.tolist() for w in rows],'relative_pairs_tested':work}
    return {'p':p,'solution':None,'eligible_types_by_abs_row_sum':{s:len(v) for s,v in blocks.items() if v},
            'relative_pairs_tested':work}


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--prime',type=int,default=599)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('dirs',type=Path,nargs='+')
    a=p.parse_args()
    r=search(a.prime,a.dirs)
    a.out.write_text(json.dumps(r,indent=2)+'\n')
    print(a.prime,'compatible rows',r.get('eligible_types_by_abs_row_sum'),'exact solution',r['solution'] is not None)

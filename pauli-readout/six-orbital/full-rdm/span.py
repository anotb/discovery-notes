"""Spin-resolved RDM matrices and local measurement check, using CAR signs."""
from collections import defaultdict,Counter
from itertools import combinations,combinations_with_replacement
from functools import lru_cache
from pathlib import Path
import os
os.environ.update(OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",OMP_NUM_THREADS="1")
import numpy as np
from scipy.linalg import qr
from flint import fmpq_mat
import json,time
ROOT=Path(__file__).resolve().parent
BASE=json.loads((ROOT.parent/"all-fillings/settings.json").read_bytes())
def ladder(s,src,dst):
    sign=1
    for p in src:
        m=1<<p
        if not s&m:return None,0
        sign*=(-1)**((s&(m-1)).bit_count());s^=m
    for p in reversed(dst):
        m=1<<p
        if s&m:return None,0
        sign*=(-1)**((s&(m-1)).bit_count());s^=m
    return s,sign
def rq(A):return fmpq_mat([[int(c) for c in r] for r in A.tolist()])
def piv(A):
    if not A.size:return []
    _,r,p=qr(A.astype(float),mode="economic",pivoting=True);return list(map(int,p[:np.sum(abs(r.diagonal())>1.e-8)]))

class Family:
    def __init__(self,n,states,pairspaces):
        self.n=n;self.states=states
        vals=defaultdict(lambda:defaultdict(dict));S=set(states)
        for pairs in pairspaces:
            for i,(a,b) in enumerate(combinations_with_replacement(pairs,2)):
                x=sum(1<<p for p in set(a)^set(b))
                for phase in (0,1) if a!=b else (0,):
                    key=(a,b,phase)
                    for s in states:
                        t=s^x
                        if t not in S or t<s:continue
                        out,u=ladder(s,b,a); twin,v=ladder(s,a,b)
                        assert (not u or t==out) and (not v or t==twin)
                        value=v-u if phase else u+v
                        if value:vals[(x,phase)][key][s]=value
        self.blocks={}
        for (x,phase),cols in sorted(vals.items()):
            rows=[s for s in states if (s^x) in S and (s^x)>=s];keys=list(cols)
            H=np.array([[cols[k].get(s,0) for k in keys] for s in rows],dtype=np.int16)
            self.blocks[x,phase]=(rows,keys,H)
    @lru_cache(maxsize=150000)
    def patterns(self,x,phase,b):
        xyz=sum(1<<i for i,c in enumerate(b) if c in "XY")
        y=sum(1<<i for i,c in enumerate(b) if c=="Y")&x
        if x&~xyz or y.bit_count()%2!=phase:return {}
        zs=((1<<self.n)-1)^xyz;groups=defaultdict(list)
        for i,s in enumerate(self.blocks[x,phase][0]):
            sign=((y&s).bit_count()+y.bit_count()//2)%2
            groups[s&zs].append(-(i+1) if sign else i+1)
        return {tuple(v):t for t,v in groups.items()}
    def assess(self,settings,exact=True,want_scores=False):
        missing=Counter(); dims=Counter();miss_terms=[];bad_blocks={};recipes=defaultdict(list)
        for (x,phase),(rows,keys,H) in self.blocks.items():
            opts={}
            for i,b in enumerate(settings):
                for g,t in self.patterns(x,phase,b).items():opts.setdefault(g,(i,t))
            groups=list(opts);A=np.zeros((len(rows),len(groups)),dtype=np.int8)
            for i,g in enumerate(groups):
                rr=np.array(g,dtype=np.int16);A[abs(rr)-1,i]=np.sign(rr)
            pc=piv(A);B=A[:,pc];pr=piv(B.T)
            if exact:
                Y=rq(H);dims[phase]+=Y.rank()
                if pc:
                    coeff=rq(B[pr]).solve(rq(H[pr]));res=Y-rq(B)*coeff
                    if res.rank(): assert rq(A).rank()==len(pc)
                else:res=Y
                deficit=res.rank()
                if deficit:miss_terms.extend(k for j,k in enumerate(keys) if any(res[i,j] for i in range(len(rows))))
                if want_scores and not deficit:
                    for j,k in enumerate(keys):
                        for ii,gi in enumerate(pc):
                            c=coeff[ii,j]
                            if c:
                                setting,t=opts[groups[gi]]
                                recipes[k].append((setting,x,t,c))
            else:
                res=H if not pc else H-B@np.linalg.solve(B[pr].astype(float),H[pr].astype(float))
                deficit=np.linalg.matrix_rank(res,tol=1e-7) if np.max(abs(res))>1e-7 else 0
            if deficit:bad_blocks[(x,phase)]=int(deficit)
            missing[phase]+=int(deficit)
        return dict(missing=dict(missing),dimensions=dict(dims),individual_failing=miss_terms,bad_blocks=bad_blocks,recipes=recipes)
def f12():
    states=[s for s in range(4096) if (s&63).bit_count()==(s>>6).bit_count()==2]
    return Family(12,states,[list(combinations(range(6),2)),list(combinations(range(6,12),2)),[(i,j) for i in range(6) for j in range(6,12)]])
def f6(twobody):
    return Family(6,[s for s in range(64) if s.bit_count()==2],[list(combinations(range(6),2)) if twobody else [(i,) for i in range(6)]])
if __name__=="__main__":
    t=time.perf_counter();f=f12();r=f.assess(BASE)
    from collections import Counter
    broken=Counter((p[-1],sum(z>=6 for z in p[0])) for p in r["individual_failing"])
    print(r["missing"],r["dimensions"],len(r["individual_failing"]),broken,"time",time.perf_counter()-t)
    print("See baseline.json.gz for a frozen list of each individually unrecoverable coordinate.")

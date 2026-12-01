import os
os.environ.update(OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",MKL_NUM_THREADS="1")
from collections import Counter
from functools import lru_cache
from fractions import Fraction
from pathlib import Path
from math import lcm
import argparse,json,time
import numpy as np
from scipy.linalg import qr
from flint import fmpq_mat,fmpz_mat
from family import blocks,PARAMETERS

HERE=Path(__file__).resolve().parent
ORIGINAL=json.loads((HERE/"settings.json").read_bytes())[:11]
BLOCKS=blocks()
def rq(A):return fmpq_mat([[int(c) for c in row] for row in A.tolist()])
def pivot(A):
    if A.shape[1]==0:return []
    _,r,p=qr(A.astype(float),mode="economic",pivoting=True)
    return list(map(int,p[:np.count_nonzero(abs(r.diagonal())>1.e-8)]))
@lru_cache(maxsize=80000)
def native(x,b):
    xm=sum(1<<i for i,ch in enumerate(b) if ch in "XY")
    ym=sum(1<<i for i,ch in enumerate(b) if ch=="Y")
    if x&~xm or (x&ym).bit_count()%2:return ()
    inds={}
    for i,s in enumerate(BLOCKS[x][0]):
        t=s&~xm;sgn=(s&x&ym).bit_count()%2^(x&ym).bit_count()//2%2
        inds.setdefault(t,[]).append(-(i+1) if sgn else i+1)
    return tuple(tuple(v) for v in inds.values())
def A_block(x,settings):
    patterns={g for b in settings for g in native(x,b)}
    A=np.zeros((len(BLOCKS[x][0]),len(patterns)),dtype=np.int8)
    for j,g in enumerate(sorted(patterns)):
        rr=np.fromiter(g,dtype=np.int16);A[abs(rr)-1,j]=np.sign(rr)
    return A

def add_constraints(rational,cols,target):
    echelon,rank=rational.rref()
    for i in range(rank):
        q=[echelon[i,j] for j in range(len(cols))]
        d=lcm(*(int(x.q) for x in q))
        row=[0]*len(PARAMETERS)
        for j,val in zip(cols,q):row[j]=int(val*d)
        target.append(row)

def evaluate(settings,exact,provide_example=False,selected_blocks=None):
    total_c=[];missing_c=[];local=Counter();unseen=set();best=None
    for x,(rows,cols,H) in BLOCKS.items():
        if selected_blocks is not None and x not in selected_blocks:continue
        A=A_block(x,settings);pc=pivot(A);bas=A[:,pc];pr=pivot(bas.T)
        if not exact:
            R=H if not pc else H-bas@np.linalg.solve(bas[pr,:].astype(float),H[pr,:].astype(float))
            if R.size and np.max(abs(R))>1.e-7:
                local[x]=int(np.linalg.matrix_rank(R,tol=1.e-7))
            continue
        Q=rq(H);add_constraints(Q,cols,total_c)
        if pc:
            M=rq(bas[pr,:]);B=rq(bas); coefficients=M.solve(rq(H[pr,:]))
            R=Q-B*coefficients; assert len(pc)==rq(A).rank()
        else:R=Q
        bad=R.rank()
        if bad:
            local[x]=bad;add_constraints(R,cols,missing_c)
            for j,jj in enumerate(cols):
                if any(R[i,j] for i in range(len(rows))):unseen.add(jj)
            if provide_example:
                for i,s in enumerate(rows):
                    targets=[j for j in range(len(cols)) if R[i,j]]
                    if not targets:continue
                    jj=cols[targets[0]]
                    if pc:
                        weights=M.transpose().solve(rq(bas[i:i+1,:].T))
                        coeff={rows[k]:-Fraction(str(weights[z,0])) for z,k in enumerate(pr) if weights[z,0]}
                        coeff[s]=coeff.get(s,0)+1
                    else:coeff={s:Fraction(1)}
                    key=(len(coeff),len(PARAMETERS[jj]),x)
                    if best is not None and key>=best[0]:continue
                    wr=[(rows.index(state),val) for state,val in coeff.items() if val]
                    assert all(sum(v*int(A[r,j]) for r,v in wr)==0 for j in range(A.shape[1]))
                    contrast=sum(v*int(H[r,targets[0]]) for r,v in wr)/2
                    assert contrast
                    best=(key,dict(flip=x,param=PARAMETERS[jj],contrast=str(contrast),elements=[
                        dict(ket=r,bra=r^x,weight=str(v)) for r,v in coeff.items() if v]))
                    if key[0]==1:break
    if not exact:return local
    full=fmpz_mat(total_c).rank();deficit=fmpz_mat(missing_c).rank() if missing_c else 0
    return dict(parameters=len(PARAMETERS),projected_rank=full,missing_rank=deficit,intersection=full-deficit,
                failing_parameters=[PARAMETERS[i] for i in sorted(unseen)],individual_pass=len(PARAMETERS)-len(unseen),
                failing_blocks=dict(local),nblocks=len(BLOCKS),witness=best[1] if best else None)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("filename",nargs="?");p.add_argument("--out",type=Path);p.add_argument("--examples",action="store_true");args=p.parse_args()
    settings=json.loads(Path(args.filename).read_bytes()) if args.filename else ORIGINAL
    t=time.perf_counter();result=evaluate(settings,True,args.examples)
    result["seconds"]=time.perf_counter()-t
    print({k:(len(v) if k in ("failing_parameters","failing_blocks") else v) for k,v in result.items()})
    if args.out:args.out.write_text(json.dumps(result,indent=2)+"\n")

"""Construct positive rational spectra sharing the same first six block averages."""
from fractions import Fraction as F
from pathlib import Path
import json
import numpy as np
from scipy.optimize import linprog
from scipy.linalg import qr
from scipy.sparse import csr_matrix
from shared import check_shared


def solve_exact(columns, right):
    n=len(right)
    A=[list(entries)+[rhs] for entries,rhs in zip(zip(*columns),right)]
    for i in range(n):
        j=next(j for j in range(i,n) if A[j][i]);A[i],A[j]=A[j],A[i]
        A[i]=[v/A[i][i] for v in A[i]]
        for j in range(n):
            if j!=i:
                t=A[j][i]
                A[j]=[v-t*w for v,w in zip(A[j],A[i])]
    return [row[-1] for row in A]


def generate(y,observed):
    same=True
    points=[F(k,400) for k in range(1,399)]+[F('0.995012479192')]
    points=sorted(set(points))
    z=np.array(list(map(float,points)));n=len(z)
    series=np.vstack((np.zeros(n),np.cumsum(z[None,:]**np.arange(39)[:,None],axis=0)))
    target=(series[38]+series[39])/2
    # Both constructions use one shared first mean. Five exact moment
    # identities force the five increments, hence all six means, to match.
    constraints=[];rhs=[]
    for j in range(6):
        a=np.r_[1.,series[j],np.zeros(n)]
        constraints += [a,-a]
        rhs += [float(y[j])+.09999,-float(y[j])+.09999]
    cost=(-np.log(z)-(1-z))/(1-z)**2
    for aa,bb in [(cost,np.zeros(n)),(np.zeros(n),cost)]:
        constraints.append(np.r_[-1.,aa,bb]);rhs.append(-.002)
    moments=[z**k for k in range(5)]
    if same:
        moments.append(1/(1-z))
        constraints.append(np.r_[1.,moments[-1],np.zeros(n)]);rhs.append(2*float(y[-1])-.00001)
    # Given equilibrium E=a+sum(w/(1-z)), the mean in year n+1 is
    # E - sum[25*w*(1-q)*q**n/(1-z)**2], q=z**(1/25).
    q=z**(1/25)
    annual=1/(1-z)-25*(1-q)*q**np.arange(150)[:,None]/(1-z)**2
    for coeff,obs in zip(annual,observed):
        diff=np.r_[0.,coeff,-coeff]
        constraints.extend([diff,-diff])
        rhs.extend([.00998,.00998])
        for aa,bb in [(coeff,np.zeros(n)),(np.zeros(n),coeff)]:
            val=np.r_[1.,aa,bb]
            constraints.extend([val,-val]);rhs.extend([obs+.49998,-obs+.49998])
    equal=np.array([np.r_[0.,m,-m] for m in moments])
    fit=linprog(np.r_[0.,target,-target],A_ub=csr_matrix(constraints),b_ub=rhs,
                A_eq=csr_matrix(equal),b_eq=np.zeros(len(moments)),
                bounds=[(None,None)]+[(0,None)]*(2*n),method='highs-ds',
                options={'dual_feasibility_tolerance':1e-9,'primal_feasibility_tolerance':1e-9})
    if not fit.success:
        return None
    supports=np.flatnonzero(fit.x[1:]>1e-8)
    # Pick a well-conditioned independent subset of columns. All equalities
    # hold over the rationals after we solve for this subset from the others.
    columns=[]
    for i in supports:
        zz=points[i%n]; sign=1 if i<n else -1
        vec=[zz**j for j in range(5)]
        if same:vec.append(1/(1-zz))
        columns.append([v*sign for v in vec])
    floating=np.asarray(columns,dtype=float).T
    _,_,order=qr(floating/np.max(np.abs(floating),axis=1)[:,None],pivoting=True)
    m=len(moments);dependent=order[:m];free=order[m:]
    w=[F(0)]*len(supports)
    for ix in free:w[ix]=F(f'{fit.x[1+supports[ix]]:.13f}')
    residual=[-sum(w[ix]*columns[ix][j] for ix in free) for j in range(m)]
    solved=solve_exact([columns[ix] for ix in dependent],residual)
    for ix,mass in zip(dependent,solved):w[ix]=mass
    assert min(w)>0
    atoms=[[],[]]
    for ix,idx in enumerate(supports):atoms[int(idx>=n)].append([str(points[idx%n]),str(w[ix])])
    item=dict(intercept=str(F(f'{fit.x[0]:.12f}')),spectra=atoms)
    result=check_shared(y,item,same)
    print('same' if same else 'free',result['gap'],result['equilibrium'],flush=True)
    return item


if __name__=='__main__':
    base=Path(__file__).resolve().parent
    data=json.loads((base/'certificates.json').read_text())
    import sys
    sys.path.insert(0,str(base.parent))
    from source.longrun_source import annual_anomalies
    observed=annual_anomalies(end_year=150)
    out={}
    for model,row in data.items():
        print(model,flush=True)
        item=out[model]=dict(first_six=row['first_six']);y=list(map(F,row['first_six']))
        item['pair']=generate(y,observed[model])
    (base/'annual-pairs.json').write_text(json.dumps(out,indent=1)+'\n')

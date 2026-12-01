# /// script
# requires-python = ">=3.12,<3.13"
# dependencies = ["numpy==2.5.5", "scipy==1.18.1", "python-flint==0.9.0", "numba==0.68.1", "llvmlite==0.50.0"]
# ///
"""Rigorous a posteriori layer contraction using local binary64 defects and suffix norms."""

import argparse
import math
import weakref
from functools import lru_cache
from pathlib import Path

from ball import acb, arb, ctx, np
import ball
from numba import njit

U=arb(1)/2**53
TINY=arb('1e-140')
DIRECT_MIXED=ball.mixed


@njit(fastmath=False,cache=True)
def mm(a,b):
    m,n=a.shape
    p=b.shape[1]
    c=np.zeros((m,p),np.complex128)
    for i in range(m):
        for k in range(n):
            coeff=a[i,k]
            for j in range(p):
                c[i,j]+=coeff*b[k,j]
    return c


@njit(fastmath=False,cache=True)
def squares(a):
    total=0.
    for z in a.flat:
        total+=z.real*z.real+z.imag*z.imag
    return total


def fb(x):
    s=squares(x)
    assert 0<=s<=2**60 and x.size<=2**18
    # No division or products of multiple input entries outside the
    # explicit binary64 operation loops occur in this norm estimate.
    return (arb(s).sqrt()*(1+8*x.size*U)+TINY).upper()


def gamma(k):
    assert k<=512
    return 12*(k+1)*U


def mul_bound(a, b, k):
    return gamma(k)*a*b + TINY


GAUGES=weakref.WeakKeyDictionary()
DOMINATOR=weakref.WeakKeyDictionary()


def geometry(state):
    """Prove upper bounds for each of the two isometry orientations."""
    if state in DOMINATOR:
        return geometry(DOMINATOR[state])
    if state in GAUGES:
        return GAUGES[state]
    op=[]
    c=state.center
    for t,raw in enumerate(state.a):
        if t==c:
            op.append(fb(raw))
            continue
        if t<c:
            mat=raw.reshape(-1,raw.shape[-1])
            lhs=np.ascontiguousarray(mat.conj().T)
            rhs=np.ascontiguousarray(mat)
        else:
            mat=raw.reshape(raw.shape[0],-1)
            lhs=np.ascontiguousarray(mat)
            rhs=np.ascontiguousarray(mat.conj().T)
        gram=mm(lhs,rhs)
        fg=fb(gram)
        gram-=np.eye(len(gram))
        dx=fb(gram)+mul_bound(fb(lhs),fb(rhs),lhs.shape[1])+2*U*(fg+arb(len(gram)).sqrt())+TINY
        op.append((1+dx).sqrt().upper())
    # Suffix matricization after each site. Before the orthogonality
    # centre bound its Frobenius norm; after the centre bound its 2-norm.
    f=[arb(1)]*len(op);spect=[arb(1)]*len(op)
    ret=arb(1)
    for i in reversed(range(len(op))):
        if i+1<=c:
            f[i]=spect[i]=ret
        else:
            spect[i]=ret
            f[i]=ret*arb(state.a[i].shape[-1]).sqrt()
        ret*=op[i]
    GAUGES[state]=(op,f,spect)
    return GAUGES[state]


@lru_cache(None)
def approx_phase(t):
    val=ball.phase(t)
    z=complex(val)
    return z,abs(val-acb(z)).upper()


def mixed(bra,ket,kind=None,ops=(),inverse=False):
    bo,bf,b2=geometry(bra)
    ko,kf,k2=geometry(ket)
    n=len(ket.a)
    inc=[0]*n;close=[[] for _ in range(n)]
    for j,(pts,v) in enumerate(ops):
        for p in pts:inc[p]|=1<<j
        close[max(pts)].append((1<<j,-v if inverse else v))
    E={0:np.ones((1,1),complex)}
    total=arb(0)
    for i,(bi,ki) in enumerate(zip(bra.a,ket.a)):
        B=[np.ascontiguousarray(bi[:,s,:].conj().T) for s in (0,1)]
        A=[np.ascontiguousarray(ki[:,s,:]) for s in (0,1)]
        bndB, bndA=bo[i], ko[i]
        eb=ea=arb(0)
        if kind=='X':
            eb=(2*U*sum(map(fb,B),arb(0))+TINY).upper()
            ea=(2*U*sum(map(fb,A),arb(0))+TINY).upper()
            B=[B[0]+B[1],B[0]-B[1]]
            A=[(A[0]+A[1])*0.5,(A[0]-A[1])*0.5]
            bndB*=arb(2).sqrt()
            bndA/=arb(2).sqrt()
        FA=list(map(fb,A));FB=list(map(fb,B))
        drop=sum(t for t,_ in close[i])
        nxt={};nfn={};local=arb(0)
        for code,m in E.items():
            fm=fb(m)
            for b in (0,1):
                s=code^(inc[i]*b)
                jump=s&~drop
                k=sum(-v if s&mask else v for mask,v in close[i])
                tmp=mm(B[b],m);ft=fb(tmp)
                out=mm(tmp,A[b]);fo=fb(out)
                er=eb*fm*bndA+(bndB+eb)*fm*ea
                er+=mul_bound(FB[b],fm,m.shape[0])*(bndA+ea)+mul_bound(ft,FA[b],tmp.shape[1])
                if k:
                    z,ze=approx_phase(k)
                    out*=z
                    er+=fo*(ze+gamma(1)*(1+ze))+TINY
                    fo=fb(out)
                if jump in nxt:
                    er+=2*U*(nfn[jump]+fo)+TINY
                    nxt[jump]+=out
                    nfn[jump]=fb(nxt[jump])
                else:
                    nxt[jump]=out;nfn[jump]=fo
                local+=er
        # Each fixed parity at the cut induces a unitary diagonal suffix
        # map, including the Walsh changes of basis in an X layer.
        tail=min((bf[i]*k2[i]).upper(),(b2[i]*kf[i]).upper())
        total+=local*tail
        E=nxt
    assert set(E)=={0}
    z=E[0].item()
    r=total.upper()
    return acb(arb(z.real,r),arb(z.imag,r))


def forward_residual(ix,g,f,k,ops,old_norm):
    if ix==0:
        # F0 has bond dimension one and F1 is shallow. A direct ball
        # contraction eliminates the square-root amplification of an otherwise
        # immaterial binary64 contraction error for this near-zero residual.
        with ctx.workprec(384):
            new=DIRECT_MIXED(g,g).real
            diff=old_norm+new-2*DIRECT_MIXED(g,f,k,ops).real
        return new,diff
    new=mixed(g,g).real
    return new,old_norm+new-2*mixed(g,f,k,ops).real


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--steps',type=int,default=4);p.add_argument('--cap',type=int,default=128)
    p.add_argument('--output',type=Path)
    p.add_argument('--order',choices=('column','order-none'),default='column')
    p.add_argument('--prune',action='store_true',help='Drop rotations outside the backwards observable support.')
    a=p.parse_args()
    assert np.finfo(np.float64).nmant==52 and 1.+2.**-53==1.
    if not __debug__:
        raise SystemExit('Run this verification with Python assertions enabled.')
    ball.mixed=mixed
    ball.forward_residual=forward_residual
    # Rounding the SVD is harmless, but the literal projection may have poor
    # gauge. Its unprojected parent dominates every corresponding site norm.
    ball.register_projection=lambda g,f:DOMINATOR.__setitem__(g,f)
    ball.OUTPUT_PREFIX='hybrid'
    ball.run(a.steps,a.cap,192,a.output,a.order,a.prune)

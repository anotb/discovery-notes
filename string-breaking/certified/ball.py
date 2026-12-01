# /// script
# requires-python = ">=3.12,<3.13"
# dependencies = ["numpy==2.5.5", "scipy==1.18.1", "python-flint==0.9.0"]
# ///
"""A posteriori probability certificate using complete complex-ball tensor contractions."""

import argparse
from copy import deepcopy
from functools import lru_cache
from hashlib import sha256
import json
import os
from pathlib import Path
import sys
import time

for name in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[name]='1'

import numpy as np
from flint import acb, acb_mat, arb, ctx, fmpq

HERE=Path(__file__).resolve().parent
OUTPUT_PREFIX='ball'
register_projection=lambda g,f: None
SRC=HERE.parent
sys.path.insert(0,str(SRC))
from simulate import State,parse_rotations,wire_order


@lru_cache(None)
def phase(numerator):
    return acb(0,arb(fmpq(numerator,10))).exp()


def mixed(bra,ket,kind=None,ops=(),inverse=False):
    """Treat each binary64 tensor entry as its exact dyadic rational."""
    n=len(ket.a)
    inc=[0]*n
    close=[[] for _ in range(n)]
    for h,(pts,num) in enumerate(ops):
        mask=1<<h
        for p in pts:
            inc[p]|=mask
        close[max(pts)].append((mask,-num if inverse else num))
    E={0:acb_mat([[1]])}
    for i,(bra_i,ket_i) in enumerate(zip(bra.a,ket.a)):
        B=[acb_mat(bra_i[:,b,:].conj().T.tolist()) for b in [0,1]]
        A=[acb_mat(ket_i[:,b,:].tolist()) for b in [0,1]]
        if kind=='X':
            B=[B[0]+B[1],B[0]-B[1]]
            A=[(A[0]+A[1])/2,(A[0]-A[1])/2]
        drop=sum(m for m,_ in close[i])
        nxt={}
        for state,M in E.items():
            for bit in [0,1]:
                s=state^(bit*inc[i])
                arg=sum(-theta if s&m else theta for m,theta in close[i])
                val=B[bit]*M*A[bit]
                if arg:
                    val*=phase(arg)
                dest=s & ~drop
                nxt[dest]=nxt[dest]+val if dest in nxt else val
        E=nxt
    assert set(E)=={0}
    return E[0][0,0]


def apply(state,kind,ops,inv=False):
    for pts,num in reversed(ops) if inv else ops:
        state.gate(pts,(-1 if inv else 1)*num/10,kind)


def norm2(s):
    return mixed(s,s).real


def forward_residual(ix,g,f,k,ops,old_norm):
    new=norm2(g)
    return new, old_norm+new-2*mixed(g,f,k,ops).real


def upper_sqrt(z):
    t=z.upper()
    assert t>=0
    return t.sqrt().upper()


def outward(x,up,digits=12):
    y=x*10**digits
    return int((y.upper().ceil() if up else y.lower().floor()).unique_fmpz())


def register_trial(digest,state):
    """Identify every in-memory trial by gauge, dimensions and little-endian IEEE bytes."""
    digest.update(np.array([state.center,len(state.a)],dtype='<i8').tobytes())
    for tensor in state.a:
        digest.update(np.array(tensor.shape,dtype='<i8').tobytes())
        digest.update(np.ascontiguousarray(tensor,dtype='<c16').tobytes())


def retained_layers(sequences,target):
    result=list(sequences)
    support=set(target)
    for i in reversed(range(len(result))):
        # All gates in this layer commute. Against the incoming
        # observable support, a disjoint gate cancels from U† O U.
        keep=[(p,v) for p,v in result[i] if set(p)&support]
        result[i]=keep
        support.update(q for p,_ in keep for q in p)
    return result


def run(steps,cap,prec,output=None,ordering='column',prune=False):
    ctx.prec=prec
    phase.cache_clear()
    tick=time.monotonic()
    raw=(SRC/'inputs/lgt49-t4-cap33.json').read_bytes()
    assert sha256(raw).hexdigest()=='0527cb5090dd5420a6169f0fc7b34394f0aac0c7aac686534ba9847ad7538541'
    cfg=json.loads(raw)
    assert cfg['params']['dt']=='1/10'
    if ordering=='order-none':
        assert sha256((SRC/'order-none.json').read_bytes()).hexdigest()=='4c3b2ec6630e4616a9691bdbc63b3412be63d3d29e917c35cdd0057348b59e9b'
    order=wire_order(cfg['qubit_links'],ordering)
    ops={t:sorted([(tuple(sorted(order.index(q) for q in pts)),v) for pts,v in seq],
                  key=lambda z:(len(z[0])>1,z[0])) for t,seq in parse_rotations(cfg).items()}
    assert all(type(n) is int for seq in ops.values() for _,n in seq)
    layers=list('X'+'ZX'*(steps-1))
    target=[order.index(q) for q in cfg['string_qubits']]
    sequences=[ops[k] for k in layers]
    if prune:
        sequences=retained_layers(sequences,target)
    F=[State([i in cfg['string_qubits'] for i in order],cap,1e-13)]
    trials=sha256()
    register_trial(trials,F[0])
    norms=[arb(1)]
    error=[]
    for ix,k in enumerate(layers):
        g=deepcopy(F[-1]);apply(g,k,sequences[ix])
        register_trial(trials,g)
        new,r=forward_residual(ix,g,F[-1],k,sequences[ix],norms[-1])
        error.append(upper_sqrt(r));norms.append(new);F.append(g)
        print('F',ix,k,'seconds',round(time.monotonic()-tick,2),'r',float(error[-1]),flush=True)
    g=deepcopy(F[-1])
    for site in target:
        g.a[site][:,0,:]=0
    register_projection(g,F[-1])
    register_trial(trials,g)
    # The terminal adjoint equals the literal projected state exactly. A
    # QR sweep is used only to construct the next, freely chosen trial MPS.
    p=norm2(g)
    gn=p
    corr=arb(0);cross=arb(0);delta=arb(0)
    for i in reversed(range(len(layers))):
        k=layers[i]
        corr+=mixed(g,F[i],k,sequences[i]).real-mixed(g,F[i+1]).real
        cross+=error[i]*delta
        if i:
            old=deepcopy(g)
            if i==len(layers)-1:
                for j in range(len(g.a)-1,0,-1):
                    old.qr_left(j)
                old.center=0
            apply(old,k,sequences[i],True);newnorm=norm2(old)
            register_trial(trials,old)
            r=gn+newnorm-2*mixed(old,g,k,sequences[i],True).real
            delta+=upper_sqrt(r)
            g,gn=old,newnorm
        print('B',i,k,'seconds',round(time.monotonic()-tick,2),flush=True)
    center=p+2*corr
    err=sum(error,arb(0))
    low=center-2*cross
    high=center+2*cross+err**2
    out={'steps':steps,'cap':cap,'ordering':ordering,'terms_per_layer':[len(s) for s in sequences],
         'precision_bits':prec,'input_sha256':sha256(raw).hexdigest(),
         'trial_sha256':trials.hexdigest(),'method':OUTPUT_PREFIX,
         'decimal_scale':10**12,'lower_outward':outward(low,False),'upper_outward':outward(high,True),
         'center':str(center),'forward_error_upper':outward(err,True),'bilinear_error_upper':outward(2*cross,True),
         'seconds':round(time.monotonic()-tick,1)}
    if steps==4 and cap==128 and OUTPUT_PREFIX=='hybrid' and ordering=='column' and not prune:
        if out['lower_outward']<61_850_000_000 or out['upper_outward']>62_300_000_000:
            raise RuntimeError(f'These regenerated trials do not certify the published decimal bracket: {out}')
    if steps==6 and cap==128 and OUTPUT_PREFIX=='hybrid' and ordering=='order-none' and prune:
        if out['lower_outward']<=0 or 31*out['upper_outward']>=61_850_000_000:
            raise RuntimeError(f'These trials do not establish the stated 31-fold decrease: {out}')
    if steps==2 and cap==24:
        assert out['lower_outward']<=506_267_000_000<=out['upper_outward']
    print(json.dumps(out,indent=2),flush=True)
    if output is not None:
        output.write_text(json.dumps(out,indent=2)+'\n')
    return out


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run with verification assertions enabled.')
    p=argparse.ArgumentParser()
    p.add_argument('--steps',type=int,default=2);p.add_argument('--cap',type=int,default=16)
    p.add_argument('--precision',type=int,default=384)
    p.add_argument('--output',type=Path)
    p.add_argument('--order',choices=('column','order-none'),default='column')
    p.add_argument('--prune',action='store_true')
    a=p.parse_args()
    run(a.steps,a.cap,a.precision,a.output,a.order,a.prune)

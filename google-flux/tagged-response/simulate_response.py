"""Exact Re/Im responses for both published ideal protocols and crossed choices."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
import sys,itertools
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'ideal'))
import simulate as s
FIELDS=[0,.1,.2,.4,.6,.8,1.4]; PROBES=[15,17,19,21,23,25,27,29,31,33]
ZAXIS=np.array([1-2*((s.WORDS&s.mask((qq,)))!=0).astype('float64') for qq in s.LINKS]+[s.reachability().astype(float)],order='C')
PHASE=np.exp(1j*s.DT*sum((-1 if v in s.ENDPOINTS else 1)*(1-2*(np.bitwise_count(s.WORDS & star).astype('int8')%2)) for v,star in s.STARS.items()))
def run(h,large,split,first):
    s.HE=h;theta=s.mean_field_theta(5,4) if large else s.mean_field_theta(4,3)
    psi=s.wala(theta,True);branches=[ZAXIS[s.LINKS.index(q)]*psi for q in PROBES]
    field=s.plus_xz(.25,0)@(s.plus_xz(0,h) if h else np.eye(2)) if split else s.plus_xz(.25,h)
    protocol='recirq' if first else 'paper'
    out=np.zeros((10,len(PROBES),18),complex)
    for k in range(10):
        for iq,state in enumerate(branches):
            weights=np.conj(psi)*state
            out[k,iq]=(ZAXIS@weights.real)+1j*(ZAXIS@weights.imag)
        if k<9:
            branches=[s.evolve(v,PHASE,field,protocol) for v in branches]
            psi=s.evolve(psi,PHASE,field,protocol)
    assert abs(out[0].imag).max()<1e-12
    for iq,q in enumerate(PROBES):
        for j,link in enumerate(s.LINKS):
            if q==link or any((m&s.mask((q,))) and (m&s.mask((link,))) for m in s.PLAQUETTES):continue
            assert abs(out[1,iq,j].imag)<1e-12,(h,q,link,out[1,iq,j])
    return out
if __name__ == "__main__":
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("variant", choices=["p"+"".join(map(str,t)) for t in itertools.product((0,1),repeat=3)])
    args=parser.parse_args()
    mask=tuple(map(int,args.variant[1:]))
    result=np.array([run(h,*mask) for h in FIELDS]).transpose(0,2,1,3)
    with np.load(HERE/"ideal.npz",allow_pickle=False) as ref:
        np.testing.assert_allclose(result,ref[args.variant],rtol=1e-8,atol=1e-9)
    print("Verified",args.variant,result.shape)

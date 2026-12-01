# /// script
# requires-python = ">=3.12,<3.13"
# dependencies = ["numpy==2.5.5", "scipy==1.18.1", "python-flint==0.9.0", "numba==0.68.1", "llvmlite==0.50.0"]
# ///
"""Check the local floating-point defect bound against full ball contraction on small states."""
from copy import deepcopy
from fractions import Fraction

import ball
from ball import State,np,ctx,acb
import fast


def pruning_control():
    """Check the backwards support implementation with exact Gaussian-integer simulation."""
    n=6;target=(0,1)
    layers=[ [((0,2),1),((2,4),-1),((3,5),1)],
             [((1,3),1),((4,5),1),((2,4),-1)],
             [((0,1),1),((1,3),-1),((3,5),1),((2,4),1)] ]
    def prob(seq):
        a=[(0,0)]*(1<<n);a[3]=(1,0)
        count=0
        for kind,layer in zip('XZX',seq):
            for pts,sign in layer:
                mask=sum(1<<q for q in pts);updated=[]
                for i,(r,s) in enumerate(a):
                    if kind=='X':
                        ar,ai=a[i^mask]
                    else:
                        phase=(-1)**((i&mask).bit_count())
                        ar,ai=phase*r,phase*s
                    updated.append((3*r-4*sign*ai,3*s+4*sign*ar))
                a=updated;count+=1
        return Fraction(sum(r*r+s*s for i,(r,s) in enumerate(a) if i&3==3),25**count)
    pruned=ball.retained_layers(layers,target)
    assert sum(map(len,pruned))<sum(map(len,layers))
    assert prob(layers)==prob(pruned)
    print('Exact dense light-cone control passed.')


def test():
    pruning_control()
    g=np.random.default_rng(61)
    ops=[((0,1,3),2),((2,4),-2),((0,3,4),4),((2,),1)]
    ctx.prec=384
    stats=[]
    for canonical in (True,False):
        a=State([1,0,0,1,0],3,1e-14)
        b=State([0,1,1,0,1],4,1e-14)
        for obj in (a,b):
            for k in 'ZXZX':
                for pts,n in ops:
                    obj.gate(pts,float(g.normal()/2),k)
            if not canonical:
                # Keep the same represented state but deliberately disrupt
                # isometries across its virtual bonds.
                for i in range(4):
                    weights=np.exp(np.linspace(-0.6,0.6,obj.a[i].shape[-1]))
                    obj.a[i] *=weights[None,None,:]
                    obj.a[i+1]/=weights[:,None,None]
        for kind in ('Z','X',None):
            for inv in (True,False):
                h=ball.mixed(a,b,kind,ops if kind else (),inv)
                c=fast.mixed(a,b,kind,ops if kind else (),inv)
                assert c.contains(h),(kind,inv,c,h)
                stats.append(float(c.real.rad()))
    print('Twelve independently evaluated complete ball contractions contained; largest local-error radius',max(stats))

if __name__=='__main__':
    test()

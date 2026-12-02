"""Certify the optimal mean growth under independent positive diagonal basis changes."""
import argparse
from collections import defaultdict
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import sys
import numpy as np


def radical(q):
    """Return a, d with sqrt(q) = a sqrt(d) and d squarefree."""
    n = q.numerator * q.denominator
    outside = 1
    p = 2
    while p*p <= n:
        while n % (p*p) == 0:
            outside *= p
            n //= p*p
        p += 1
    return F(outside, q.denominator), n


def gradient(t):
    """Exact derivatives at p=t=s=0, grouped by the squarefree radical."""
    total = defaultdict(F)
    partials = [[defaultdict(F) for _ in range(4)] for _ in range(3)]
    for U, V, W in zip(*t):
        a, b, c = [np.vectorize(F, otypes=[object])(x) for x in (U, V, W)]
        a, b, c = a*a, b*b, abs(c)
        u2, v2, w1 = a.sum(), b.sum(), c.sum()
        coeff, d = radical(u2*v2)
        term = coeff*w1/16
        total[d] += term
        a, b, c = a/u2, b/v2, c/w1
        grad = (c.sum(1)-a.sum(1), a.sum(0)-b.sum(1), b.sum(0)-c.sum(0))
        for row, g in zip(partials, grad):
            for cell, q in zip(row, g):
                cell[d] += term*q
    assert all(v == 0 for family in partials for z in family for v in z.values())
    return {k:v for k,v in total.items() if v}


def main():
    if not __debug__:
        raise RuntimeError('Run Python without -O so every certificate assertion is checked.')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source-dir', type=Path, default=Path(__file__).resolve().parent.parent)
    args=parser.parse_args()
    sys.path.insert(0,str(args.source_dir.resolve()))
    from formulas import construction,fetch
    fetch()
    root, states, _, _ = construction()
    for label, table in [('root',root),('inner',states[0])]:
        u,v,w=table
        for k,t in enumerate([(u,v,w),(v,w.transpose(0,2,1),u.transpose(0,2,1)),(w.transpose(0,2,1),u,v.transpose(0,2,1))]):
            ans=gradient(t)
            # Compare with 14 sqrt(2) by a rational interval for each radical.
            if ans != {2:F(14)}:
                den=1<<50
                floor=sum(v*isqrt(d*den**2)/den for d,v in ans.items())
                assert floor > 14*F(isqrt(2*den**2)+1,den)
            if k==0:assert ans=={2:F(16 if label=='root' else 14)}
            print(label,'cyclic role',k,'mean',ans,'all log-diagonal gradients vanish')
if __name__=='__main__': main()

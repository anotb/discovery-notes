"""Exact tensor checks and rational square-root enclosures for the two comparators."""
import ast
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from math import isqrt, lcm
from pathlib import Path
import argparse
import json

from audit import check_tensor, read_source


def sqrt_bounds(x, scale=10**20):
    low=isqrt((x.numerator*scale**2)//x.denominator)
    return Q(low,scale), Q(low+1,scale)


def max_bounds(terms):
    lower=[Q(0)]*16; upper=lower.copy()
    for aa,bb,cc in terms:
        norm=sum(aa)*sum(bb)
        for j,square in enumerate(cc):
            if square:
                lo,hi=sqrt_bounds(norm*square)
                lower[j]+=lo; upper[j]+=hi
    return max(lower),max(upper)


def real_bounds(terms):
    return max_bounds([[[v*v for v in row] for row in term] for term in terms])


def google(path):
    b=json.loads(path.read_bytes())
    cell=next(''.join(c['source']) for c in b['cells'] if 'decomposition_444 = ' in ''.join(c['source']))
    source=ast.parse(cell).body[0].value
    factors=[list(zip(*ast.literal_eval(array.args[0]))) for array in source.elts]
    terms=[]
    for a,b,c in zip(*factors):
        # The notebook uses a cyclic tensor. Convert the third axis to row-major output.
        c=[c[j*4+i] for i,j in product(range(4),repeat=2)]
        rows=[[(Q(complex(z).real),Q(complex(z).imag)) for z in row] for row in (a,b,c)]
        terms.append(rows)
    bound=max_bounds([[[x*x+y*y for x,y in row] for row in term] for term in terms])
    denominator=lcm(*(v.denominator for term in terms for row in term for entry in row for v in entry))
    tensors=[defaultdict(int),defaultdict(int)]
    for term in terms:
        nz=[[(i,int(denominator*x),int(denominator*y)) for i,(x,y) in enumerate(row) if x or y] for row in term]
        for (i,a,b),(j,c,d),(k,e,f) in product(*nz):
            re=a*c-b*d; im=a*d+b*c
            tensors[0][i,j,k]+=re*e-im*f
            tensors[1][i,j,k]+=re*f+im*e
    for i,j,k in product(range(16),repeat=3):
        t=(i%4==j//4 and k==4*(i//4)+j%4)
        assert tensors[0][i,j,k]==denominator**3*t and tensors[1][i,j,k]==0
    return bound


def report(name,bounds):
    lo,hi=bounds
    assert hi-lo<Q(1,10**16)
    scale=10**12
    print(name, f"[{(lo*scale).__floor__()}/{scale}, {(hi*scale).__ceil__()}/{scale}]")


def main(src):
    data=json.loads((src/'chen.json').read_bytes())
    chen=[[[Q(x) for row in mode for x in row] for mode in t] for t in zip(*(data[k] for k in 'uvw'))]
    check_tensor(chen)
    report('Chen rational', real_bounds(chen))
    report('DPS accurate Table 1', real_bounds(read_source(src)))
    report('AlphaEvolve complex', google(src/'mathematical_results.ipynb'))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('inputs',type=Path,nargs='?')
    inputs = p.parse_args().inputs
    if inputs is None:
        import sys
        sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
        from fetch import CACHE, fetch
        fetch()
        inputs = CACHE
    main(inputs)

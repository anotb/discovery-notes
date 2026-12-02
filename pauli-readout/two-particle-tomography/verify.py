"""Direct product-POVM ranks over prime fields for fixed-excitation tomography.

The matrices are the restricted physical measurement effects themselves. This
check does not use union ordering, the moment recursion or Vandermonde matrices.
"""
from itertools import combinations
from math import comb, isqrt
import argparse
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def prime(n):
    return n > 1 and all(n % d for d in range(2, isqrt(n) + 1))


def field_and_base():
    p = 1000000009
    assert prime(p) and p % 4 == 1
    for a in range(2, p):
        imaginary = pow(a, (p-1)//4, p)
        if imaginary * imaginary % p == p-1:
            base = (3+4*imaginary) * pow(5,-1,p) % p
            assert base * (3-4*imaginary) % p == 5
            return p, base
    raise AssertionError("Missing square root of minus one")


def sidon_phases(n):
    p = max(n,3)
    while not prime(p) or p == 2:
        p += 1
    marks = [2*p*i+(i*i % p) for i in range(n)]
    sums = [x+y for i,x in enumerate(marks) for y in marks[i:]]
    assert len(set(sums)) == len(sums)
    order = 4*max(marks)+1
    modulus,root = root_of_order(order)
    return modulus,[pow(root,t,modulus) for t in marks]


def root_of_order(order):
    modulus = order+1
    while not prime(modulus) or modulus in (2,3,5):
        modulus += order
    remaining = order
    factors = []
    for k in range(2,order+1):
        if remaining % k == 0:
            factors.append(k)
            while remaining % k == 0:
                remaining //= k
        if remaining == 1:
            break
    for a in range(2,modulus):
        root = pow(a,(modulus-1)//order,modulus)
        if all(pow(root,order//f,modulus) != 1 for f in factors):
            assert pow(root,order,modulus)==1
            return modulus,root
    raise AssertionError("No primitive root of the specified order")


def local_effect(phase, sign, p):
    # Ten times the outcome projector for the axis with Z component 3/5
    # and transverse component 4/5 at the specified complex azimuth.
    return ((5+sign*3, sign*4*pow(phase,-1,p)), (sign*4*phase, 5-sign*3))


def rank_after_each_setting(n, k, settings, scheme):
    if scheme == "rational":
        modulus, base = field_and_base()
        azimuths = [pow(base,3**i,modulus) for i in range(n)]
    elif scheme == "sidon":
        modulus, azimuths = sidon_phases(n)
    else:
        assert scheme=="six-orbital" and n<=6
        schedule = json.loads((HERE/"six-orbital.json").read_text())
        modulus,root = root_of_order(schedule["period"])
    masks = [sum(1<<i for i in s) for s in combinations(range(n),k)]
    coordinates = [(s,t) for s in masks for t in masks]
    basis = {}
    rank = []
    for h in range(settings):
        if scheme=="six-orbital":
            phases = [pow(root,t,modulus) for t in schedule["marks"][h][:n]]
        else:
            phases = [pow(z,h,modulus) for z in azimuths]
        # Homomorphic image of all 2^n physical projectors in this setting.
        factor = [[local_effect(z,sign,modulus) for sign in (1,-1)] for z in phases]
        for outcome in range(2**n):
            effects = [factor[i][(outcome>>i)&1] for i in range(n)]
            row = []
            for s,t in coordinates:
                value = 1
                for i,effect in enumerate(effects):
                    value = value * effect[(s>>i)&1][(t>>i)&1] % modulus
                row.append(value)
            for col in range(len(row)):
                if not row[col]:
                    continue
                if col not in basis:
                    inverse = pow(row[col],-1,modulus)
                    basis[col] = [(x*inverse)%modulus for x in row[col:]]
                    break
                scale = row[col]
                for j,v in enumerate(basis[col], col):
                    row[j] = (row[j]-scale*v) % modulus
        rank.append(len(basis))
    goal = comb(n,k)**2
    assert rank[-1] == goal and rank[-2] < goal
    return dict(n=n, filling=k, scheme=scheme, prime=modulus,
                physical_outcomes_per_basis=2**n,
                cumulative_ranks=rank, target_dimension=goal)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--output")
    args = ap.parse_args()
    cases = [rank_after_each_setting(n,k,d,scheme)
             for scheme in ("rational","sidon")
             for n,k,d in [(3,1,2),(4,2,6),(6,2,6)]]
    cases += [rank_after_each_setting(n,2,6,"six-orbital") for n in (4,6)]
    payload = json.dumps(cases, indent=2) + "\n"
    print(payload,end="")
    if args.output:
        with open(args.output,"w",encoding="utf-8") as f:
            f.write(payload)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with checks enabled.")
    main()

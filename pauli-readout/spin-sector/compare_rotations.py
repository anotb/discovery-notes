"""Verify rotation-only covers and integer lower bounds against all product settings."""
from functools import lru_cache
from pathlib import Path
import argparse
import json

import numpy as np

from replay import pauli_masks, subsets


def verify(source, certificate):
    words = source.read_text().splitlines()
    doc = json.loads(certificate.read_bytes())
    n = len(words[0])
    full = (1<<n)-1
    up = (1<<(n//2))-1
    down = full ^ up

    @lru_cache(None)
    def variants(x):
        if doc["model"] == "global-rotation":
            return (0,x) if x else (0,)
        generators = [x & up,x & down]
        if doc["model"] == "rotations-and-parities":
            generators.extend([up,down])
        elif doc["model"] != "spin-rotations":
            raise ValueError("unknown substitution")
        masks = {0}
        for g in generators:
            masks |= {m^g for m in masks}
        return sorted(masks)

    def canonical(pair):
        x,z=pair
        return x,min(z^v for v in variants(x))

    classes={canonical(pauli_masks(s)) for s in words} - {(0,0)}
    assert len(classes) == doc["nonconstant_classes"]
    bases=list(map(pauli_masks,doc["settings"]))
    for x,z in classes:
        assert any(not ((x & b) ^ (a & (z ^ d))) for d in variants(x) for a,b in bases)

    @lru_cache(None)
    def completions(free):
        if not free:
            return np.array([0],np.int32)
        bit=free & -free
        delta=3**(bit.bit_length()-1)
        suffix=completions(free^bit)
        return np.concatenate([suffix,suffix+delta,suffix+2*delta])

    cost=np.zeros(3**n,dtype=np.int64)
    last=np.full(3**n,-1,dtype=np.int32)
    weights={pauli_masks(w):weight for w,weight in doc["weights"].items()}
    assert len(weights)==len(doc["weights"]) and weights.keys() <= classes
    assert all(type(w) is int and w>0 for w in weights.values()) and sum(weights.values())<2**63
    for k,((x,z),weight) in enumerate(weights.items()):
        for delta in variants(x):
            v=z^delta
            base=sum((1 if (x>>i)&1 else 2)*3**i for i in range(n) if (v>>i)&1)
            ids=base+completions(full ^ (x|v))
            fresh=ids[last[ids]!=k]
            cost[fresh]+=weight
            last[fresh]=k
    cap=int(max(cost))
    lower=(sum(weights.values())+cap-1)//cap
    assert lower==doc["lower"] and len(bases)==doc["upper"]
    print(f"{source.name} {doc['model']}: {lower} to {len(bases)} settings, enumerated {len(cost):,}.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("source",type=Path)
    p.add_argument("certificate",type=Path)
    opts=p.parse_args()
    verify(opts.source,opts.certificate)

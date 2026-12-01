"""Independently score every one of the 3**n complete local measurement settings using NumPy."""
import argparse
import itertools
import json
from pathlib import Path
import numpy as np
from check import load, PIN, ROOT


def verify_exhaustive(words, cert):
    n = len(words[0])
    bases = cert["bases"]
    if not bases or any(len(b)!=n or set(b)-set("XYZ") for b in bases):
        raise ValueError("invalid complete basis")
    def covers(w,b):
        return all(a=="I" or a==c for a,c in zip(w,b))
    for term in words:
        if not any(covers(term,b) for b in bases):
            raise ValueError(f"uncovered term {term}")

    weights = cert["weights"]
    if not weights or set(weights)-set(words) or any(type(v) is not int or v<0 for v in weights.values()):
        raise ValueError("invalid integer weights")
    total = sum(weights.values())
    if not 0<total<=np.iinfo(np.int64).max:
        raise ValueError("weights exceed exact integer accumulator")
    # Each axis is X/Y/Z. An identity in a Pauli string adds its weight for all three.
    # Process blocks of at most 3**12 settings so the score array stays below 4.3 MB.
    p=max(0,n-12)
    lookup={"I":slice(None),"X":0,"Y":1,"Z":2}
    selectors=[(w[:p],tuple(lookup[c] for c in w[p:]),value) for w,value in weights.items()]
    maximum=0
    for prefix in itertools.product("XYZ",repeat=p):
        scores=np.zeros((3,)*(n-p),dtype=np.int64)
        for pattern,axes,value in selectors:
            if covers(pattern,prefix):
                scores[axes]+=value
        maximum=max(maximum,int(scores.max()))
    lower=(total+maximum-1)//maximum
    if maximum!=cert["dual_cap"] or lower!=cert["lower"] or len(bases)!=cert["upper"] or lower!=len(bases):
        raise ValueError("certificate disagrees with exhaustive bound or explicit cover")
    return dict(settings_examined=3**n,maximum_compatible_weight=maximum,total_weight=total,optimum=lower)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("names",nargs="*",metavar="NAME")
    parser.add_argument("--root",type=Path,default=ROOT)
    args=parser.parse_args()
    for name in args.names or PIN:
        if name not in PIN:
            parser.error(f"unknown input {name}; supported inputs: {', '.join(PIN)}")
        words,cert=load(args.root,name)
        print(name,json.dumps(verify_exhaustive(words,cert)))

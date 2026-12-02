"""Independent reverse-time decoder for Willow's published d5 colour-code calls.

All kernel operations propagate ordinary nonnegative fault probabilities.
Usage: python backward.py PATH_TO_color_code_distance_5 [--gpu] [--training]
Supply --scores DIR to check frozen whole-shot scores from the forward decoder.
"""
import argparse
from collections import defaultdict
from functools import lru_cache
import json
from pathlib import Path
import re

import numpy as np


FREQUENCY = "tesseract_decoder_with_frequency_calibrated_prior"
SI1000 = "tesseract_decoder_with_si1000_prior"
N = 512
PATTERN = re.compile(r"([a-z_]+)\(([^)]+)\) (.*)")


def read_model(path, moving_checks=False):
    coords = {}
    faults = []
    for line in path.read_text().splitlines():
        kind, arg, target = PATTERN.fullmatch(line).groups()
        if kind == "detector":
            idx = int(target.removeprefix("D"))
            assert idx not in coords
            coords[idx] = tuple(map(int, arg.split(",")))
        else:
            assert kind == "error"
            p = float(arg)
            assert 0 <= p <= 1
            faults.append((p, target.split()))
    assert set(coords) == set(range(len(coords)))
    times=sorted({pos[2] for pos in coords.values()})
    last=len(times)-1
    # Number the retained checks in reverse lexicographic order.
    def check(pos):
        x,y,_,typ = pos
        return x,y,typ
    sites = sorted({check(pos) for pos in coords.values() if pos[2] == times[0]}, reverse=True)
    assert len(sites) == 9
    assert len({p[-1] // 3 for p in sites}) == 1
    if moving_checks:
        kind=sites[0][-1]//3
        key={}
        for layer,time in enumerate(times):
            # The 2025 terminal checks move. Use detector IDs and an arbitrary
            # layer-dependent permutation; relative bit order is immaterial.
            members=sorted([i for i,p in coords.items() if p[2]==time and p[3]//3==kind],
                           reverse=bool(layer%2))
            assert len(members)==9
            key.update({det:(layer,i) for i,det in enumerate(members)})
    else:
        assert set(sites) == {check(pos) for pos in coords.values() if pos[2] == times[-1]}
        assert times==list(range(last+1))
        key = {idx:(pos[2],sites.index(check(pos))) for idx,pos in coords.items() if check(pos) in sites}
    bit = np.empty((last+1,9),dtype=int)
    assert set(key.values()) == {(t,i) for t in range(last+1) for i in range(9)}
    for idx,(t,i) in key.items():
        bit[t,i]=idx
    groups = [defaultdict(list) for _ in range(last+1)]
    for p, targets in faults:
        logical = 0
        kept = []
        for tok in targets:
            if tok == "^":
                continue
            if tok == "L0":
                logical ^= 1
            else:
                assert tok.startswith("D")
                det = int(tok[1:])
                if det in key:
                    kept.append(key[det])
        # Each fault belongs to its LAST retained time. Unobserved logical
        # faults go to the final layer. ^ never splits a physical mechanism.
        time = max((t for t,i in kept),default=last)
        mask = logical << 18
        for t,i in kept:
            assert 0 <= time-t <= 1
            mask ^= 1 << (i + 9*(time-t))
        if mask and p:
            groups[time][mask].append(p)
    blocks=[]
    for group in groups:
        merged=[]
        for mask,ps in sorted(group.items()):
            # Probability of an odd count of identical independent actions.
            odd=0.
            for p in sorted(ps):
                odd = odd*(1-p)+(1-odd)*p
            merged.append((mask,odd))
        blocks.append(tuple(merged))
    return bit, blocks, len(coords)


def posterior_function(xp):
    indices=xp.arange(2*N*N,dtype=xp.int32)
    @lru_cache(maxsize=10)
    def kernels(block):
        # State bits 0:9 are this layer, 9:18 previous layer, 18 logical.
        # Convolve the actual two-point law of each independent mechanism.
        dist=xp.zeros(2*N*N,dtype=xp.float64)
        dist[0]=1.
        for action,p in block:
            dist=(1-p)*dist+p*dist[indices ^ action]
        assert abs(float(dist.sum())-1)<5e-13
        # Row = observed block parity at present, col = carry to the past.
        return tuple(xp.ascontiguousarray(x.T) for x in dist.reshape(2,N,N))

    def posterior(obs, blocks):
        n=len(obs)
        even=xp.zeros((n,N)); even[:,0]=1
        odd=xp.zeros_like(even)
        masks=xp.arange(N)[None,:]
        row=xp.arange(n)[:,None]
        for t in reversed(range(len(blocks))):
            u,v=kernels(blocks[t])
            index=masks ^ xp.asarray(obs[:,t,None])
            a,b=even[row,index],odd[row,index]
            even=a@u+b@v
            odd=a@v+b@u
            normalization=(even+odd).sum(axis=1)
            assert float(normalization.min())>0
            even/=normalization[:,None]
            odd/=normalization[:,None]
        assert float((even[:,1:]+odd[:,1:]).sum())==0
        result=even[:,0]-odd[:,0]
        return result if xp is np else xp.asnumpy(result)
    return posterior

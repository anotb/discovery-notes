"""Certify integer enclosures of the cyclic Fourier roots, using Arb's ball arithmetic."""

import argparse
from pathlib import Path

import numpy as np
from flint import arb, ctx, fmpq


def make(p):
    ctx.prec = 160
    scale = 1_000_000
    table = []
    for x in range(p):
        sine, cosine = arb(fmpq(2*x,p)).sin_cos_pi()
        values = (scale*cosine, scale*sine)
        rounded = tuple(round(float(v)) for v in values)
        assert all(abs(v-k)<1 for v,k in zip(values,rounded))
        table.append(rounded)
    out = Path(__file__).with_name(f'roots-{p}.txt')
    np.savetxt(out, table, fmt='%d', header=f'scale={scale}, component error < 1, length={p}')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('p',nargs='+',type=int)
    for p in parser.parse_args().p: make(p)

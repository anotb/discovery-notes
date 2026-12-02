"""Find a stepped feasible waveform. The separate certificate checks the rounded result."""
import argparse
import json
from pathlib import Path
import numpy as np


def construct(n, samples):
    # lambda*H*(lambda), using the low-rate formula only where it is well conditioned.
    rates = np.geomspace(1e-4, n * 100, samples)
    small = rates < np.log(2)
    normal = (rates/(rates+1-np.log(2)))**2
    normal[small] = rates[small]**2 / np.expm1(rates[small])
    keep = np.exp(-rates/n)
    heat = -np.expm1(-rates/n) / normal
    history = np.zeros(samples)
    weights = []
    active = []
    # Set each interval at the largest current consistent with peak ratio one
    # at the sampled rates. Renormalize after the full trajectory.
    for _ in range(n):
        limits = (1-keep*history)/heat
        i = np.argmin(limits)
        squared_current = limits[i]
        history = keep*history+heat*squared_current
        weights.append(np.sqrt(squared_current))
        active.append(rates[i])
    currents = np.array(weights)
    nums = np.rint(10**9*currents/currents.mean()).astype(int).tolist()
    return {"weights":nums}, active, 1/currents.mean()**2


if __name__ == "__main__":
    p=argparse.ArgumentParser()
    p.add_argument("n",type=int)
    p.add_argument("output",type=Path)
    p.add_argument("--samples",type=int,default=32000)
    a=p.parse_args()
    witness,rates,ratio=construct(a.n,a.samples)
    a.output.write_text(json.dumps(witness,indent=2)+"\n",encoding="utf-8")
    print("sampled ratio",ratio,"first and last active rates",rates[0],rates[-1])

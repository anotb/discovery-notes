"""Rebuild each yearly mean by integrating its continuous exponential warming curve."""
from fractions import Fraction as F
from pathlib import Path
import json
import sys
from math import ceil
from flint import arb, ctx, fmpq


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'source'))
from longrun_source import annual_anomalies


def ball(q):
    q = F(q)
    return arb(fmpq(q.numerator, q.denominator))


def rebuild(spec, intercept):
    atoms = [(F(z), F(w)) for z,w in spec]
    assert all(0 < z < 1 and w > 0 for z,w in atoms)
    equilibrium = intercept + sum(w/(1-z) for z,w in atoms)
    jump = ball(equilibrium)
    modes = []
    for z,w in atoms:
        pole = ball(z)
        tau = -25/pole.log()
        assert tau >= 1 and tau <= 5000
        amplitude = ball(w)*25/(tau*(1-pole)**2)
        assert amplitude > 0
        jump -= amplitude
        modes.append((tau,amplitude))
    assert jump >= 0

    # The positive modal increase A(1-exp(-t/tau)) has a closed integral
    # over every observation interval. The first simulated year is [0,1].
    def average(start, duration):
        return jump + sum(A*(1 + tau*(-start/tau).exp()*(-duration/tau).expm1()/duration)
                          for tau,A in modes)
    blocks = [intercept + sum(w*(1-z**j)/(1-z) for z,w in atoms) for j in range(6)]
    annual = [average(y, 1) for y in range(150)]
    for j,b in enumerate(blocks):
        assert (sum(annual[25*j:25*j+25])/25).overlaps(ball(b))
    future = average(950,50)
    rational_future = intercept + sum(w*(2-z**38-z**39)/(2*(1-z)) for z,w in atoms)
    assert future.overlaps(ball(rational_future))
    return annual, blocks, equilibrium, rational_future


def main():
    ctx.prec = 160
    archive = annual_anomalies(1,150)
    records = json.loads((HERE/'annual-pairs.json').read_text())
    assert set(records) == set(archive) and len(records) == 10
    gaps = []
    for name,item in records.items():
        annual_true = [ball(F.from_float(float(x))) for x in archive[name]]
        pair = item['pair']
        a = F(pair['intercept'])
        sides = [rebuild(s,a) for s in pair['spectra']]
        x,y = sides
        obs = list(map(F,item['first_six']))
        assert x[1] == y[1] and all(abs(q-r)<=F('.10') for q,r in zip(x[1],obs))
        assert x[2] == y[2] and x[2] <= 2*obs[-1]
        discrepancy = max((v-t).abs_upper() for side in sides for v,t in zip(side[0],annual_true))
        between = max((m-n).abs_upper() for m,n in zip(x[0],y[0]))
        assert discrepancy < ball(F(1,2)) and between < ball(F(1,100))
        difference = y[3]-x[3]
        assert difference > 0
        gaps.append(difference)
        # One extra nanokelvin guards the conversion from an Arb bound to float.
        model_upper = (ceil(float(discrepancy)*10**9)+1)/10**9
        pair_upper = (ceil(float(between)*10**9)+1)/10**9
        print(f'{name:12} model <= {model_upper:.9f}, pair <= {pair_upper:.9f}, '
              f'951-1000 spread {float(difference):.9f} K')
    print('Count over 1 K:',sum(g>1 for g in gaps),'of',len(gaps))


if __name__ == '__main__':
    main()

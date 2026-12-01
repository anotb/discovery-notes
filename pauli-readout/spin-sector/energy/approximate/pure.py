"""Integer Born probabilities for two orthogonal, pure states of the LiH model."""

import json
import runpy
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
PHASE = ((1,0),(0,-1),(-1,0),(0,1))


def probability_numerator(ket, outcome, zmask, ymask):
    real = imag = 0
    for s,a,b in ket:
        if (s ^ outcome) & zmask:
            continue
        p,q = PHASE[(s & ymask).bit_count() % 4]
        sign = -1 if (s & outcome & (4095 ^ zmask)).bit_count() % 2 else 1
        real += sign * (a*p - b*q)
        imag += sign * (a*q + b*p)
    return real*real + imag*imag


def compare(bases, target, scale):
    data = json.loads((HERE/"pure-states.json").read_bytes())
    kets = data["states"]
    runpy.run_path(str(HERE/"preparation.py"))["check"](kets)
    den = data["amplitude_denominator"]
    assert len(kets) == 2 and den == 4
    for ket in kets:
        assert len({s for s,a,b in ket}) == len(ket) == 16
        assert all(0 <= s < 4096 and (s & 63).bit_count() == (s >> 6).bit_count() == 2 for s,a,b in ket)
        assert sum(a*a+b*b for s,a,b in ket) == den**2
    first = {s:(a,b) for s,a,b in kets[0]}
    assert sum(a*first[s][0]+b*first[s][1] for s,a,b in kets[1]) == 0
    assert sum(b*first[s][0]-a*first[s][1] for s,a,b in kets[1]) == 0
    energy = [Fraction(sum((a*c+b*d)*target[s,t,0] for s,a,b in ket for t,c,d in ket),den**2*scale)
              for ket in kets]
    for basis in bases:
        zmask = sum(1 << i for i,a in enumerate(basis) if a == "Z")
        ymask = sum(1 << i for i,a in enumerate(basis) if a == "Y")
        cumulative = 0
        for outcome in range(4096):
            u,v = [probability_numerator(ket,outcome,zmask,ymask) for ket in kets]
            assert u == v
            cumulative += u
        assert cumulative == den**2 * 2**(12-zmask.bit_count())

    # Only the four nonidentity outcomes enter the distinguishing parity.
    word = "IIIIIIXYYIIX"
    exact_bases = json.loads((HERE.parent / "scores-11.json").read_bytes())["settings"]
    assert any(all(w == "I" or w == axis for w,axis in zip(word,basis)) for basis in exact_bases)
    transverse = sum(1 << i for i,a in enumerate(word) if a in "XY")
    ymask = sum(1 << i for i,a in enumerate(word) if a == "Y")
    zmask = 4095 ^ transverse
    for ket,expected in zip(kets,(1,-1)):
        numerator = total = 0
        for outcome in range(4096):
            val = probability_numerator(ket,outcome,zmask,ymask)
            total += val
            parity = (-1) ** ((outcome & transverse).bit_count() % 2)
            numerator += parity*val
        assert total == den**2 * (1 << transverse.bit_count())
        assert numerator == expected*total
    print("Orthogonal pure states: all 40,960 Born probabilities match exactly.")
    print("Their energies (hartree):",*(str(e) for e in energy))
    print("One exact-panel setting separates them in one shot: X6 Y7 Y8 X11 =", "+1 or -1.")
    return abs(energy[0]-energy[1])/2

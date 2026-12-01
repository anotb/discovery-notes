"""Certify uniform energy bias from the ideal outcome means of ten LiH settings."""

from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import lcm
from pathlib import Path
import argparse
import gzip
import json
import runpy

HERE = Path(__file__).resolve().parent
EXPECTED_SOURCE = "204345ef1549387b51675825541d565e740d210029f0ae105f84c5ce210138b7"
STATES = [s for s in range(4096) if (s & 63).bit_count() == (s >> 6).bit_count() == 2]
SECTOR = set(STATES)


def source_data():
    words = (HERE.parents[2] / "inputs/LiHJW.txt").read_text(encoding="ascii").splitlines()
    values = json.loads(gzip.decompress((HERE.parent / "universal/coefficients.json.gz").read_bytes()))
    raw = "".join(w + "\n" + c + "\n" for w,c in zip(words,values,strict=True))
    assert sha256(raw.encode("ascii")).hexdigest() == EXPECTED_SOURCE
    return list(zip(words, map(Fraction, values)))


def direct_panel(recipe):
    # A term is the measured transverse parity times a Z-outcome indicator.
    # Its only possible transition flips those transverse bits.
    settings = recipe["settings"]
    assert len(settings) == len(set(settings)) == 10
    assert all(len(b) == 12 and set(b) <= set("XYZ") for b in settings)
    result = defaultdict(int)
    for k, flip, pattern, weight in recipe["score_terms"]:
        assert 0 <= k < 10 and 0 <= flip < 4096 and 0 <= pattern < 4096
        assert type(weight) is int
        zmask = sum(1 << i for i,a in enumerate(settings[k]) if a == "Z")
        ymask = flip & sum(1 << i for i,a in enumerate(settings[k]) if a == "Y")
        assert not flip & zmask and not pattern & ~zmask and ymask.bit_count() % 2 == 0
        for s in STATES:
            t = s ^ flip
            if t in SECTOR and (s & zmask) == pattern:
                neg = (s & ymask).bit_count() + ymask.bit_count() // 2
                result[t,s] += (-1 if neg % 2 else 1) * weight
    return result


def indistinguishable(bases, target, scale):
    """Compare two four-component mixtures for every bit string in every basis."""
    mixtures = [[], []]
    for spin_a, sign_a in ((3,-1),(5,1)):
        for spin_b, sign_b in ((192,1),(384,-1)):
            start = spin_a | spin_b
            states = (start, start ^ 39, start ^ 2496, start ^ 39 ^ 2496)
            assert all(s in SECTOR for s in states)
            for slot, sign in enumerate((1,-1)):
                signs = (1, sign*sign_a, sign*sign_b, sign_a*sign_b)
                mixtures[slot].append(tuple(zip(states,signs)))
    energies = [Fraction(sum(a*b*target[s,t,0] for ket in mixture for s,a in ket for t,b in ket), 16*scale)
                for mixture in mixtures]
    # Each mixture has four equiprobable kets with four amplitudes +/-1/2.
    for basis in bases:
        z = sum(1 << i for i,axis in enumerate(basis) if axis == "Z")
        y = sum(1 << i for i,axis in enumerate(basis) if axis == "Y")
        transverse = 4095 ^ z
        phase = ((1,0),(0,-1),(-1,0),(0,1))
        total = 0
        for outcome in range(4096):
            probabilities = []
            for mixture in mixtures:
                numerator = 0
                for ket in mixture:
                    real = imag = 0
                    for s,sign in ket:
                        if (s ^ outcome) & z:
                            continue
                        a,b = phase[(s & y).bit_count() % 4]
                        weight = -sign if (outcome & s & transverse).bit_count() % 2 else sign
                        real += a * weight
                        imag += b * weight
                    numerator += real*real + imag*imag
                probabilities.append(numerator)
            assert probabilities[0] == probabilities[1]
            total += probabilities[0]
        assert total == 16 * (1 << transverse.bit_count())
    print("Both states have identical exact probabilities for all 40,960 outcomes.")
    print("energy difference in hartree:", abs(energies[0] - energies[1]))
    return abs(energies[0] - energies[1]) / 2


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--score", nargs=2, type=int, metavar=("SETTING", "OUTCOME"))
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    recipe = json.loads(gzip.decompress((HERE/"scores-10.json.gz").read_bytes()))
    sector = runpy.run_path(str(HERE.parent / "verify.py"))
    den = recipe["common_denominator"]
    assert type(den) is int and den > 0
    tables = sector["tabulate"](recipe)
    if args.score:
        k, o = args.score
        assert 0 <= k < 10 and 0 <= o < 4096
        print("Outcome score in hartree:", Fraction(tables[k][o],den))
    frequencies = defaultdict(int)
    for basis, table in zip(recipe["settings"], tables):
        for mask, weight in enumerate(sector["walsh"](table)):
            if weight:
                word = "".join(a if mask & (1 << i) else "I" for i,a in enumerate(basis))
                frequencies[word] += weight
    panel = defaultdict(int)
    for w,c in frequencies.items():
        if c:
            sector["apply"](w, c, STATES, SECTOR, panel)
    direct = direct_panel(recipe)
    source = source_data()
    scale = lcm(4096 * den, *(v.denominator for _,v in source))
    target = defaultdict(int)
    for word, value in source:
        sector["apply"](word, int(value * scale), STATES, SECTOR, target)
    residual = {}
    for i in STATES:
        for j in STATES:
            assert panel[i,j,1] == target[i,j,1] == 0
            assert panel[i,j,0] == 4096 * direct[i,j]
            residual[i,j] = target[i,j,0] - direct[i,j] * (scale // den)
    assert all(v == residual[j,i] for (i,j),v in residual.items())
    upper = Fraction(max(sum(abs(residual[i,j]) for j in STATES) for i in STATES), scale)

    # Evaluate normalized four-determinant trial states with amplitudes +/-1/2.
    # Squared normalization 4 gives an exact lower witness for this estimator.
    seen = set()
    lower, witness = Fraction(0), None
    for i in STATES:
        orbit = tuple(sorted({i,i ^ 39,i ^ 2496,i ^ 39 ^ 2496}))
        if orbit in seen or not set(orbit) <= SECTOR:
            continue
        seen.add(orbit)
        for tail in product([-1,1], repeat=3):
            signs = (1,) + tail
            v = abs(sum(a*b*residual[i,j] for i,a in zip(orbit,signs) for j,b in zip(orbit,signs)))
            bound = Fraction(v,4*scale)
            if bound > lower:
                lower,witness = bound,(orbit,signs)
    info_limit = indistinguishable(recipe["settings"],target,scale)
    pure = runpy.run_path(str(HERE/"pure.py"))["compare"](recipe["settings"],target,scale)
    assert lower == upper == info_limit == pure == Fraction(17291508622189889,12500000000000000000)
    print("All 50,625 complex matrix entries agree between scoring constructions.")
    print("Worst-case absolute bias for the frozen estimator, in hartree")
    print("exact lower",lower,"exact upper",upper)
    print("optimal worst-case absolute bias for these ten settings, in millihartree:",float(1000*upper))
    print("witness determinant indices and amplitude signs",witness)


if __name__ == "__main__":
    main()

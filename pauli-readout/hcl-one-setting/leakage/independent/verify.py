"""Recover full-support lower bounds directly from the archived Pauli matrix elements."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations
from math import isqrt
from pathlib import Path
import argparse
import json
import sys


def input_root():
    here = Path(__file__).resolve()
    for parent in here.parents:
        for candidate in [parent, parent / "submissions/hub/pauli-readout"]:
            if (candidate / "hcl-one-setting/independent/verify_four.py").is_file():
                return candidate
    raise FileNotFoundError(
        "The pauli-readout source folder is needed for the HCl input."
    )


ROOT = input_root()
sys.path.insert(0, str(ROOT / "hcl-one-setting/independent"))
from verify_four import restrict


def full_words(h):
    # For a basis pair, full-support Pauli words have Z on unchanged bits
    # and X or Y independently on each differing bit. Evaluate each trace.
    holes = [(1 << a) | (1 << (10 + b)) for a in range(10) for b in range(10)]
    all_z = (1 << 20) - 1
    real, imaginary = defaultdict(int), defaultdict(int)
    for row, s in enumerate(holes):
        state = all_z ^ s
        for col, t in enumerate(holes):
            value = h[row][col]
            if not value:
                continue
            flips = s ^ t
            y = flips
            while True:
                power = y.bit_count()
                sign = (-1) ** (
                    (state & ((all_z ^ flips) | y)).bit_count() + power // 2
                )
                (imaginary if power % 2 else real)[flips, y] += value * sign
                if not y:
                    break
                y = (y - 1) & flips
    assert all(v == 0 for v in imaginary.values())
    return {k: v for k, v in real.items() if v}


def templates(h):
    # Expand the energy in one-hole projectors D_i and symmetric transitions F_ij.
    rec = [[0] * 100 for _ in range(100)]
    used = set()
    pairs = [(i, j) for i in range(10) for j in range(i, 10)]
    for a, c in pairs:
        for b, d in pairs:
            value = h[10 * a + b][10 * c + d]
            if value:
                for i, j in {(a, c), (c, a)}:
                    for k, l in {(b, d), (d, b)}:
                        rec[10 * i + k][10 * j + l] += value
                up = 0 if a == c else (1 << a) | (1 << c)
                down = 0 if b == d else (1 << (10 + b)) | (1 << (10 + d))
                used.add((up, down))
    assert h == rec
    return used


def rank(words, sites, p=1000003):
    """Modular sparse elimination of the full Pauli tensor; entries are integers."""
    assert p > 1 and all(p % d for d in range(2, isqrt(p) + 1))
    sides = sum(1 << i for i in sites)
    matrix = defaultdict(dict)
    for (f, y), v in words.items():
        row = (f & sides, y & sides)
        col = (f & ~sides, y & ~sides)
        matrix[row][col] = v % p
    pivots = {}
    for row in matrix.values():
        current = {k: v for k, v in row.items() if v}
        while current:
            key = min(current)
            coeff = current[key]
            if key not in pivots:
                inv = pow(coeff, -1, p)
                pivots[key] = {k: (v * inv) % p for k, v in current.items()}
                break
            for k, v in pivots[key].items():
                updated = (current.get(k, 0) - coeff * v) % p
                if updated:
                    current[k] = updated
                else:
                    current.pop(k, None)
    return len(pivots)


def verify(h, scale):
    words = full_words(h)
    used = templates(h)
    # F_ij requires XX or YY on the changed pair and Z spectators in a block.
    generated = {
        (up | down, uy | dy) for up, down in used for uy in {0, up} for dy in {0, down}
    }
    assert set(words) == generated
    hist = Counter((bool(up), bool(down)) for up, down in used)
    assert hist == {
        (False, False): 1,
        (False, True): 17,
        (True, False): 17,
        (True, True): 593,
    }
    assert len(words) == 2441 and len(used) == 628 and (0, 0) in used
    # Opposite orientations of X/Y keep the same transverse-site masks.
    # The dephased H is exactly H, since H=P H P conserves both charges.
    assert {f for f, y in words} == {up | down for up, down in used}
    mixed = [1, 2, 5, 6, 7, 12, 14, 15, 17, 18]
    assert rank(words, mixed) == 162 and rank(words, range(10)) == 46

    # The two pure inputs differ only by rotations about one measured axis.
    amp = F(abs(h[20][21]), scale)
    assert amp == F(4378194851109854441221, 250000000000000000000)
    leakage = F(1, 10**8)

    def squared_error(s2_low, s2_high):
        return (
            4
            * amp**2
            * (1 - s2_high)
            / s2_high
            * leakage
            * (1 - leakage / s2_low)
            / (1 - leakage) ** 2
        )

    # sin^2(15 deg)=(2-sqrt(3))/4 enclosed by rational squaring.
    lo, hi = F(66987298, 10**9), F(66987299, 10**9)
    assert (2 - 4 * lo) ** 2 > 3 > (2 - 4 * hi) ** 2
    assert squared_error(lo, hi) > F("0.0130717") ** 2
    assert squared_error(F(16, 25), F(16, 25)) > F("0.0026269") ** 2
    # A permutation exchanging a vanishing and nonvanishing XX pair inside
    # the first spin block contradicts symmetry under a uniform block rotation.
    nonzero, zero = [
        next(
            (i, j)
            for i, j in combinations(range(10), 2)
            if (((1 << i) | (1 << j), 0) in words) == test
        )
        for test in [True, False]
    ]
    return dict(
        raw_pauli_words=2441,
        transverse_supports=628,
        mixed_cut=mixed,
        mixed_rank=162,
        spin_cut_rank=46,
        prime=1000003,
        nonzero_and_zero_xx_sites=[nonzero, zero],
        maximum_error_lower_at_15_degrees_hartree="0.0130717",
        maximum_error_lower_at_3_4_5_hartree="0.0026269",
        test_leakage=str(leakage),
        offdiagonal_hartree=str(amp),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = verify(*restrict(ROOT / "larger/inputs/HClJW.txt"))
    text = json.dumps(result, indent=2) + "\n"
    print(text, end="")
    if args.output:
        args.output.write_text(text, encoding="utf-8")

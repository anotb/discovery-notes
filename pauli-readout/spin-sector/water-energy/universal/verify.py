"""Verify each water observable against its projected complex matrix and score individual shots."""

import argparse
import gzip
import json
from collections import defaultdict
from fractions import Fraction
from functools import cache
from hashlib import sha256
from pathlib import Path

HERE = Path(__file__).resolve().parent
STATES = [
    s for s in range(16384) if (s & 127).bit_count() == 5 and (s >> 7).bit_count() == 5
]
INDEX = {s: i for i, s in enumerate(STATES)}


def unpack(name):
    return json.loads(gzip.decompress((HERE / name).read_bytes()))


def require(value, reason):
    if not value:
        raise ValueError(reason)


def word_from(setting, mask):
    require(type(mask) is int and 0 <= mask < 16384, "invalid parity mask")
    return "".join(axis if (mask >> i) & 1 else "I" for i, axis in enumerate(setting))


def shot_value(recipe, setting, outcome):
    """Contribution from one observed 14-bit outcome in this setting, with bit j=1 for eigenvalue -1."""
    require(type(outcome) is int and 0 <= outcome < 16384, "invalid outcome")
    denom, terms = recipe
    return Fraction(
        sum(
            (-n if (outcome & mask).bit_count() % 2 else n)
            for k, mask, n in terms
            if k == setting
        ),
        denom,
    )


@cache
def entries(word):
    # Evaluate the four local matrices on |0> and |1>. Sparse output includes
    # both ordered halves of the matrix and separately indexes real/imaginary parts.
    factors = [(j, a) for j, a in enumerate(word) if a != "I"]
    result = []
    for column, s in enumerate(STATES):
        t = s
        phase = 0
        for j, a in factors:
            bit = (s >> j) & 1
            if a == "X":
                t ^= 1 << j
            elif a == "Y":
                t ^= 1 << j
                phase += 3 if bit else 1
            else:
                phase += 2 * bit
        if t in INDEX:
            key = 2 * (441 * INDEX[t] + column) + (phase & 1)
            result.append((key, -1 if phase & 2 else 1))
    return tuple(result)


def add(matrix, word, c):
    for key, phase in entries(word):
        matrix[key] += c * phase


def check_row(target, recipe, bases):
    denominator, terms = recipe
    require(type(denominator) is int and denominator > 0, "invalid denominator")
    diff = defaultdict(int)
    add(diff, target, -denominator)
    seen = set()
    for k, mask, weight in terms:
        require(
            type(k) is int
            and 0 <= k < len(bases)
            and type(weight) is int
            and weight
            and (k, mask) not in seen,
            "bad parity coefficient",
        )
        seen.add((k, mask))
        add(diff, word_from(bases[k], mask), weight)
    require(not any(diff.values()), f"projected operator mismatch for {target}")


def load_data(k):
    words = (
        (HERE.parents[2] / "inputs" / "H2OJW.txt")
        .read_text(encoding="ascii")
        .splitlines()
    )
    require(
        sha256(("\n".join(words) + "\n").encode()).hexdigest()
        == "5032d95a7264f73a2ddb24c22f7a422a0fe76e08172c277c00a612d8e9a535f5",
        "source support checksum",
    )
    proof = unpack(f"operators-{k}.json.gz")
    bases = proof["settings"]
    rows = proof["recipes"]
    require(
        len(bases) == len(set(bases)) == k
        and all(len(b) == 14 and set(b) <= set("XYZ") for b in bases),
        "invalid settings",
    )
    require(len(words) == len(set(words)) == len(rows) == 1858, "invalid row count")
    return words, bases, rows


def vacuum_diff(word, recipe, bases):
    d, terms = recipe
    est = sum(n for k, m, n in terms if set(word_from(bases[k], m)) <= set("IZ"))
    return Fraction(est, d) - int(set(word) <= set("IZ"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--shot", nargs=3, metavar=("PAULI_WORD", "SETTING", "OUTCOME"),
                        help="zero-based setting and integer outcome such as 0b101 or 0x5")
    args = parser.parse_args()
    words, bases, rows = load_data(29)
    require(len(STATES) == 441, "wrong sector")
    for word, recipe in zip(words, rows):
        check_row(word, recipe, bases)
    i = words.index("IIIIIIIIIXZYYX")
    denom, terms = rows[i]
    broken = [list(t) for t in terms]
    j = next(n for n, (k,m,c) in enumerate(broken) if entries(word_from(bases[k],m)))
    broken[j][2] *= -1
    try:
        check_row(words[i], (denom, broken), bases)
    except ValueError as exc:
        require("projected operator mismatch" in str(exc), "wrong mutation failure")
    else:
        raise ValueError("mutated sign accepted")
    leakage = next(((w, d) for w,r in zip(words,rows) if (d := vacuum_diff(w,r,bases)) != 0), None)
    require(leakage is not None, "no out-of-sector discrepancy found")
    print(f"Verified {len(words)} full 441 x 441 complex operator identities using 29 bases.")
    print(f"Wrong-sign control rejected. Vacuum discrepancy for {leakage[0]}: {leakage[1]}.")
    if args.shot:
        word, setting, outcome = args.shot
        setting = int(setting)
        require(0 <= setting < 29, "invalid setting")
        print(shot_value(rows[words.index(word)], setting, int(outcome, 0)))


if __name__ == "__main__":
    main()

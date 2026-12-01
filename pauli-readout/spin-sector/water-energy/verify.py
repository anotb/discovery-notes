"""Verify score-table reconstruction across the full 441×441 sector matrix."""

import argparse
import gzip
import json
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from math import lcm
from pathlib import Path

HERE = Path(__file__).resolve().parent
SUPPORT = HERE.parents[1] / "inputs" / "H2OJW.txt"
SOURCE_SHA256 = "6b2fb26912eca561e89492478575d2ff789c7b7a5a087823609585b79dc4aaa6"
SUPPORT_SHA256 = "5032d95a7264f73a2ddb24c22f7a422a0fe76e08172c277c00a612d8e9a535f5"
MATRIX_SHA256 = "cc521e3d0020a0610db35923dfa30f63ad8b0830058201df32d0de912de70ac9"


def submasks(mask):
    bits = mask
    while True:
        yield bits
        if bits == 0:
            break
        bits = (bits - 1) & mask


def walsh(array):
    gap = 1
    while gap < len(array):
        for start in range(0, len(array), 2 * gap):
            for i in range(start, start + gap):
                left, right = array[i], array[i + gap]
                array[i], array[i + gap] = left + right, left - right
        gap *= 2


def apply(word, number, states, allowed, entries):
    x = sum(1 << q for q, ch in enumerate(word) if ch in "XY")
    z = sum(1 << q for q, ch in enumerate(word) if ch in "YZ")
    y_count = word.count("Y")
    channel = y_count % 2
    number *= (-1) ** (y_count // 2)
    for state in states:
        flip = state ^ x
        if flip in allowed:
            entries[flip, state, channel] += (
                -number if (z & state).bit_count() % 2 else number
            )


def verify(proof, raw=None):
    assert proof["source_sha256"] == SOURCE_SHA256
    assert proof["sector_matrix_sha256"] == MATRIX_SHA256
    support = SUPPORT.read_bytes()
    assert sha256(support).hexdigest() == SUPPORT_SHA256
    source_words = support.decode("ascii").split()
    assert len(source_words) == len(set(source_words)) == 1858
    assert all(len(w) == 14 and set(w) <= set("IXYZ") for w in source_words)
    terms = []
    if raw is not None:
        assert sha256(raw).hexdigest() == SOURCE_SHA256
        fields = raw.decode("ascii").split()
        assert fields[::2] == source_words
        terms = list(zip(source_words, map(Fraction, fields[1::2]), strict=True))
        assert all(coef for _, coef in terms)
    bases = proof["settings"]
    assert proof["n_qubits"] == 14 and proof["sector"] == [5, 5]
    assert len(set(bases)) == len(bases) == 29 and all(
        len(b) == 14 and set(b) <= set("XYZ") for b in bases
    )
    denom = lcm(*(Fraction(c).denominator for k, x, p, c in proof["score_terms"]))
    score_divisor = denom * 2**14
    common = lcm(score_divisor, *(coef.denominator for _, coef in terms))
    scores = [[0] * 2**14 for _ in bases]
    zmask = [sum(1 << q for q, a in enumerate(b) if a == "Z") for b in bases]
    for k, x, p, c in proof["score_terms"]:
        assert 0 <= k < len(bases)
        nonz = (2**14 - 1) ^ zmask[k]
        assert 0 <= x < 2**14 and not x & ~nonz and 0 <= p < 2**14 and not p & nonz
        num = int(Fraction(c) * denom)
        for outcome in submasks(nonz):
            scores[k][p | outcome] += -num if (x & outcome).bit_count() % 2 else num

    reconstructed = defaultdict(int)
    for axes, score in zip(bases, scores, strict=True):
        walsh(score)
        for p, num in enumerate(score):
            if num:
                word = "".join(a if p >> q & 1 else "I" for q, a in enumerate(axes))
                reconstructed[word] += num

    states = [
        s for s in range(2**14) if (s & 127).bit_count() == (s >> 7).bit_count() == 5
    ]
    allowed = set(states)
    measured = defaultdict(int)
    reference = defaultdict(int)
    for word, num in reconstructed.items():
        if num:
            apply(word, num * (common // score_divisor), states, allowed, measured)
    for word, coef in terms:
        apply(word, int(common * coef), states, allowed, reference)
    digest = sha256()
    for v in states:
        for u in states:
            for channel in range(2):
                result = measured[u, v, channel]
                if terms:
                    assert result == reference[u, v, channel], (u, v, channel)
                digest.update((str(Fraction(result, common)) + "\n").encode("ascii"))
    assert digest.hexdigest() == MATRIX_SHA256
    print(
        len(bases),
        "settings",
        len(states) ** 2,
        "complex entries verified exactly",
        len(proof["score_terms"]),
        "outcome score terms",
        flush=True,
    )


def score_value(proof, k, outcome):
    assert 0 <= k < len(proof["settings"]) and 0 <= outcome < 2**14
    z = sum(1 << q for q, a in enumerate(proof["settings"][k]) if a == "Z")
    return sum(
        (-1) ** ((outcome & x).bit_count() % 2) * Fraction(c)
        for j, x, p, c in proof["score_terms"]
        if j == k and outcome & z == p
    )


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "hamiltonian", type=Path, nargs="?", help="Optional original coefficient file."
    )
    ap.add_argument("--score", nargs=2, type=int, metavar=("SETTING", "OUTCOME"))
    args = ap.parse_args()
    proof = json.loads(gzip.decompress((HERE / "scores-29.json.gz").read_bytes()))
    verify(proof, args.hamiltonian.read_bytes() if args.hamiltonian else None)
    if args.score:
        print(score_value(proof, *args.score))


if __name__ == "__main__":
    main()

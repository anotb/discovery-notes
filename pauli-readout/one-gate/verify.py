"""Independent integer certificate verifier; enumerate all elementary local settings by tensor slicing."""

import argparse
import hashlib
import itertools
import json
from fractions import Fraction
from pathlib import Path

import numpy as np


def maximum(weights, pair=None):
    axes = "XYZ"
    n = len(next(iter(weights)))
    pairs = itertools.combinations(range(n), 2) if pair is None else [pair]
    scores = np.zeros((3,) * n, np.int64)
    idx = lambda s: tuple(slice(None) if x == "I" else axes.index(x) for x in s)
    for w, k in weights.items():
        scores[idx(w)] += k
    best = int(scores.max())
    for a, b in pairs:
        rows = [
            (w[a] + w[b], idx(w[:a] + w[a + 1 : b] + w[b + 1 :]), k)
            for w, k in weights.items()
        ]
        scores = np.zeros((6,) + (3,) * (n - 2), np.int64)
        for j, perm in enumerate(itertools.permutations(axes)):
            compatible = {"II"} | {x + y for x, y in zip(axes, perm)}
            t = scores[j]
            for p, s, k in rows:
                if p in compatible:
                    t[s] += k
        best = max(best, int(scores.max()))
    return best


def covers(word, b):
    axes = "XYZ"
    p = b["pair"]
    data = list(word)
    if p is not None:
        a, k = p
        assert 0 <= a < k < len(word) and sorted(b["permutation"]) == list(axes)
        first, second = data[a], data[k]
        if not (
            first == second == "I"
            or (first in axes and second == b["permutation"][axes.index(first)])
        ):
            return False
        del data[k]
        del data[a]
    local = b["other_axes"]
    assert set(local) <= set(axes) and len(local) == len(data)
    return all(x == "I" or x == y for x, y in zip(data, local))


def unpack(text):
    parts = text.split(":")
    if parts[0] == "P":
        assert len(parts) == 2
        return {"pair": None, "permutation": None, "other_axes": parts[1]}
    assert len(parts) == 4 and parts[0] == "E"
    return {
        "pair": list(map(int, parts[1].split(","))),
        "permutation": parts[2],
        "other_axes": parts[3],
    }


def verify(words, d, groups, fixed=None):
    weights = {}
    for k, indices in d["weights"].items():
        for i in indices:
            assert 0 <= i < len(words) and words[i] not in weights
            weights[words[i]] = int(k)
    assert (
        weights
        and set(weights) <= set(words)
        and all(type(x) == int and x > 0 for x in weights.values())
    )
    assert sum(weights.values()) < 2**63
    cap = maximum(weights, fixed)
    assert cap == d["denominator"]
    lower = (sum(weights.values()) + cap - 1) // cap
    if fixed is not None:
        assert all(
            b["pair"] is None or tuple(b["pair"]) == tuple(fixed) for b in groups
        )
    assert all(any(covers(w, g) for g in groups) for w in words)
    return lower, len(groups)


def conjugation_check():
    # Axis permutations ignore known signs. Pauli multiplication modulo signs
    # is XOR in this binary encoding of (X,Z).
    symbols = "IXZY"
    labels = {q: i for i, q in enumerate(symbols)}

    def cx(word):
        a, b = map(labels.get, word)
        return symbols[(a & 1) | ((a ^ b) & 2)] + symbols[((a ^ b) & 1) | (b & 2)]

    def multiply(u, v):
        return "".join(symbols[labels[a] ^ labels[b]] for a, b in zip(u, v))

    observed = set()
    for a, b in itertools.product("XYZ", repeat=2):
        first, second = cx(a + "I"), cx("I" + b)
        for p in itertools.permutations("XYZ"):
            for q in itertools.permutations("XYZ"):
                left = dict(zip("IXYZ", ("I", *p)))
                right = dict(zip("IXYZ", ("I", *q)))
                observed.add(
                    frozenset(
                        left[u] + right[v]
                        for u, v in [first, second, multiply(first, second)]
                    )
                )
    product = {
        frozenset((a + "I", "I" + b, a + b))
        for a, b in itertools.product("XYZ", repeat=2)
    }
    bell = {
        frozenset(a + b for a, b in zip("XYZ", perm))
        for perm in itertools.permutations("XYZ")
    }
    assert len(product) == 9 and len(bell) == 6 and observed == product | bell


def main():
    root = Path(__file__).resolve().parent
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--source", type=Path, default=root.parent / "inputs/LiHJW.txt")
    args = ap.parse_args()
    raw = args.source.read_bytes()
    ls = raw.decode("ascii").splitlines()
    if len(ls) == 631:
        words = ls
    else:
        assert len(ls) % 2 == 0 and all(Fraction(k) for k in ls[1::2])
        words = ls[::2]
    assert len(words) == len(set(words)) == 631 and all(
        len(w) == 12 and set(w) <= set("IXYZ") for w in words
    )
    conjugation_check()
    sha = "f31e5a83b8f2f1ed0583bc58c16b132eecc8f10cb18a865d2582befce8888b2d"
    word_hash = hashlib.sha256(("\n".join(words) + "\n").encode("ascii")).hexdigest()
    assert word_hash == "3f8297cca8a8c23bdf0aa27645233f60ec2bdd5140e0681d5682292bf448546b"
    if len(ls) != 631:
        assert hashlib.sha256(raw).hexdigest() == sha
    fixed = json.loads((root / "fixed-pairs.json").read_text())
    assert sha == fixed["input_sha256"]
    settings = list(map(unpack, fixed["settings"]))
    results = {}
    for r in fixed["placements"]:
        pair = tuple(r["pair"])
        assert pair not in results
        chosen = [settings[i] for i in r["settings"]]
        low, high = verify(words, r, chosen, pair)
        assert low == high == r["optimum"]
        results[pair] = low
    assert set(results) == set(itertools.combinations(range(12), 2))
    ranked = sorted((v, p) for p, v in results.items())
    print(f"Verified 66 exact placements. Best {ranked[0]}, next {ranked[1]}.")
    assert ranked[0] == (100, (3, 9)) and ranked[1] == (106, (1, 7))
    variable = json.loads((root / "variable-pair.json").read_text())
    assert sha == variable["input_sha256"]
    lo, hi = verify(words, variable, list(map(unpack, variable["settings"])))
    assert lo == variable["lower"]
    print(f"Selectable pair on each setting: {lo} to {hi}.")


if __name__ == "__main__":
    main()

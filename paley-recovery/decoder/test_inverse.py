"""Reproducible clean-room tests, including a globally homometric pair."""

import argparse
import json
import random
from itertools import combinations
from math import isqrt
from pathlib import Path
from time import perf_counter

from decoder import mask, plan, profile, recover


def flip_reverse(w, p):
    return sum((1 - ((w >> ((-i) % p)) & 1)) << i for i in range(p))


def check():
    summary = {}
    for p in [3, 7, 11, 19, 23, 31, 43]:
        lim = isqrt((p - 1) // 4)
        ref = mask(plan(p)[0] < 0)
        seen = {}
        n = 0
        for j in range(lim + 1):
            for sites in combinations(range(1, p), j):
                w = ref ^ sum(1 << x for x in sites)
                for v in [w, w ^ 1]:
                    key = tuple(profile(v, p)[1 : (p + 1) // 2])
                    s = flip_reverse(v, p)
                    assert seen.setdefault(key, min(s, v)) == min(s, v)
                    if p <= 23:
                        got, dim = recover(profile(v, p), lim, True)
                        assert got == {s, v}
                    n += 1
        summary[p] = {"radius": lim, "words": n, "orbits": len(seen)}
        assert 2 * len(seen) == n
    rnd = random.Random(805)
    p = 599
    ref = mask(plan(p)[0] < 0)
    start = perf_counter()
    dims = set()
    for i in range(256):
        r = i % 13
        if i < 128:
            sites = rnd.sample(range(1, p), r)
        else:
            a = rnd.sample(range(1, 300), (r + 1) // 2)
            sites = a + [p - j for j in a[: r // 2]]
        v = ref ^ rnd.randrange(2) ^ sum(1 << j for j in sites)
        got, dim = recover(profile(v, p), 12, True)
        assert got == {v, flip_reverse(v, p)}
        dims.add(dim)
    assert dims == {1}
    invalid = profile(ref, p)
    invalid[10] += 4
    invalid[-10] += 4
    assert not recover(invalid, 12)
    for pos, amt in ((-3, 1), (-3, 4), (11, 2000)):
        malformed = profile(ref, p)
        malformed[pos] += amt
        assert not recover(malformed, 12)
    for bad, r in (
        ([15] + [-1] * 14, 1),
        (profile(ref, p), -1),
        (profile(ref, p), 12.3),
        (profile(ref, p), True),
        ([599.0] + [-1.0] * 598, 12),
    ):
        try:
            recover(bad, r)
        except (ValueError, TypeError):
            continue
        raise AssertionError("An invalid parameter/input type was accepted")
    summary[p] = {
        "blind_reconstructions": 256,
        "nullities": sorted(dims),
        "seconds": perf_counter() - start,
    }
    # A maximal-length binary sequence, and the Paley row, affine-inequivalent.
    p = 31
    seq = [1, 0, 0, 0, 0]
    for i in range(57):
        seq.append(seq[i + 2] ^ seq[i])
    assert seq[:31] == seq[31:62]
    m = sum((1 - b) << i for i, b in enumerate(seq[:p]))
    ref = mask(plan(p)[0] < 0)
    assert profile(m, p) == profile(ref, p) == [31] + [-1] * 30
    dist = min(
        (
            ref ^ sum((((m >> ((i * k + t) % p)) & 1) ^ sgn) << i for i in range(p))
        ).bit_count()
        for k in range(1, p)
        for t in range(p)
        for sgn in (0, 1)
    )
    assert dist == 10
    summary["outside_ball"] = {
        "p": 31,
        "bits": "".join(map(str, seq[:31])),
        "min_affine_signed_distance": dist,
    }
    return summary


if __name__ == "__main__":
    args = argparse.ArgumentParser()
    args.add_argument("--output", type=Path)
    opts = args.parse_args()
    result = check()
    if opts.output:
        opts.output.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result))

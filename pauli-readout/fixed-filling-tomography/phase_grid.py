"""Generate a polynomial-size azimuth grid and optionally check every node on a small sector."""

import argparse
import json
from itertools import combinations
from math import isqrt

from counts import coefficients


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def make_grid(m, k):
    if m < 2 or not 1 <= k < m:
        raise ValueError("Choose a nontrivial sector with 1 <= particles < orbitals")
    p = max(m, 2 * k) + 1
    while not prime(p):
        p += 1
    base = 2 * k * p
    marks = [
        sum(pow(i, degree, p) * base ** (degree - 1) for degree in range(1, 2 * k + 1))
        for i in range(m)
    ]
    settings = max(coefficients(k, u) for u in range(k, min(2 * k, m) + 1))
    return {
        "orbitals": m,
        "particles": k,
        "settings": settings,
        "marks": marks,
        "period": 4 * k * max(marks) + 1,
    }


def verify_nodes(spec):
    m, k = spec["orbitals"], spec["particles"]
    masks = [
        (sum(1 << i for i in s), sum(spec["marks"][i] for i in s))
        for s in combinations(range(m), k)
    ]
    by_union = {}
    for mask, total in masks:
        for other, second in masks:
            union = mask | other
            exponent = (total - second) % spec["period"]
            nodes = by_union.setdefault(union, set())
            assert exponent not in nodes
            nodes.add(exponent)
    assert all(
        len(nodes) == coefficients(k, union.bit_count())
        for union, nodes in by_union.items()
    )
    assert max(map(len, by_union.values())) == spec["settings"]
    return len(masks) ** 2


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("orbitals", type=int)
    parser.add_argument("particles", type=int)
    parser.add_argument(
        "--verify-nodes",
        action="store_true",
        help="Enumerate all occupation-pair coordinates; use for small registers.",
    )
    args = parser.parse_args()
    spec = make_grid(args.orbitals, args.particles)
    if args.verify_nodes:
        spec["checked_ordered_entries"] = verify_nodes(spec)
    print(json.dumps(spec, indent=2))

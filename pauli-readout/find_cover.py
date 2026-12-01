# /// script
# requires-python = ">=3.11"
# dependencies = ["numpy==2.5.2", "scipy==1.18.1"]
# ///
"""Rebuild a cover and an integer lower witness from a list of Pauli words."""
import argparse
from collections import defaultdict
from functools import reduce
from math import gcd
from pathlib import Path
import json

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import csc_matrix


def covered(term, setting):
    return all(x == "I" or x == y for x, y in zip(term, setting, strict=True))


def indices(subset):
    while subset:
        bit = subset & -subset
        yield bit.bit_length() - 1
        subset ^= bit


def candidate_settings(terms):
    # At each site, discard a prefix when another choice of axis covers a superset
    # of the same remaining terms. Every continuation of the first is dominated.
    current = {(1 << len(terms)) - 1: ""}
    for site in range(len(terms[0])):
        masks = [sum(1 << i for i, w in enumerate(terms) if w[site] in ("I", a)) for a in "XYZ"]
        next_level = {}
        for available, prefix in current.items():
            children = {available & mask: prefix + a for mask, a in zip(masks, "XYZ")}
            for child, s in children.items():
                if child and not any(child != other and child & other == child for other in children):
                    next_level[child] = s
        current = next_level
    maximal = {}
    containing = defaultdict(list)
    for option in sorted(current, key=int.bit_count, reverse=True):
        members = list(indices(option))
        rare = min(members, key=lambda i: len(containing[i]))
        if any(option & superset == option for superset in containing[rare]):
            continue
        maximal[option] = current[option]
        for i in members:
            containing[i].append(option)
    return maximal


def solve(path, time_limit):
    words = path.read_text(encoding="ascii").splitlines()
    if not words or any(len(w) != len(words[0]) or set(w) - set("IXYZ") for w in words):
        raise ValueError("Expected one fixed-width Pauli word per line")
    hard = []
    for word in sorted(set(words), key=lambda w: (w.count("I"), w)):
        if not any(covered(word, stronger) for stronger in hard):
            hard.append(word)
    settings = candidate_settings(hard)
    masks, labels = list(settings), list(settings.values())
    rows, cols = [], []
    for i, mask in enumerate(masks):
        members = list(indices(mask))
        rows.extend(members)
        cols.extend([i] * len(members))
    matrix = csc_matrix((np.ones(len(rows)), (rows, cols)), shape=(len(hard), len(masks)))
    sizes = np.ones(len(masks))
    rhs = np.ones(len(hard))
    lp = linprog(sizes, A_ub=-matrix, b_ub=-rhs, method="highs")
    if not lp.success:
        raise RuntimeError(lp.message)
    y = [max(0, round(float(v) * 1_000_000)) for v in -lp.ineqlin.marginals]
    divisor = reduce(gcd, y)
    y = [v // divisor for v in y]
    cap = max(sum(y[i] for i in indices(mask)) for mask in masks)
    lower = (sum(y) + cap - 1) // cap
    chosen = None
    for pool in (np.where(lp.x > 1e-9)[0], np.arange(len(masks))):
        result = milp(sizes[pool], integrality=np.ones(len(pool)), bounds=Bounds(0, 1),
                      constraints=LinearConstraint(matrix[:, pool], rhs, np.inf),
                      options={"time_limit": time_limit, "mip_rel_gap": 0})
        if result.x is not None:
            proposed = [labels[i] for i in pool[result.x > 0.5]]
            if all(any(covered(w, s) for s in proposed) for w in words):
                if chosen is None or len(proposed) < len(chosen):
                    chosen = proposed
        if chosen is not None and len(chosen) == lower:
            break
    if chosen is None:
        raise RuntimeError("No integer cover recovered within the time limit")
    return {"source": path.name, "bases": chosen, "upper": len(chosen), "lower": lower,
            "dual_cap": cap, "weights": {w: v for w, v in zip(hard, y) if v}}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--seconds", type=float, default=120, help="Time budget per integer solve")
    args = parser.parse_args()
    result = solve(args.input, args.seconds)
    args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(f"{args.input.name}: lower {result['lower']}, upper {result['upper']}")

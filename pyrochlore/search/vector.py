"""Across an hourglass use scalar-dressed vector contrasts that vanish by a threefold rotation."""

import crown
import pilot_extended as pe
import numpy as np
from scipy import sparse
from scipy.optimize import linprog
from itertools import product
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent


def zxy(d):
    s = (d - 1) / 2
    v = np.arange(d) - s
    plus = np.diag(np.sqrt((s - v[:-1]) * (s + v[:-1] + 1)), k=-1)
    return v, plus


def pdot(a, b):
    va, A = zxy(a)
    vb, B = zxy(b)
    return np.diag(np.kron(va, vb)) + (np.kron(A, B.T) + np.kron(A.T, B)) / 2


def extra(mask):
    dims = (2,) * 6 + tuple(3 if a else 1 for a in mask)
    strides = np.array([np.prod(dims[i + 1 :], dtype=int) for i in range(12)])
    occ = np.indices(dims, dtype="int8").reshape(12, -1).T
    occ = occ[occ.sum(axis=1) == 3 + sum(mask)]
    states = occ @ strides
    inv = np.full(np.prod(dims), -1, dtype=int)
    inv[states] = np.arange(len(occ))
    embed = lambda small, axes: pe.embed(small, axes, dims, occ, states, strides, inv)
    source = [pe.local(t)[:3] for t in (0, 1)]
    dot = pdot
    cache = {}

    def exchange(x, y):
        a, b = sorted([x, y])
        if (a, b) not in cache:
            cache[a, b] = embed(dot(dims[a], dims[b]), [a, b])
        return cache[a, b]

    outputs = {}
    for i in range(6):
        j = (i + 1) % 6
        k = (i - 1) % 6
        z = [k, 6 + k]
        v = [j, 6 + i]
        # A_vec = other ring spin + total outer pair; B_vec = other ring spin - half the outer pair.
        outer = []
        for side, axes in enumerate([[i, k, 6 + k], [i, j, 6 + i]]):
            ls = [embed(t, axes) for t in source[mask[axes[-1] - 6]]]
            outer.append(ls)
        for p, (left, right) in enumerate([(z, v), (v, z)]):
            I, J = outer[p], outer[1 - p]

            def sym(A, B):
                return (A @ B + B @ A) / 2

            X = exchange(left[0], right[0]) + exchange(left[1], right[0])
            Y = exchange(left[0], right[1]) + exchange(left[1], right[1])
            K = X - 0.5 * Y
            for b in range(4):
                KB = K if b == 0 else sym(J[b - 1], K)
                for a in range(4):
                    group = (a, b)
                    val = KB if a == 0 else sym(I[a - 1], KB)
                    outputs[group] = outputs.get(group, 0) + val
    return [outputs[a, b] for a in range(4) for b in range(4)]


def run():
    cases = sorted(set(crown.orbit(m) for m in product([0, 1], repeat=6)))
    masks = []
    for k in cases:
        mats = pe.build(k) + extra(k)
        masks.append((k, mats))
    x = (
        list(json.loads((HERE / "extended.json").read_text())["candidate"][1])
        + [0] * 16
    )
    x = np.array(x)
    cuts = []
    best = (-1, None)
    for it in range(260):
        rows = crown.evaluate(masks, x)
        if rows[0][0] > best[0]:
            best = (rows[0][0], x.tolist())
            (HERE / "vector.json").write_text(
                json.dumps({"iteration": it, "candidate": best}, indent=2)
            )
        cuts += [([-c for c in row[1][1:]] + [1], row[1][0]) for row in rows]
        bounds = (
            [(-0.06, 0.15), (0.025, 0.15), (-0.06, 0.06)]
            + [(-0.05, 0.05)] * 9
            + [(-0.06, 0.06)] * 16
            + [(-1, 0)]
        )
        res = linprog(
            [0] * len(x) + [-1],
            A_ub=[c[0] for c in cuts],
            b_ub=[c[1] for c in cuts],
            bounds=bounds,
            method="highs",
        )
        assert res.success
        print(it, rows[0][0], best[0], -res.fun, flush=True)
        if -res.fun - best[0] < 1e-6:
            break
        x = 0.35 * res.x[:-1] + 0.65 * np.array(best[1]) if it % 8 else res.x[:-1]


if __name__ == "__main__":
    run()

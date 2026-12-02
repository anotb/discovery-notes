"""Projected null operators on two adjacent tetrahedra around a shared ring vertex."""

import crown
import numpy as np
from scipy import sparse
from scipy.optimize import linprog
from itertools import product
from pathlib import Path
import json


def embed(small, axes, dims, occ, states, strides, inv):
    d = tuple(dims[k] for k in axes)
    sub = np.ravel_multi_index(occ[:, axes].T, d)
    rr, cc = np.where(abs(small) > 1e-12)
    xs = []
    ys = []
    vv = []
    for a, b in zip(rr, cc):
        active = np.flatnonzero(sub == a)
        dest = (
            states[active]
            + (np.array(np.unravel_index(b, d)) - np.array(np.unravel_index(a, d)))
            @ strides[axes]
        )
        target = inv[dest]
        assert (target >= 0).all()
        xs.append(active)
        ys.append(target)
        vv.append(np.full(len(active), small[a, b]))
    out = (
        sparse.csr_matrix(
            (np.concatenate(vv), (np.concatenate(xs), np.concatenate(ys))),
            shape=(len(occ), len(occ)),
        )
        if vv
        else sparse.csr_matrix((len(occ), len(occ)))
    )
    return out


def local(triplet):
    si = lambda a, b: crown.swap(a, b) / 2 - np.eye(16) / 4
    op0 = si(0, 1)
    op1 = si(0, 2) + si(0, 3)
    op2 = si(1, 2) + si(1, 3)
    op3 = si(2, 3)
    match0 = op0 @ op3
    match1 = (si(0, 2) @ si(1, 3) + si(0, 3) @ si(1, 2)) / 2
    inv = [op0 + op1, op2 + op3, match0 + 2 * match1]
    anis = [op0 - op1 / 2, op3 - op2 / 2, match0 - match1]
    outer_basis = (
        np.array([[1, 0, 0], [0, 1 / np.sqrt(2), 0], [0, 1 / np.sqrt(2), 0], [0, 0, 1]])
        if triplet
        else np.array([[0], [1 / np.sqrt(2)], [-1 / np.sqrt(2)], [0]])
    )
    U = np.kron(np.eye(4), outer_basis)
    return [U.T @ T @ U for T in inv + anis]


def build(mask):
    mats = crown.build(mask)
    dims = (2,) * 6 + tuple(3 if a else 1 for a in mask)
    strides = np.array([np.prod(dims[i + 1 :], dtype=int) for i in range(12)])
    occ = np.indices(dims, dtype="int8").reshape(12, -1).T
    occ = occ[occ.sum(axis=1) == 3 + sum(mask)]
    states = occ @ strides
    inv = np.full(np.prod(dims), -1, dtype=int)
    inv[states] = np.arange(len(occ))
    more = [sparse.csr_matrix(mats[0].shape) for _ in range(9)]
    for i in range(6):
        left = (i - 1) % 6
        axs = [[i, left, 6 + left], [i, (i + 1) % 6, 6 + i]]
        semis = [
            [
                embed(t, ax, dims, occ, states, strides, inv)
                for t in local(mask[ax[-1] - 6])
            ]
            for ax in axs
        ]
        for a in range(3):
            for b in range(3):
                A, B = semis
                prod = A[a] @ B[b + 3] + B[a] @ A[b + 3]
                more[3 * a + b] += (prod + prod.T) / 2
    return mats + more


def run():
    cases = sorted(set(crown.orbit(m) for m in product([0, 1], repeat=6)))
    masks = [(k, build(k)) for k in cases]
    x = np.zeros(12)
    x[:3] = [0.0368494, 0.0819502, 0.00222535]
    cuts = []
    best = (-1, None)
    outdir = Path(__file__).resolve().parent
    for iteration in range(120):
        rows = crown.evaluate(masks, x)
        if rows[0][0] > best[0]:
            best = (rows[0][0], x.tolist())
            out = {
                "iteration": iteration,
                "candidate": best,
                "sectors": [
                    {
                        "sector": str(s),
                        "dimension": next(m[0].shape[0] for k, m in masks if k == s),
                        "energy": e,
                    }
                    for e, _, s in rows
                ],
            }
            (outdir / "extended.json").write_text(json.dumps(out, indent=2))
        cuts += [([-c for c in row[1][1:]] + [1], row[1][0]) for row in rows]
        bounds = (
            [(-0.03, 0.13), (0.035, 0.13), (-0.04, 0.04)]
            + [(-0.024, 0.024)] * 9
            + [(-1, 0)]
        )
        res = linprog(
            [0] * 12 + [-1],
            A_ub=[c[0] for c in cuts],
            b_ub=[c[1] for c in cuts],
            bounds=bounds,
            method="highs",
        )
        assert res.success
        print(iteration, rows[0][0], best[0], -res.fun, flush=True)
        if -res.fun - best[0] < 1e-6:
            break
        # Damp a cutting-plane step where the master has many flat directions.
        x = (
            0.45 * res.x[:-1] + 0.55 * np.array(best[1])
            if iteration % 5
            else res.x[:-1]
        )
    return masks


if __name__ == "__main__":
    run()

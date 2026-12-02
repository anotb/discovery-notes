"""Spin-half pyrochlore crown. Independent local exchange operators and exact orbit constraints."""

import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh
from scipy.optimize import linprog
from pathlib import Path
import json


def swap(a, b):
    eye = np.eye(16)
    return eye.reshape((2,) * 4 + (16,)).swapaxes(a, b).reshape(16, 16)


def projected_terms(triplet):
    # Four sites in the order ring i, ring i+1, outer left, outer right.
    inner = swap(0, 1)
    outer = swap(2, 3)
    mixed = [swap(a, b) for a in (0, 1) for b in (2, 3)]
    spin = lambda s: s / 2 - np.eye(16) / 4
    ring = spin(inner)
    q = inner @ outer - (mixed[0] @ mixed[3] + mixed[1] @ mixed[2]) / 2
    all_terms = [ring / 2, spin(outer) - ring, sum(map(spin, mixed)) - 4 * ring, q]
    outer_basis = (
        np.array([[1, 0, 0], [0, 1 / np.sqrt(2), 0], [0, 1 / np.sqrt(2), 0], [0, 0, 1]])
        if triplet
        else np.array([[0], [1 / np.sqrt(2)], [-1 / np.sqrt(2)], [0]])
    )
    U = np.kron(np.eye(4), outer_basis)
    return [U.T @ T @ U for T in all_terms]


def orbit(mask):
    return min(
        tuple(mask[(sign * i + b) % 6] for i in range(6))
        for sign in (-1, 1)
        for b in range(6)
    )


def build(mask):
    dims = (2,) * 6 + tuple(3 if a else 1 for a in mask)
    strides = np.array([np.prod(dims[i + 1 :], dtype=int) for i in range(12)])
    occ = np.indices(dims, dtype="int8").reshape(12, -1).T
    occ = occ[occ.sum(axis=1) == 3 + sum(mask)]
    states = occ @ strides
    inverse = np.full(np.prod(dims), -1, dtype=int)
    inverse[states] = np.arange(len(occ))
    mats = [sparse.csr_matrix((len(occ), len(occ))) for _ in range(4)]
    for i in range(6):
        axes = [i, (i + 1) % 6, 6 + i]
        d = tuple(dims[k] for k in axes)
        c = occ[:, axes]
        sub = np.ravel_multi_index(c.T, d)
        for layer, mat in enumerate(projected_terms(mask[i])):
            rows, cols = np.where(abs(mat) > 1e-12)
            entries = []
            x = []
            y = []
            for a, b in zip(rows, cols):
                active = np.flatnonzero(sub == a)
                dest = (
                    states[active]
                    + (
                        np.array(np.unravel_index(b, d))
                        - np.array(np.unravel_index(a, d))
                    )
                    @ strides[axes]
                )
                destination = inverse[dest]
                assert np.min(destination, initial=0) >= 0
                x.extend(active)
                y.extend(destination)
                entries.extend(np.repeat(mat[a, b], len(active)))
            mats[layer] += sparse.csr_matrix((entries, (x, y)), shape=mats[layer].shape)
    return mats


def hamiltonian(mats, x):
    return sum((w * m for w, m in zip(x, mats[1:])), mats[0])


def evaluate(masks, x):
    rows = []
    for mask, mats in masks:
        h = hamiltonian(mats, x)
        v0 = np.random.default_rng(21435).normal(size=h.shape[0])
        if h.shape[0] < 60:
            ev, vec = np.linalg.eigh(h.toarray())
            v = vec[:, 0]
        else:
            ev, vec = eigsh(h, k=1, which="SA", v0=v0, tol=1e-11)
            v = vec[:, 0]
        rows.append((float(ev[0]), [float(v @ (m @ v)) for m in mats], mask))
    return sorted(rows)


def load_blocks():
    from itertools import product

    cases = sorted(set(orbit(m) for m in product([0, 1], repeat=6)))
    return [(k, build(k)) for k in cases]


if __name__ == "__main__":
    masks = load_blocks()
    x = np.array([0.0381414, 0.0817957, 0.0])
    first = evaluate(masks, x)
    print("reduced reference", first[0], flush=True)
    assert abs(first[0][0] + 0.550158) < 0.00002
    cuts = []
    best = (-1, None)
    for iteration in range(55):
        rows = evaluate(masks, x)
        if rows[0][0] > best[0]:
            best = (rows[0][0], x.tolist())
        cuts += [([-c for c in row[1][1:]] + [1], row[1][0]) for row in rows]
        res = linprog(
            [0, 0, 0, -1],
            A_ub=[c[0] for c in cuts],
            b_ub=[c[1] for c in cuts],
            bounds=[(-0.08, 0.17), (0.02, 0.14), (-0.07, 0.07), (-1, 0)],
            method="highs",
        )
        assert res.success
        print(iteration, rows[0][0], x.tolist(), rows[0][2], -res.fun, flush=True)
        if -res.fun - best[0] < 1e-7:
            break
        x = res.x[:3]
    out = {
        "reference": first[0][0],
        "candidate": best,
        "relaxation_upper": -res.fun,
        "sectors": [
            {"sector": str(s), "energy": e} for e, _, s in evaluate(masks, best[1])
        ],
    }
    Path(__file__).with_name("pilot.json").write_text(json.dumps(out, indent=2))

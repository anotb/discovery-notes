"""Build replica witnesses on literal spin bits before projecting onto symmetric copies."""

import os

os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["OMP_NUM_THREADS"] = "2"
from collections import Counter
from itertools import combinations
from math import comb
from pathlib import Path
import json
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh

HERE = Path(__file__).parent


def tree_signature(edges):
    adj = [[] for _ in range(len(edges) + 1)]
    for v, w in edges:
        adj[v].append(w)
        adj[w].append(v)

    def rooted(v, p):
        return "(" + "".join(sorted(rooted(w, v) for w in adj[v] if w != p)) + ")"

    return min(rooted(v, -1) for v in range(len(adj)))


def shapes(k):
    possibilities = [[(0, 1)]]
    for size in range(2, k + 1):
        seen = {}
        for tree in possibilities:
            degree = Counter(j for e in tree for j in e)
            for vertex, count in degree.items():
                if count == 4:
                    continue
                candidate = tree + [(vertex, size)]
                seen.setdefault(tree_signature(candidate), candidate)
        possibilities = list(seen.values())
    if k == 6:
        possibilities.append([(i, (i + 1) % 6) for i in range(6)])
    if k == 7:
        possibilities.append([(i, (i + 1) % 6) for i in range(6)] + [(0, 6)])
    return possibilities


def incidence(edges):
    n = max(v for pair in edges for v in pair) + 1
    inc = np.zeros((n, len(edges)), dtype=np.int64)
    for k, edge in enumerate(edges):
        inc[list(edge), k] = 1
    return inc


def symmetric_kernel(edges, m, return_embedding=False):
    k = len(edges)
    inc = incidence(edges)
    meet = inc.T @ inc
    adj = meet - 2 * np.eye(k, dtype=np.int64)
    # Each unordered pair of copies contributes one inter-copy term.
    weights = np.kron(np.eye(m, dtype=np.int64), (m - 1) * adj) - np.kron(
        np.ones((m, m), dtype=np.int64) - np.eye(m, dtype=np.int64), meet
    )
    spin = k * m
    labels = np.array(
        [
            sum(1 << s for s in picked)
            for picked in combinations(range(spin), spin // 2)
        ],
        dtype=np.int64,
    )
    inv = np.full(2**spin, -1, dtype=np.int64)
    inv[labels] = np.arange(len(labels))
    # Symmetric-copy projector: group actual spin configurations by the unordered
    # multiset of their m complete k-bit strings, then sum orbit matrix elements.
    chunks = (labels[:, None] >> (k * np.arange(m))) % (2**k)
    sorted_chunks = np.sort(chunks, axis=1)
    keys = sorted_chunks @ ((2**k) ** np.arange(m))
    _, orbit, g = np.unique(keys, return_inverse=True, return_counts=True)
    diameter = len(g)
    matrix = sp.csr_matrix((diameter, diameter), dtype=np.int64)
    diag = np.zeros(len(labels), dtype=np.int64)
    for u, v in zip(*np.nonzero(np.triu(weights, 1))):
        w = weights[u, v]
        differ = ((labels >> u) ^ (labels >> v)) & 1
        diag += w * (1 - 2 * differ)
        right = np.flatnonzero(differ)
        left = inv[labels[right] ^ ((1 << u) + (1 << v))]
        assert np.all(left >= 0)
        matrix += sp.coo_matrix(
            (np.full(len(right), 2 * w), (orbit[left], orbit[right])),
            shape=matrix.shape,
        ).tocsr()
    diagonal = np.zeros(diameter, dtype=np.int64)
    np.add.at(diagonal, orbit, diag)
    matrix += sp.diags(diagonal, dtype=np.int64, format="csr")
    assert not (matrix - matrix.T).nnz and g.sum() == comb(spin, spin // 2)
    if return_embedding:
        transform = sp.coo_matrix(
            (np.ones(len(labels), dtype=np.int64), (labels, orbit)),
            shape=(2**spin, len(g)),
        ).tocsr()
        return matrix, g, 4 * m * (m - 1) * k, transform
    return matrix, g, 4 * m * (m - 1) * k


def graph_label(edges):
    return (
        tree_signature(edges)
        if len(set(x for p in edges for x in p)) == len(edges) + 1
        else "cycle" + str(len(edges))
    )

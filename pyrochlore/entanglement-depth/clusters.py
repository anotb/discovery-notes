"""Certified lower bounds on k-producible energy from symmetric copies of each cluster."""

import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
from collections import Counter
from itertools import combinations, combinations_with_replacement
from math import factorial, prod
import numpy as np
from scipy import sparse


def shapes(k):
    if not 1 <= k <= 7:
        raise ValueError("This enumeration is proved only up to seven diamond edges.")
    trees = [[(0, 1)]]
    for n in range(2, k + 1):
        distinct = {}
        for old in trees:
            for site in range(n):
                if sum(site in edge for edge in old) >= 4:
                    continue
                new = old + [(site, n)]
                graph = [[] for _ in range(n + 1)]
                for a, b in new:
                    graph[a].append(b)
                    graph[b].append(a)

                def rooted(v, prev):
                    return (
                        "("
                        + "".join(sorted(rooted(w, v) for w in graph[v] if w != prev))
                        + ")"
                    )

                key = min(rooted(root, -1) for root in range(n + 1))
                distinct.setdefault(key, new)
        trees = list(distinct.values())
    for edges in trees:
        yield [set(pair) for pair in edges]
    if k == 6:
        yield [{i, (i + 1) % 6} for i in range(6)]
    if k == 7:
        yield [{i, (i + 1) % 6} for i in range(6)] + [{0, 6}]


def system(edges, copies):
    k = len(edges)
    m = copies
    neighbors = [(i, j) for i, j in combinations(range(k), 2) if edges[i] & edges[j]]
    interactions = []
    for a in range(m):
        interactions.extend((a * k + i, a * k + j, m - 1) for i, j in neighbors)
        for b in range(a):
            interactions.extend((a * k + i, b * k + i, -2) for i in range(k))
            for i, j in neighbors:
                interactions.extend(
                    [(a * k + i, b * k + j, -1), (a * k + j, b * k + i, -1)]
                )
    occ = [
        tuple(x)
        for x in combinations_with_replacement(range(1 << k), m)
        if sum(w.bit_count() for w in x) == k * m // 2
    ]
    weights = np.array(
        [factorial(m) // prod(factorial(v) for v in Counter(x).values()) for x in occ],
        dtype=np.int64,
    )
    index = {state: j for j, state in enumerate(occ)}
    rr = []
    cc = []
    vv = []
    for row, x in enumerate(occ):
        bits = sum(w << (k * a) for a, w in enumerate(x))
        out = Counter()
        for i, j, w in interactions:
            unequal = ((bits >> i) ^ (bits >> j)) & 1
            out[row] += -w if unequal else w
            if unequal:
                words = list(x)
                ai, ii = divmod(i, k)
                aj, jj = divmod(j, k)
                words[ai] ^= 1 << ii
                words[aj] ^= 1 << jj
                out[index[tuple(sorted(words))]] += 2 * w
        for col, v in out.items():
            if v:
                rr.append(row)
                cc.append(col)
                vv.append(v)
    H = sparse.csr_matrix((vv, (rr, cc)), shape=(len(occ), len(occ)), dtype=np.int64)
    G = sparse.diags(weights, format="csr", dtype=np.int64)
    B = G @ H
    assert (B - B.T).nnz == 0
    fac = 4 * m * (m - 1)
    return B, weights, fac

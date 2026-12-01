"""Exact ten-link check on a held-out 4-by-2 lattice with brute-force graph classification."""

import json
from refinement import State, automaton, probability
import numpy as np


def connected(bits, edges, target):
    todo = [(0, 0)]
    seen = set(todo)
    while todo:
        u = todo.pop()
        for i, (a, b) in enumerate(edges):
            if bits >> i & 1 and u in (a, b):
                w = b if u == a else a
                if w not in seen:
                    seen.add(w)
                    todo.append(w)
    return target in seen


def run():
    nx, ny = 4, 2
    opposite = (nx - 1, ny - 1)
    edges = [
        (u, v)
        for u in [(x, y) for y in range(ny) for x in range(nx)]
        for v in [(u[0] + 1, u[1]), (u[0], u[1] + 1)]
        if v[0] < nx and v[1] < ny
    ]
    n = len(edges)
    assert n == 10
    index = {frozenset(pair): i for i, pair in enumerate(edges)}
    initial = [(0, 0), (1, 0), (2, 0), (2, 1), (3, 1)]
    path = [index[frozenset([u, v])] for u, v in zip(initial, initial[1:])]
    bits = sum(1 << p for p in path)
    idx = np.arange(1 << n, dtype=np.uint32)
    marked = np.asarray([connected(v, edges, opposite) for v in range(1 << n)])
    on_string = idx & bits == bits
    bdd = automaton(edges, (0, 0), opposite)
    for raw in range(1 << n):
        node = bdd[1]
        for i, level in enumerate(bdd[0]):
            if node < 0:
                break
            node = level[node][(raw >> i) & 1]
        assert (node == 0) == marked[raw]
    outputs = []
    for js in (2, 4, 5):
        for r in (10, 20):
            g = {k: [] for k in ("RZ", "ZA", "XA", "RX", "ZB", "XB")}
            for i in range(n):
                g["RZ"].append(("Z", (i,), 4 / r))
                g["RX"].append(("X", (i,), 1 / r))
            for x in range(nx):
                for y in range(ny):
                    u = (x, y)
                    tag = "A" if (x + y) % 2 == 0 else "B"
                    qs = tuple(i for i, pair in enumerate(edges) if u in pair)
                    g["Z" + tag].append(
                        ("Z", qs, (-js if u in [(0, 0), opposite] else js) / r)
                    )
                    if x + 1 < nx and y + 1 < ny:
                        around = [u, (x + 1, y), (x + 1, y + 1), (x, y + 1)]
                        qs = tuple(
                            index[frozenset([v, around[(j + 1) % 4]])]
                            for j, v in enumerate(around)
                        )
                        g["X" + ("B" if tag == "A" else "A")].append(("X", qs, 1 / r))
            full = np.zeros(1 << n, complex)
            full[bits] = 1
            chain = State([i in path for i in range(n)], 32, 1e-14)
            for s in range(1, 4 * r // 5 + 1):
                for group in ("RZ", "ZA", "XA", "RX", "ZB", "XB"):
                    for k, support, angle in g[group]:
                        mask = sum(1 << j for j in support)
                        v = (
                            full[idx ^ mask]
                            if k == "X"
                            else full * (1.0 - 2.0 * (np.bitwise_count(idx & mask) % 2))
                        )
                        full = np.cos(angle) * full + 1j * np.sin(angle) * v
                for group in (() if s == 1 else ("ZA", "RZ", "ZB")) + (
                    "XA",
                    "RX",
                    "XB",
                ):
                    for k, support, angle in g[group]:
                        chain.gate(support, angle, k)
                if s in (2 * r // 5, 4 * r // 5):
                    p, norm = chain.observe([{i} for i in path])
                    c = probability(chain.a, bdd) / norm
                    exact_c = float(np.sum(abs(full[marked]) ** 2))
                    exact_p = float(np.sum(abs(full[on_string]) ** 2))
                    assert max(abs(exact_c - c), abs(exact_p - p / norm)) < 2e-12
                    outputs.append(
                        dict(
                            star=js,
                            dt=1 / r,
                            time=s / r,
                            exact_connected=exact_c,
                            exact_original=exact_p,
                            connectivity_abs_error=abs(exact_c - c),
                            staircase_abs_error=abs(exact_p - p / norm),
                        )
                    )
    return outputs


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))

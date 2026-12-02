import json
from pathlib import Path
from collections import Counter
import igraph

from covers import bicycle, voltage_system, matrices, pivots, nullspace

HERE = Path(__file__).resolve().parent
A = [(3, 0), (0, 1), (0, 2)]
B = [(0, 3), (1, 0), (2, 0)]


def support(v):
    while v:
        a = v & -v
        yield a.bit_length() - 1
        v -= a


def graph(x, z, n):
    return igraph.Graph(
        n=n + len(x) + len(z),
        edges=[(n + r, j) for r, row in enumerate(x + z) for j in support(row)],
    )


def canonical(x, z, n):
    g = graph(x, z, n)
    colors = [0] * n + [1] * len(x) + [2] * len(z)
    p = g.canonical_permutation(color=colors)
    canonical_graph = g.permute_vertices(p)
    return tuple(
        sorted(tuple(sorted((u, v))) for u, v in canonical_graph.get_edgelist())
    )


def records():
    X, Z = bicycle(6, 6, A, B)
    E, b, _ = voltage_system(X, Z, 72)
    classes = {}
    instances = {}
    for mask in range(1 << len(b)):
        s = 0
        for j in support(mask):
            s ^= b[j]
        x, z = matrices(X, Z, 72, E, s)
        k = 144 - len(pivots(x)) - len(pivots(z))
        key = canonical(x, z, 144)
        if key not in classes:
            classes[key] = mask
            instances[mask] = {
                "k": k,
                "x": list(map(hex, x)),
                "z": list(map(hex, z)),
                "covers": [],
            }
        rep = instances[classes[key]]
        assert rep["k"] == k
        rep["covers"].append(mask)
    (HERE / "classes.json").write_text(json.dumps(instances, separators=(",", ":")))
    print(
        "CSS sector preserving isomorphism classes:",
        len(instances),
        Counter(v["k"] for v in instances.values()),
    )


if __name__ == "__main__":
    records()

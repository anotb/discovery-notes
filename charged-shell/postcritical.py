"""Count the descending directions on the finite high-strength range and at infinity."""

from pathlib import Path
from fractions import Fraction as F
import json
import argparse
from certify import (
    B,
    ctx,
    np,
    arb_mat,
    geometry_matrices,
    nominal,
    bound,
    RANGES,
    SCALE,
    dyadic_matrix,
    verify_inertia,
    precondition,
)
from flex import equations, add, mul

HERE = Path(__file__).resolve().parent


def tail(S, K, kind):
    r, A, L, W = S[0]
    positive = arb_mat(A)
    if kind == "yukawa":
        ratio = (r / K + 1 / K**2).upper()
    else:
        ratio = (r**2 / (K + 2)).upper()
    positive -= L * ratio
    negative = -L + W * (r**2 / 2).upper()
    for d, a, l, w in S[1:]:
        assert d > r
        if kind == "yukawa":
            diff = d - r
            assert K * diff > 1
            e = (-K * diff).exp()
            loss = e * r**3 * (1 / (K * d**2) + 1 / (K**2 * d**3))
            squeeze = e * r**2 * (K / d**3 + 3 / d**4 + 3 / (K * d**5))
            diag = e * r**2 * (1 + 1 / (K * d)) / 2
        else:
            assert (d / r).log() * (K + 2) > 1
            e = (r / d) ** K
            loss = e * r**4 / ((K + 2) * d**2)
            squeeze = e * (K + 2) * r**2 / d**4
            diag = e * r**2 / 2
        positive -= l * loss.upper()
        negative += a * squeeze.upper() + w * diag.upper()
    # Prove positive definiteness of the 56-dimensional restriction.
    ev, V = np.linalg.eigh(np.array(A.tolist(), dtype=float))
    columns = dyadic_matrix(V[:, -56:])
    G = columns.transpose() * positive * columns
    P = precondition(np.array(G.tolist(), dtype=float))
    assert P is not None
    verify_inertia(G, P, 0)
    # These five directions exactly annihilate the nearest-pair stretching
    # matrix. Its unbounded coefficient can therefore be omitted on this space.
    rows, scales = equations()
    flexes = [
        [(F(a), F(b)) for a, b in v]
        for v in json.loads((HERE / "flexes.json").read_bytes())
    ]
    assert len(flexes) == 5 and all(len(v) == 61 for v in flexes)
    columns = []
    phi = (1 + B(5).sqrt()) / 2
    for v in flexes:
        for row in rows:
            s = (F(0), F(0))
            for a, b in zip(row, v):
                s = add(s, mul(a, b))
            assert s == (0, 0)
        columns.append([(B(x) + B(y) * phi) * m for (x, y), m in zip(v, scales)])
    T = arb_mat(columns).transpose()
    G = -T.transpose() * negative * T
    P = precondition(np.array(G.tolist(), dtype=float))
    assert P is not None
    verify_inertia(G, P, 0)
    print(
        "All parameters >=",
        float(K),
        "have 56 ascending and five descending directions.",
    )


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("kind", choices=RANGES)
    ap.add_argument("--verify", action="store_true")
    args = ap.parse_args()
    kind = args.kind
    S = geometry_matrices()
    M = nominal(S)
    start = RANGES[kind][1]
    K = 300
    tail(S, B(K), kind)
    path = HERE / (kind + "-post.json")
    todo = [(start, K * SCALE)]
    leaves = []
    if args.verify:
        leaves = json.loads(path.read_bytes())
        assert (
            leaves[0][0] == start
            and leaves[-1][1] == K * SCALE
            and all(a < b for a, b in leaves)
        )
        assert all(x[1] == y[0] for x, y in zip(leaves, leaves[1:]))
        todo = leaves.copy()
    while todo:
        a, b = todo.pop()
        lower = bound(M, a / SCALE, b / SCALE, kind)
        upper = bound(M, a / SCALE, b / SCALE, kind, upper=True)
        ok = True
        for G in (lower, upper):
            z, U = np.linalg.eigh(G)
            if (z < 0).sum() != 5:
                ok = False
                break
            if args.verify:
                mat = bound(
                    S, B(F(a, SCALE)), B(F(b, SCALE)), kind, True, upper=G is upper
                )
                verify_inertia(mat, U / np.sqrt(abs(z)), 5)
        if args.verify:
            assert ok
        elif ok:
            leaves.append((a, b))
        else:
            assert b - a >= 2
            c = (a + b) // 2
            todo.extend([(a, c), (c, b)])
    if not args.verify:
        leaves.sort()
        path.write_text(json.dumps(leaves) + "\n")
    print(kind, len(leaves), "postcritical intervals, all with index five.")


if __name__ == "__main__":
    main()

"""Enumerate CSS-preserving two-sheet Tanner graph covers, fixing sheet labels on a spanning tree."""

from collections import Counter

if not __debug__:
    raise RuntimeError("Run Python without -O to enable every check.")


def pivots(rows):
    echelon = {}
    for v in rows:
        while v:
            k = v.bit_length() - 1
            if k not in echelon:
                echelon[k] = v
                break
            v ^= echelon[k]
    return echelon


def nullspace(rows, n):
    echelon = pivots(rows)
    basis = []
    for j in range(n):
        if j not in echelon:
            v = 1 << j
            for k in sorted(echelon):
                if (echelon[k] & v).bit_count() % 2:
                    v ^= 1 << k
            assert all(not (v & r).bit_count() % 2 for r in rows)
            basis.append(v)
    return basis


def bicycle(l, m, A, B):
    h = l * m

    def qubits(i, j, offset, shifts, sign):
        return {
            offset + ((i + sign * x) % l) * m + (j + sign * y) % m for x, y in shifts
        }

    X = [
        qubits(i, j, 0, A, 1) | qubits(i, j, h, B, 1)
        for i in range(l)
        for j in range(m)
    ]
    Z = [
        qubits(i, j, 0, B, -1) | qubits(i, j, h, A, -1)
        for i in range(l)
        for j in range(m)
    ]
    return X, Z


def voltage_system(X, Z, n):
    checks = X + Z
    vertices = n + len(checks)
    parents = list(range(vertices))

    def root(v):
        while parents[v] != v:
            parents[v] = parents[parents[v]]
            v = parents[v]
        return v

    E = {}
    equations = []
    for j, qs in enumerate(checks):
        for q in sorted(qs):
            i = len(E)
            E[j, q] = i
            left, right = root(n + j), root(q)
            if left != right:
                parents[left] = right
                equations.append(1 << i)
    assert len(equations) == vertices - 1
    overlap_counts = Counter()
    for i, a in enumerate(X):
        for j, b in enumerate(Z, len(X)):
            overlap = a & b
            assert len(overlap) % 2 == 0
            if overlap:
                overlap_counts[len(overlap)] += 1
                equations.append(sum((1 << E[i, q]) | (1 << E[j, q]) for q in overlap))
    basis = nullspace(equations, len(E))
    return E, basis, overlap_counts


def matrices(X, Z, n, E, s):
    matrices = []
    for start, checks in ((0, X), (len(X), Z)):
        rows = []
        for i, r in enumerate(checks, start):
            for t in range(2):
                rows.append(sum(1 << (q + n * (t ^ (s >> E[i, q] & 1))) for q in r))
        matrices.append(rows)
    return matrices


if __name__ == "__main__":
    A = [(3, 0), (0, 1), (0, 2)]
    B = [(0, 3), (1, 0), (2, 0)]
    X, Z = bicycle(6, 6, A, B)
    E, b, over = voltage_system(X, Z, 72)
    print(
        "Voltage variables, quotient dimension, overlaps:",
        len(E),
        len(b),
        over,
        flush=True,
    )
    if len(b) <= 16:
        stat = Counter()
        s = 0
        for i in range(1 << len(b)):
            if i:
                s ^= b[(i & -i).bit_length() - 1]
            x, z = matrices(X, Z, 72, E, s)
            assert all(not (a & c).bit_count() % 2 for a in x for c in z)
            stat[144 - len(pivots(x)) - len(pivots(z))] += 1
        print("Dimensions", stat)

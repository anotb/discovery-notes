"""Eight-step exact dense control for the layer rearrangement on 3x3 sites."""

import json
from late import MODEL
from simulate import State
import numpy as np


def main():
    edges = [
        (u, v)
        for u in [(x, y) for x in range(3) for y in range(3)]
        for v in [(u[0] + 1, u[1]), (u[0], u[1] + 1)]
        if max(v) < 3
    ]
    n = len(edges)
    index = {frozenset(e): i for i, e in enumerate(edges)}
    link = lambda a, b: index[frozenset([a, b])]
    pauli = {k: [] for k in ["I", "II", "XA", "ZA", "XB", "ZB"]}
    for i in range(n):
        pauli["I"].append(("Z", (i,), 0.4))
        pauli["II"].append(("X", (i,), 0.1))
    for x in range(3):
        for y in range(3):
            site = (x, y)
            star = tuple(i for i, e in enumerate(edges) if site in e)
            c = -0.2 if site in [(0, 0), (2, 2)] else 0.2
            pauli["Z" + ("A" if (x + y) % 2 == 0 else "B")].append(("Z", star, c))
            if x < 2 and y < 2:
                cycle = [(x, y), (x + 1, y), (x + 1, y + 1), (x, y + 1)]
                plaquette = tuple(
                    link(q, cycle[(k + 1) % 4]) for k, q in enumerate(cycle)
                )
                pauli["X" + ("A" if (x + y + 1) % 2 == 0 else "B")].append(
                    ("X", plaquette, 0.1)
                )
    chain = [(0, 0), (1, 0), (1, 1), (2, 1), (2, 2)]
    goal = {link(q, r) for q, r in zip(chain, chain[1:])}
    mask = sum(1 << q for q in goal)
    psi = np.zeros(1 << n, complex)
    psi[mask] = 1
    mps = State([i in goal for i in range(n)], 1 << (n // 2), 1e-14)
    indices = np.arange(len(psi), dtype=np.uint32)

    def dense(gate):
        nonlocal psi
        kind, s, a = gate
        pauli_mask = sum(1 << i for i in s)
        if kind == "X":
            product = psi[indices ^ pauli_mask]
        else:
            product = psi * (1.0 - 2.0 * (np.bitwise_count(indices & pauli_mask) % 2))
        psi = np.cos(a) * psi + 1j * np.sin(a) * product

    rows = []
    for step in range(1, 9):
        for layer in ["I", "ZA", "XA", "II", "ZB", "XB"]:
            for gate in pauli[layer]:
                dense(gate)
        for layer in ([] if step == 1 else ["ZA", "I", "ZB"]) + ["XA", "II", "XB"]:
            for kind, s, a in pauli[layer]:
                mps.gate(s, a, kind)
        q, norm = mps.observe([{i} for i in goal])
        p = float(np.sum(np.abs(psi[(indices & mask) == mask]) ** 2))
        assert abs(q / norm - p) < 2e-12 and abs(norm - 1) < 1e-12
        rows.append(
            dict(
                step=step,
                dense_literal_partition_order=p,
                reduced_mps=q / norm,
                abs_error=abs(p - q / norm),
            )
        )
    summary = dict(sites=[3, 3], links=n, controls=rows)
    return summary


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))

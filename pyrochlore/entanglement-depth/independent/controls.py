"""Check the single-block functional on direct pure states in the full spin register."""

import numpy as np
from itertools import combinations
from replicas import incidence

PAULI = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]]) / 2


def spins(psi, k):
    tensor = psi.reshape([2] * k)
    values = []
    for i in range(k):
        a = np.moveaxis(tensor, k - 1 - i, 0).reshape(2, -1)
        rho = a @ a.conj().T
        values.append([np.trace(rho @ s).real for s in PAULI])
    return np.array(values)


def exchange(psi, i, j):
    x = np.arange(len(psi))
    different = (x >> i ^ x >> j) & 1
    y = x ^ (different << i) ^ (different << j)
    return np.vdot(psi, psi[y]).real / 2 - 0.25


def check(edges, psi):
    k = len(edges)
    psi = psi / np.linalg.norm(psi)
    both = np.kron(psi, psi)
    inc = incidence(edges)
    nb = [(i, j) for i, j in combinations(range(k), 2) if (inc[:, i] * inc[:, j]).sum()]
    f = sum(exchange(psi, i, j) for i, j in nb) - 0.5 * np.sum(
        (inc @ spins(psi, k)) ** 2
    )
    direct = sum(exchange(both, i, j) + exchange(both, k + i, k + j) for i, j in nb) / 2
    for t in inc:
        v = np.flatnonzero(t)
        for i in v:
            for j in v:
                direct -= exchange(both, i, k + j) / 2
    assert abs(direct - f) < 2e-12
    return f


def main():
    xyz = np.random.default_rng(8436)
    for k in (1, 2, 4, 6):
        e = (
            [(i, i + 1) for i in range(k)]
            if k < 6
            else [(i, (i + 1) % 6) for i in range(6)]
        )
        q = xyz.standard_normal(2**k) + 1j * xyz.standard_normal(2**k)
        check(e, q)
    assert abs(check([(0, 1)], np.array([1, 1j])) + 0.25) < 1e-12
    assert abs(check([(0, 1), (1, 2)], np.array([0, 1, -1, 0])) + 0.75) < 1e-12
    print(
        "One-site minimum -1/4, dimer singlet -3/4, direct complex-state replica identity verified."
    )


if __name__ == "__main__":
    main()

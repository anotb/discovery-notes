"""Look for a diagonal lower bound to the reduced voltage quadratic; certify it with Arb."""

import json

import numpy as np
from scipy.optimize import linprog
from flint import fmpq

from verify import lower, load, HERE


def fit(H, scale, const, buses, keep):
    n = len(keep)
    S = float(scale)
    x = np.array([[complex(H[i, j]) for j in range(n)] for i in range(n)]) * S
    lo = np.array([float(buses[i][12] ** 2) for i in keep])
    hi = np.array([float(buses[i][11] ** 2) for i in keep])
    K = np.block([[np.diag(-lo), np.eye(n)], [np.diag(-hi), np.eye(n)]])
    rhs = np.zeros(2 * n)
    best = (-1e20, np.zeros(n))
    d = np.zeros(n)
    for step in range(160):
        eigen, v = np.linalg.eigh(x - np.diag(d))
        shift = min(eigen[0], 0) - 1e-7
        candidate = d + shift
        objective = np.minimum(candidate * lo, candidate * hi).sum()
        if objective > best[0]:
            best = (objective, candidate)
        # End after converging to a small dual gap or at the fixed iteration budget.
        a = v[:, :5]
        cut = np.abs(a.T) ** 2
        rhs = np.r_[rhs, eigen[:5] + cut @ d]
        K = np.vstack((K, np.block([cut, np.zeros((5, n))])))
        lp = linprog(
            np.r_[np.zeros(n), -np.ones(n)],
            A_ub=K,
            b_ub=rhs,
            bounds=[(-8, 8)] * n + [(None, None)] * n,
            method="highs",
        )
        if not lp.success:
            break
        d = lp.x[:n]
        if -lp.fun - best[0] < 1e-5:
            break
    sd = [fmpq(round(float(v) * 10**9), 10**9) for v in best[1]]
    (HERE / "inputs/diagonal.json").write_text(
        json.dumps([str(v) for v in sd], indent=2) + "\n"
    )
    print("iterations", step + 1)


if __name__ == "__main__":
    print(lower(load(), fit)["diagonal"])

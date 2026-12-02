"""Two training iterations for the current-only redesign; the frozen design is in trim.json."""

from verify import (
    CASE,
    ROOT,
    coils,
    path,
    field,
    surface_grid,
    np,
    json,
    sqrt,
    brentq,
    get_num_threads,
    set_num_threads,
)
from scipy.optimize import linprog

base = coils("candidate-short", 96)


def greene(w):
    co = base.copy()
    co[3:] *= np.tile(np.repeat(1 + np.array(w), 96), 6)

    def four(x):
        return path(*x, co, 64, 4)[-1]

    rx = brentq(lambda r: path(r, 0.0, co, 64, 2)[-1, 1], 0.982, 0.994)
    x = np.array([rx, 0.0])
    # During training only, Newton-refine the finite-step return map.
    for _ in range(12):
        error = four(x) - x
        jac = np.column_stack(
            [(four(x + d) - four(x - d)) / 2.0e-6 for d in np.eye(2) * 1.0e-6]
        )
        if np.linalg.norm(error) < 5.0e-13:
            break
        x -= np.linalg.solve(jac - np.eye(2), error)
    assert np.linalg.norm(four(x) - x) < 1.0e-8
    return (2 - np.trace(jac)) / 4


def sampled_fields(nq, t, p):
    s, norm, area = surface_grid(CASE["boundary"], t, p)
    co = coils("candidate-short", nq)
    out = []
    for j in range(5):
        ar = co.reshape(6, 6, 5, nq)[:, :, j, :].reshape(6, -1)
        pos = np.ascontiguousarray(ar[:3].T).reshape(6, nq, 3)
        tan = np.ascontiguousarray(ar[3:].T).reshape(6, nq, 3)
        out.append(field(s, pos, tan, np.ones(6)))
    return np.array(out), norm, area


def boundary(w, b, n, a):
    bb = np.tensordot(1 + w, b, axes=1)
    bn = (bb * n).sum(axis=1) / np.linalg.norm(bb, axis=1)
    return max(abs(bn)), sqrt(np.average(bn**2, weights=a))


if __name__ == "__main__":
    set_num_threads(min(6, get_num_threads()))
    b, n, a = sampled_fields(128, 120, 90)
    w = np.zeros(5)
    g0 = greene(w)
    grad = np.array([(greene(d) - greene(-d)) / 0.0002 for d in np.eye(5) * 1.0e-4])
    dw = -g0 * grad / np.dot(grad, grad)
    print("peaks", boundary(w, b, n, a), boundary(dw, b, n, a))
    # Distinguish current *scaling* (unobservable to normalized field/trajectories) from relative changes.
    c0 = np.array(CASE["reference"]["currents"])
    weights = c0**2 / sum(c0**2)
    for it in range(2):
        bf = np.tensordot(1 + w, b, axes=1)
        bn = (bf * n).sum(axis=1)
        mag = np.linalg.norm(bf, axis=1)
        g = np.einsum("pij,ij->ip", b, n) / mag[:, None]
        g -= np.einsum("pij,ij->ip", b, bf) * bn[:, None] / mag[:, None] ** 3
        bn /= mag
        # Minimize peak at all samples subject to the calibrated small-residue linear constraint.
        g0 = greene(w)
        dg = np.array(
            [(greene(w + d) - greene(w - d)) / 0.00016 for d in np.eye(5) * 0.00008]
        )
        row = np.column_stack([g, -np.ones(len(g))])
        rneg = np.column_stack([-g, -np.ones(len(g))])
        target = -0.00025
        res = linprog(
            [0, 0, 0, 0, 0, 1],
            A_ub=np.vstack([row, rneg]),
            b_ub=np.r_[-bn, bn],
            A_eq=np.vstack([np.r_[dg, 0], np.r_[weights, 0]]),
            b_eq=[target - g0, -np.dot(weights, w)],
            bounds=[(-0.0097 - v, 0.0097 - v) for v in w] + [(0, None)],
            method="highs",
        )
        if not res.success:
            print(res.message)
            break
        w += res.x[:5]
        w = (1 + w) / sqrt(np.dot(weights, (1 + w) ** 2)) - 1
        print(
            "step",
            it,
            "trim",
            w.tolist(),
            "peak",
            boundary(w, b, n, a),
            "res",
            greene(w),
            flush=True,
        )
        if it == 1:
            target = np.array(
                json.loads((ROOT / "trim.json").read_text())["relative_changes"]
            )
            print(
                "Largest relative current difference from frozen trim:",
                np.max(np.abs(w - target)),
            )

"""Lower-bound a rare event by a transition into a low-bond final witness."""

import os

for k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[k] = "1"
from pathlib import Path
import argparse, copy, json, math, time
import numpy as np
from scipy.linalg import svd
from effect import setup
from adjoint.replay import State, apply, mixed, project, residual, canonical_norm

HERE = Path(__file__).resolve().parent


def compress(state, cap):
    state.move(0)
    for i in range(len(state.a) - 1):
        t = state.a[i]
        u, s, v = svd(
            t.reshape(-1, t.shape[2]), full_matrices=False, check_finite=False
        )
        n = min(cap, len(s))
        state.a[i] = u[:, :n].reshape(t.shape[0], 2, n)
        state.a[i + 1] = np.tensordot(s[:n, None] * v[:n], state.a[i + 1], axes=1)
    state.center = len(state.a) - 1
    return state


def run(steps, cap, backcap, rank, order):
    t = time.monotonic()
    target, ops = setup(order)
    layers = "X" + "ZX" * (steps - 1)
    f = [State([i in target for i in range(49)], cap, 1e-13)]
    aa = []
    for k in layers:
        old = f[-1]
        new = copy.deepcopy(old)
        apply(new, k, ops[k])
        sq = (
            canonical_norm(old)
            + canonical_norm(new)
            - 2 * mixed(new, old, k, ops[k]).real
        )
        aa.append(residual(sq, new.err_sum - old.err_sum, 2e-9))
        f.append(new)
    q = project(compress(project(f[-1], target), rank), target)
    q.a[q.center] /= math.sqrt(canonical_norm(q))
    q.dimension = backcap
    base = mixed(q, f[-1])
    center = base
    uncertainty = 0.0
    delta = 0.0
    for i in reversed(range(len(layers))):
        k = layers[i]
        center += mixed(q, f[i], k, ops[k]) - mixed(q, f[i + 1])
        uncertainty += delta * aa[i]
        if i:
            b = copy.deepcopy(q)
            apply(b, k, ops[k], inv=True)
            sq = (
                canonical_norm(q)
                + canonical_norm(b)
                - 2 * mixed(b, q, k, ops[k], inverse=True).real
            )
            delta += residual(sq, b.err_sum - q.err_sum, 2e-9)
            q = b
    radius = uncertainty + 5e-9
    out = dict(
        steps=steps,
        cap=cap,
        backcap=backcap,
        witness_rank=rank,
        base=abs(base),
        center=abs(center),
        radius=radius,
        probability_lower=max(0.0, abs(center) - radius) ** 2,
        seconds=round(time.monotonic() - t, 2),
    )
    print(json.dumps(out), flush=True)
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for n in ("steps", "cap", "backcap", "rank"):
        p.add_argument(n, type=int)
    p.add_argument("--output", type=Path)
    a = p.parse_args()
    result = run(a.steps, a.cap, a.backcap, a.rank, "order-none")
    if a.output:
        a.output.write_text(json.dumps(result, indent=2) + "\n")

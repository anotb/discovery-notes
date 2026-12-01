"""Use an independently contracted terminal Heisenberg effect in the adjoint bound."""

import os

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
from pathlib import Path
import argparse, copy, json, math, time
from effect import build, sandwich, setup
from adjoint.replay import State, apply, project, canonical_norm, mixed, residual

HERE = Path(__file__).resolve().parent


def run(steps, cap, adjcap, suffix, order, opcap, partial=False):
    ts = time.monotonic()
    target, ops = setup(order)
    effect = build(suffix, opcap, 1e-15, order, greedy_last=partial)
    op_error = effect.scale * effect.loss + 2e-10
    assert op_error < 1e-4, (suffix, op_error)
    kinds = list("X" + "ZX" * (steps - 1))
    prefix = [(k, ops[k]) for k in kinds[:-suffix]]
    late = [(k, ops[k]) for k in kinds[-suffix:]]
    if effect.deferred:
        k, gates = late[0]
        prefix.append((k, effect.deferred))
        late[0] = (k, [g for g in gates if g not in effect.deferred])
    forward = [State([i in target for i in range(49)], cap, 1e-13)]
    errors = []
    for kind, gates in prefix:
        old = forward[-1]
        new = copy.deepcopy(old)
        apply(new, kind, gates)
        d2 = (
            canonical_norm(old)
            + canonical_norm(new)
            - 2 * mixed(new, old, kind, gates).real
        )
        errors.append(residual(d2, new.err_sum - old.err_sum, 2e-9))
        forward.append(new)
    last = forward[-1]
    p = sandwich(last, effect, last).real
    trace_bound = op_error * canonical_norm(last)
    q = copy.deepcopy(last)
    q.dimension = adjcap
    for k, gates in late:
        apply(q, k, gates)
    q = project(q, target)
    q.dimension = adjcap
    for k, gates in reversed(late):
        apply(q, k, gates, inv=True)
    # q approximates O*last. The exact effect O has O^2=O. Account for
    # the computed MPO's distance from O in both terms of the norm identity.
    init_bound = op_error * (
        canonical_norm(last) + 2 * math.sqrt(canonical_norm(q) * canonical_norm(last))
    )
    raw_delta2 = p + canonical_norm(q) - 2 * sandwich(q, effect, last).real
    assert raw_delta2 > -2 * op_error - 1e-10
    delta = math.sqrt(max(0, raw_delta2 + init_bound) + 5e-12)
    delta_start = delta
    correction = 0.0
    uncertainty = 0.0
    rows = []
    for i in reversed(range(len(errors))):
        kind, gates = prefix[i]
        contribution = (
            mixed(q, forward[i], kind, gates) - mixed(q, forward[i + 1])
        ).real
        correction += contribution
        uncertainty += errors[i] * delta
        if i:
            back = copy.deepcopy(q)
            apply(back, kind, gates, inv=True)
            dd2 = (
                canonical_norm(q)
                + canonical_norm(back)
                - 2 * mixed(back, q, kind, gates, inverse=True).real
            )
            local = residual(dd2, back.err_sum - q.err_sum, 2e-9)
            delta += local
            q = back
        else:
            local = 0.0
        rows.append([i, errors[i], local, contribution])
    eps = sum(errors)
    center = p + 2 * correction
    inflation = 2 * uncertainty + trace_bound + 5e-9
    out = dict(
        steps=steps,
        cap=cap,
        adjcap=adjcap,
        suffix=suffix,
        ordering=order,
        maximum_effect_bond=max(t.shape[2] for t in effect.a),
        effect_error=op_error,
        deferred=effect.deferred,
        base=p,
        linear_correction=2 * correction,
        center=center,
        forward_error=eps,
        terminal_adjoint_error=delta_start,
        linear_error=inflation,
        low=max(0.0, center - inflation),
        high=min(1.0, center + inflation + eps**2),
        rows=rows,
        seconds=round(time.monotonic() - ts, 2),
    )
    print(json.dumps(out), flush=True)
    return out


if __name__ == "__main__":
    a = argparse.ArgumentParser()
    a.add_argument("steps", type=int)
    a.add_argument("cap", type=int)
    a.add_argument("adjcap", type=int)
    a.add_argument("--suffix", type=int, default=2)
    a.add_argument("--order", default="order-none")
    a.add_argument("--opcap", type=int, default=96)
    a.add_argument("--partial", action="store_true")
    a.add_argument("--output", type=Path)
    args = a.parse_args()
    out = run(
        args.steps,
        args.cap,
        args.adjcap,
        args.suffix,
        args.order,
        args.opcap,
        args.partial,
    )
    if args.output:
        args.output.write_text(json.dumps(out, indent=2) + "\n")

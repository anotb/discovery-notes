# /// script
# requires-python = ">=3.12,<3.13"
# dependencies = ["numpy==2.5.5", "scipy==1.18.1", "python-flint==0.9.0", "numba==0.68.1", "llvmlite==0.50.0"]
# ///
"""Certify eight-step corner connectivity with a verified Boolean diagram and state angles."""

import argparse
from copy import deepcopy
from hashlib import sha256
import json
from pathlib import Path
import sys
import time

HERE = Path(__file__).resolve().parent
BASE = next(
    (
        p
        for p in HERE.parents
        if (p / "certified/fast.py").is_file()
        and (p / "connectivity/transfer.py").is_file()
    ),
    HERE.parents[1] / "submissions/hub/string-breaking",
)
sys.path.insert(0, str(BASE / "certified"))
import ball, fast
from ball import arb, np, ctx, State, parse_rotations, wire_order

sys.path.insert(0, str(BASE / "connectivity"))
from transfer import edges_of, automaton


def event(state, bdd):
    layers, root, *_ = bdd
    if root == -1:
        return arb(0)
    assert root == 0 and len(layers) == len(state.a)
    op, sf, s2 = fast.geometry(state)
    env = [np.ones((1, 1), dtype=complex)]
    error = arb(0)
    for i, (tb, edges) in enumerate(zip(state.a, layers)):
        assert len(env) == len(edges)
        count = len(layers[i + 1]) if i + 1 < len(layers) else 1
        new = [None] * count
        newnorm = [None] * count
        a = [np.ascontiguousarray(tb[:, j, :]) for j in range(2)]
        h = [np.ascontiguousarray(x.conj().T) for x in a]
        fn = list(map(fast.fb, a))
        local = arb(0)
        for e, pair in zip(env, edges):
            fm = fast.fb(e)
            for bit, d in enumerate(pair):
                if d == -1:
                    continue
                u = fast.mm(h[bit], e)
                v = fast.mm(u, a[bit])
                er = fast.mul_bound(fn[bit], fm, e.shape[0]) * op[i]
                er += fast.mul_bound(fast.fb(u), fn[bit], u.shape[1])
                if new[d] is None:
                    new[d] = v
                else:
                    er += 2 * fast.U * (newnorm[d] + fast.fb(v)) + fast.TINY
                    new[d] += v
                newnorm[d] = fast.fb(new[d])
                local += er
        assert all(x is not None for x in new)
        # Every fixed node has a suffix effect R D R† with 0 ≤ D ≤ I.
        # Its Frobenius norm is at most ||R||F ||R||op.
        error += local * sf[i] * s2[i]
        env = new
    assert len(env) == 1
    return arb(env[0].item().real, error.upper())


def ray_error(bra, ket, kind, ops, norm_bra, norm_ket, i):
    if i == 0:
        with ctx.workprec(384):
            overlap = ball.mixed(bra, ket, kind, ops)
    else:
        overlap = fast.mixed(bra, ket, kind, ops)
    l = (abs(overlap) / (norm_bra * norm_ket).sqrt()).lower()
    assert l <= 1 and norm_bra > 0 and norm_ket > 0
    return l.max(0).acos().upper()


def set_star_coupling(cfg, coupling):
    stars = [g for g in cfg["trotter_step"] if g[0] in ("zz", "z1")]
    assert len(stars) == 30 and all(abs(g[-1]) == 2 for g in stars)
    for g in stars:
        g[-1] = (1 if g[-1] > 0 else -1) * coupling
    cfg["params"]["J_s"] = coupling


def evaluate(coupling, cap, steps):
    assert coupling in (2, 4, 5) and steps >= 1 and 1 <= cap <= 256
    assert np.finfo(np.float64).nmant == 52 and 1.0 + 2**-53 == 1.0
    ctx.prec = 192
    start = time.perf_counter()
    src = (BASE / "inputs/lgt49-t4-cap33.json").read_bytes()
    assert (
        sha256(src).hexdigest()
        == "0527cb5090dd5420a6169f0fc7b34394f0aac0c7aac686534ba9847ad7538541"
    )
    order_src = (BASE / "order-none.json").read_bytes()
    assert (
        sha256(order_src).hexdigest()
        == "4c3b2ec6630e4616a9691bdbc63b3412be63d3d29e917c35cdd0057348b59e9b"
    )
    cfg = json.loads(src)
    assert cfg["params"] == {"J_p": 1, "J_s": 2, "h_E": 4, "h_M": 1, "dt": "1/10"}
    set_star_coupling(cfg, coupling)
    sites = wire_order(cfg["qubit_links"], "order-none")
    ops = {
        k: sorted(
            [(tuple(sorted(sites.index(q) for q in pts)), v) for pts, v in part],
            key=lambda t: (len(t[0]) > 1, t[0]),
        )
        for k, part in parse_rotations(cfg).items()
    }
    edges = edges_of([cfg["qubit_links"][q] for q in sites])
    diagram = automaton(edges, *map(tuple, cfg["static_charges"]))
    F = State([q in cfg["string_qubits"] for q in sites], cap, 1e-13)
    digest = sha256()
    ball.register_trial(digest, F)
    n = arb(1)
    total = arb(0)
    angles = []
    for i, k in enumerate("X" + "ZX" * (steps - 1)):
        nxt = deepcopy(F)
        ball.apply(nxt, k, ops[k])
        ball.register_trial(digest, nxt)
        if i == 0:
            with ctx.workprec(384):
                n2 = ball.mixed(nxt, nxt).real
        else:
            n2 = fast.mixed(nxt, nxt).real
        delta = ray_error(nxt, F, k, ops[k], n2, n, i)
        F, n = nxt, n2
        total += delta
        angles.append(ball.outward(delta, True))
        print(
            "layer",
            i,
            k,
            "cumulative angle",
            float(total.upper()),
            "seconds",
            round(time.perf_counter() - start, 1),
            flush=True,
        )
    p = event(F, diagram) / n
    assert p > 0 and p < 1
    alpha = p.sqrt().asin()
    l = (alpha - total).lower()
    h = (alpha + total).upper()
    low = l.sin() ** 2 if l > 0 else arb(0)
    high = h.sin() ** 2 if h < arb.pi() / 2 else arb(1)
    out = dict(
        star_coupling=coupling,
        cap=cap,
        steps=steps,
        order="order-none",
        input_sha256=sha256(src).hexdigest(),
        trial_sha256=digest.hexdigest(),
        decimal_scale=10**12,
        probability_on_trial=[ball.outward(p, False), ball.outward(p, True)],
        total_state_angle_upper=ball.outward(total, True),
        layer_angle_uppers=angles,
        lower_outward=ball.outward(low, False),
        upper_outward=ball.outward(high, True),
        max_bdd_nodes=max(map(len, diagram[0])),
        seconds=round(time.perf_counter() - start, 2),
    )
    print(json.dumps(out, indent=2), flush=True)
    return out


if __name__ == "__main__":
    assert np.finfo(np.float64).nmant == 52 and 1.0 + 2**-53 == 1.0
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    a = argparse.ArgumentParser()
    a.add_argument("--star", type=int, choices=(2, 4, 5), required=True)
    a.add_argument("--cap", type=int, default=64)
    a.add_argument("--steps", type=int, default=8)
    a.add_argument("--output", type=Path)
    args = a.parse_args()
    out = evaluate(args.star, args.cap, args.steps)
    if args.output:
        args.output.write_text(json.dumps(out, indent=2) + "\n")

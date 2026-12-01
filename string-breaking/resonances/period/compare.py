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
import time

HERE = Path(__file__).resolve().parent
shared = HERE.parent / "graph-certified"
if not (shared / "compare.py").is_file():
    shared = (
        HERE.parents[1] / "submissions/hub/string-breaking/resonances/graph-certified"
    )
from importlib.util import module_from_spec, spec_from_file_location

spec = spec_from_file_location("certified_connectivity", shared / "compare.py")
kernel = module_from_spec(spec)
spec.loader.exec_module(kernel)
BASE = kernel.BASE
arb, np, ctx = kernel.arb, kernel.np, kernel.ctx
State, parse_rotations, wire_order = (
    kernel.State,
    kernel.parse_rotations,
    kernel.wire_order,
)
ball, fast = kernel.ball, kernel.fast
edges_of, automaton = kernel.edges_of, kernel.automaton
event, ray_error, set_star_coupling = (
    kernel.event,
    kernel.ray_error,
    kernel.set_star_coupling,
)


def evaluate(coupling, cap, steps):
    assert type(coupling) is int and steps >= 1 and 1 <= cap <= 256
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
            [
                (tuple(sorted(sites.index(q) for q in pts)), v)
                for pts, v in part
                if v != 0
            ],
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
    records = []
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
        if i in (6, 14) or i == 2 * steps - 2:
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
                steps=(i + 2) // 2,
                order="order-none",
                input_sha256=sha256(src).hexdigest(),
                trial_sha256=digest.hexdigest(),
                decimal_scale=10**12,
                probability_on_trial=[ball.outward(p, False), ball.outward(p, True)],
                total_state_angle_upper=ball.outward(total, True),
                layer_angle_uppers=angles.copy(),
                lower_outward=ball.outward(low, False),
                upper_outward=ball.outward(high, True),
                max_bdd_nodes=max(map(len, diagram[0])),
                seconds=round(time.perf_counter() - start, 2),
            )
            print(json.dumps(out, indent=2), flush=True)
            records.append(out)
    return records


if __name__ == "__main__":
    assert np.finfo(np.float64).nmant == 52 and 1.0 + 2**-53 == 1.0
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    a = argparse.ArgumentParser()
    a.add_argument("--star", type=int, required=True)
    a.add_argument("--cap", type=int, default=64)
    a.add_argument("--steps", type=int, default=8)
    a.add_argument("--output", type=Path)
    args = a.parse_args()
    out = evaluate(args.star, args.cap, args.steps)
    if args.output:
        args.output.write_text(json.dumps(out, indent=2) + "\n")

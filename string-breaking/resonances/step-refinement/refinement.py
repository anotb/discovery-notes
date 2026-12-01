"""Evolve one case and evaluate the two diagonal observables at fixed physical times."""

from hashlib import sha256
import json
import os
from pathlib import Path
import sys
import time

os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
HERE = Path(__file__).resolve().parent
KERNEL = HERE / "kernel"
sys.path.insert(0, str(KERNEL))
from simulate import State, parse_rotations, wire_order
from transfer import automaton, edges_of, probability


def check_files():
    expected = {
        "inputs/lgt49-t4-cap33.json": "0527cb5090dd5420a6169f0fc7b34394f0aac0c7aac686534ba9847ad7538541",
        "order-none.json": "4c3b2ec6630e4616a9691bdbc63b3412be63d3d29e917c35cdd0057348b59e9b",
        "simulate.py": "a03c66bf582a99eafb502d17ccdaa336c334217fd754fc49ae40420a2aa63882",
        "transfer.py": "98d04d293176fdf2b15e211e41d18ed9ba7171b5c544abb7786147d8454ebded",
    }
    for name, digest in expected.items():
        raw = (KERNEL / name).read_bytes()
        if name.endswith(".py"):
            raw = raw.replace(b"\r\n", b"\n")
        if sha256(raw).hexdigest() != digest:
            raise ValueError(f"unexpected input or source hash for {name}")


def evaluate(job):
    star, inverse_dt, cap = job
    check_files()
    cfg = json.loads((KERNEL / "inputs/lgt49-t4-cap33.json").read_bytes())
    n_stars = 0
    for gate in cfg["trotter_step"]:
        if gate[0] in ("z1", "zz"):
            if abs(gate[-1]) != 2:
                raise ValueError("unexpected signed source coupling")
            gate[-1] = star if gate[-1] > 0 else -star
            n_stars += 1
    if n_stars != 30:
        raise ValueError("expected 30 signed star terms")
    cfg["params"].update(J_s=star, dt=f"1/{inverse_dt}")
    order = wire_order(cfg["qubit_links"], "order-none")
    site = {link: i for i, link in enumerate(order)}
    original = cfg["string_qubits"]
    target = [{site[q]} for q in original]
    state = State([q in original for q in order], cap, 1e-13)
    edges = edges_of([cfg["qubit_links"][q] for q in order])
    diagram = automaton(edges, *map(tuple, cfg["static_charges"]))
    gates = {}
    for axis, terms in parse_rotations(cfg).items():
        placed = [
            (tuple(sorted(site[q] for q in support)), coupling / inverse_dt)
            for support, coupling in terms
        ]
        gates[axis] = sorted(placed, key=lambda term: (len(term[0]) > 1, term[0]))
    measure = {2 * inverse_dt // 5, 4 * inverse_dt // 5}
    start = time.monotonic()
    rows = []
    for n in range(1, max(measure) + 1):
        for axis in ("X",) if n == 1 else ("Z", "X"):
            for support, angle in gates[axis]:
                state.gate(support, angle, axis)
        if n in measure:
            staircase, norm = state.observe(target)
            connected = probability(state.a, diagram) / norm
            original_p = staircase / norm
            if not 0 <= original_p <= connected <= 1 + 1e-8:
                raise ValueError("projector probabilities violate inclusion")
            rows.append(
                {
                    "time": n / inverse_dt,
                    "steps": n,
                    "original": original_p,
                    "connected": connected,
                    "norm_sq": norm,
                    "elapsed_seconds": time.monotonic() - start,
                }
            )
    return {"star": star, "dt": 1 / inverse_dt, "cap": cap, "rows": rows}

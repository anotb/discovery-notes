"""Compute the any-path probability on a physical-link MPS at a specified bond cap."""

import argparse
import copy
import ctypes
import hashlib
import importlib.util
import json
import os
import sys
import time
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
HUB = HERE.parent
os.environ.update(OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_NUM_THREADS="1")
sys.path.insert(0, str(HUB))
import simulate as sim
from transfer import automaton, edges_of, probability, shortest_automaton


def peak_mb():
    if os.name != "nt":
        import resource

        peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        return peak / (2**20 if sys.platform == "darwin" else 1024)

    class Usage(ctypes.Structure):
        _fields_ = [("cb", ctypes.c_ulong), ("fault_count", ctypes.c_ulong)] + [
            (name, ctypes.c_size_t)
            for name in (
                "peak_working",
                "working",
                "peak_pool",
                "pool",
                "peak_np",
                "np",
                "page",
                "peak_page",
            )
        ]

    size = Usage()
    size.cb = ctypes.sizeof(size)
    success = ctypes.windll.psapi.GetProcessMemoryInfo(
        ctypes.c_void_p(-1), ctypes.byref(size), size.cb
    )
    if not success:
        raise OSError(ctypes.get_last_error())
    return size.peak_working / 2**20


def run(cap, steps, order, no_matter, out, layer_bound=False):
    raw = (HUB / "inputs/lgt49-t4-cap33.json").read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    assert digest == "0527cb5090dd5420a6169f0fc7b34394f0aac0c7aac686534ba9847ad7538541"
    d = json.loads(raw)
    layers = sim.parse_rotations(d)
    if no_matter:
        layers["X"] = [(q, a) for q, a in layers["X"] if len(q) > 1]
    layers, initial, observed = sim.coordinates(d, layers, "none")
    sites = sim.wire_order(d["qubit_links"], order)
    idx = {q: i for i, q in enumerate(sites)}
    target = [{idx[q] for q in s} for s in observed]
    state = sim.State([q in initial for q in sites], cap, 1e-13)
    edges = edges_of([d["qubit_links"][q] for q in sites])
    source, sink = map(tuple, d["static_charges"])
    ts = time.monotonic()
    bdd = automaton(edges, source, sink)
    shortest = shortest_automaton(edges, source, sink)
    setup = time.monotonic() - ts
    meta = {
        "instance_sha256": digest,
        "blas_threads": 1,
        "uses_layer_residual": layer_bound,
        "cap": cap,
        "steps": steps,
        "order": order,
        "no_matter": no_matter,
        "frontier_vertices_with_terminals": bdd[3],
        "max_raw_partitions": bdd[2],
        "max_bdd_states": max(map(len, bdd[0])),
        "geometric_shortest_paths": shortest[2],
        "shortest_bdd_states": shortest[3],
        "bdd_setup_seconds": round(setup, 3),
    }
    print(meta, flush=True)
    results = []
    epsilon = 0.0
    if layer_bound:
        spec = importlib.util.spec_from_file_location(
            "frontier_layer_bounds", HUB / "adjoint/replay.py"
        )
        audit = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(audit)
    dt = float(Fraction(d["params"]["dt"]))
    for n in range(1, steps + 1):
        for axis in ["X"] if n == 1 else ["Z", "X"]:
            ops = [(tuple(sorted(idx[q] for q in supp)), v) for supp, v in layers[axis]]
            ops = sorted(ops, key=lambda p: (len(p[0]) > 1, p[0]))
            if layer_bound:
                old = copy.deepcopy(state)
            for supp, v in ops:
                state.gate(supp, v * dt, axis)
            if layer_bound:
                rotations = [(supp, v * dt) for supp, v in ops]
                residual_sq = (
                    audit.canonical_norm(old)
                    + audit.canonical_norm(state)
                    - 2 * audit.mixed(state, old, axis, rotations).real
                )
                epsilon += audit.residual(
                    residual_sq, state.err_sum - old.err_sum, 2e-9
                )
                del old
        p, norm = state.observe(target)
        ts_obs = time.monotonic()
        any_path = probability(state.a, bdd)
        short_path = probability(state.a, shortest)
        row = {
            "step": n,
            "norm_sq": norm,
            "original": p / norm,
            "any_shortest": short_path / norm,
            "any_path": any_path / norm,
            "connected_without_original": (any_path - p) / norm,
            "detour_only": (any_path - short_path) / norm,
            "joint_unnormalized": any_path,
            "state_error_bound": float(state.err_sum),
            "measurement_seconds": round(time.monotonic() - ts_obs, 3),
            "total_seconds": round(time.monotonic() - ts, 3),
            "cpu_seconds": round(time.process_time(), 3),
            "peak_MiB": round(peak_mb(), 1),
        }
        assert (
            -1e-9
            <= p / norm
            <= short_path / norm + 1e-9
            <= any_path / norm + 2e-9
            <= 1 + 3e-9
        )
        if layer_bound:
            row["layer_residual_error_bound"] = epsilon
            for field in (
                "original",
                "any_shortest",
                "any_path",
                "connected_without_original",
                "detour_only",
            ):
                amp = (max(0, row[field]) * norm) ** 0.5
                row[field + "_interval"] = [
                    max(0, amp - epsilon) ** 2,
                    min(1, (amp + epsilon) ** 2),
                ]
        print(row, flush=True)
        results.append(row)
        out.write_text(json.dumps({"settings": meta, "results": results}, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--cap", type=int, default=16)
    parser.add_argument("--steps", type=int, default=4)
    parser.add_argument("--order", default="column")
    parser.add_argument("--no-matter", action="store_true")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--layer-bound", action="store_true")
    args = parser.parse_args()
    run(args.cap, args.steps, args.order, args.no_matter, args.output, args.layer_bound)

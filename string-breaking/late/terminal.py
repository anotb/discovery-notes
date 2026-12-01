"""Measure the same projector without any final-layer bond truncations."""

import argparse
from copy import copy
from fractions import Fraction
import json
from pathlib import Path
import time

from late import INPUT, MODEL, ROOT, peak_rss, sha
from simulate import State, coordinates, parse_rotations, wire_order
import numpy as np


def exact_last_layer(state, gates, goal):
    work = copy(state)
    work.a = state.a.copy()
    norm = np.vdot(state.a[state.center], state.a[state.center]).real
    for positions, angle in gates:
        if not any(len(set(positions) & parity) % 2 for parity in goal):
            continue
        lo, hi = min(positions), max(positions)
        if lo == hi:
            work.a[lo] = np.cos(angle) * work.a[lo] + 1j * np.sin(angle) * work.pauli(
                lo, "X"
            )
            continue
        for i in range(lo, hi + 1):
            a = work.a[i]
            flip = work.pauli(i, "X") if i in positions else a
            if i == lo:
                work.a[i] = np.concatenate(
                    [np.cos(angle) * a, 1j * np.sin(angle) * flip], axis=2
                )
            elif i == hi:
                work.a[i] = np.concatenate([a, flip], axis=0)
            else:
                l, _, r = a.shape
                b = np.zeros((2 * l, 2, 2 * r), complex)
                b[:l, :, :r] = a
                b[l:, :, r:] = flip
                work.a[i] = b
    raw, _ = work.observe(goal)
    return raw / norm, raw, int(max(a.shape[-1] for a in work.a))


def run(cap, tree, folder):
    source = json.loads(INPUT.read_bytes())
    order = f"order-{tree}"
    sites = wire_order(source["qubit_links"], order)
    maps = {q: i for i, q in enumerate(sites)}
    layers, initial, observed = coordinates(source, parse_rotations(source), tree)
    goal = [{maps[q] for q in o} for o in observed]
    state = State([q in initial for q in sites], cap, 1e-13)
    dt = float(Fraction(source["params"]["dt"]))
    ops = {}
    for kind, gates in layers.items():
        op = [(tuple(sorted(maps[q] for q in s)), c * dt) for s, c in gates]
        ops[kind] = sorted(op, key=lambda p: (len(p[0]) > 1, p[0]))
    rows = []
    start = time.perf_counter()
    for step in range(1, 9):
        if step > 1:
            for s, a in ops["Z"]:
                state.gate(s, a, "Z")
        terminal, raw, exact_dim = exact_last_layer(state, ops["X"], goal)
        for s, a in ops["X"]:
            state.gate(s, a, "X")
        q, sqn = state.observe(goal)
        rows.append(
            dict(
                step=step,
                terminal_p=terminal,
                raw_terminal=raw,
                regular_p=q / sqn,
                exact_final_dim=exact_dim,
                seconds=time.perf_counter() - start,
                peak_rss_bytes=peak_rss(),
            )
        )
        result = dict(
            cap=cap,
            tree=tree,
            input_sha256=sha(INPUT),
            script_sha256=sha(__file__),
            simulator_sha256=sha(MODEL / "simulate.py"),
            rows=rows,
        )
        out = folder / f"terminal-{tree}-{cap}.json"
        out.write_text(json.dumps(result, indent=2) + "\n")
        print(rows[-1], flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cap", required=True, type=int)
    parser.add_argument("--tree", required=True, choices=["none", "vertical-2"])
    parser.add_argument("--folder", type=Path, default=Path("results"))
    args = parser.parse_args()
    args.folder.mkdir(exist_ok=True, parents=True)
    run(args.cap, args.tree, args.folder)

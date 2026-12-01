"""Canonical MPS simulation of the QArena 49-link string observable."""

import argparse
from fractions import Fraction
import json
from pathlib import Path
import re
import time

import numpy as np
from scipy.linalg import svd


def parse_rotations(d):
    gates = d["trotter_step"]
    layers = {"X": [], "Z": []}
    index = 0
    while index < len(gates):
        name, *args = gates[index]
        if name in ("rx", "rz"):
            layers[name[1].upper()].append((tuple([args[0]]), args[1]))
            index += 1
            continue
        assert name == "cx"
        cx = []
        while gates[index][0] == "cx":
            cx.append(tuple(gates[index][1:]))
            index += 1
        assert len(set(i for pair in cx for i in pair)) == 2 * len(cx)
        while gates[index][0] != "cx":
            label, *args = gates[index]
            kind = label[0].upper()
            assert label in ("zz", "xx", "z1")
            mask = sum(1 << i for i in args[:-1])
            for control, target in cx:
                source, toggle = (control, target) if kind == "X" else (target, control)
                if (mask >> source) & 1:
                    mask ^= 1 << toggle
            layers[kind].append(
                (tuple(i for i in range(49) if mask >> i & 1), args[-1])
            )
            index += 1
        assert gates[index : index + len(cx)] == [["cx", *pair] for pair in cx]
        index += len(cx)
    x_terms = [set(s) for s, _ in layers["X"] if len(s) > 1]
    z_terms = [set(s) for s, _ in layers["Z"] if len(s) > 1]
    assert len(x_terms) == 20 and len(z_terms) == 30
    assert {len(s) for s in x_terms} == {4}
    assert all(not (len(x & z) % 2) for x in x_terms for z in z_terms)
    return layers


def wire_order(links, order):
    if order.startswith("order-"):
        positions = json.loads(
            (Path(__file__).resolve().parent / f"{order}.json").read_text()
        )
        assert sorted(positions) == list(range(len(links)))
        return positions
    labels = [re.fullmatch(r"([hv])\((\d+),(\d+)\)", s).groups() for s in links]
    pos = {i: (k, int(x), int(y)) for i, (k, x, y) in enumerate(labels)}
    if order == "index":
        return list(range(len(links)))

    def key(i):
        k, x, y = pos[i]
        if order.startswith("row"):
            x, y = y, x
            k = "h" if k == "v" else "v"
        return x, (-y if "snake" in order and x % 2 else y), k

    return sorted(pos, key=key)


class State:
    def __init__(self, bits, dimension, floor):
        self.a = []
        for bit in bits:
            t = np.zeros((1, 2, 1), complex)
            t[0, int(bit), 0] = 1
            self.a.append(t)
        self.center = 0
        self.dimension = dimension
        self.floor = floor
        self.err_sum = 0.0
        self.err_sq_sum = 0.0
        self.max_drop = 0.0

    def qr_right(self, i):
        t = self.a[i]
        q, r = np.linalg.qr(t.reshape(-1, t.shape[-1]))
        self.a[i] = q.reshape(t.shape[0], 2, -1)
        self.a[i + 1] = np.tensordot(r, self.a[i + 1], axes=1)

    def qr_left(self, i):
        t = self.a[i]
        q, r = np.linalg.qr(t.reshape(t.shape[0], -1).T)
        self.a[i] = q.T.reshape(-1, 2, t.shape[-1])
        self.a[i - 1] = np.tensordot(self.a[i - 1], r.T, axes=1)

    def move(self, dest):
        for i in range(self.center, dest):
            self.qr_right(i)
        for i in range(self.center, dest, -1):
            self.qr_left(i)
        self.center = dest

    def pauli(self, i, kind):
        t = self.a[i]
        if kind == "X":
            return t[:, ::-1, :]
        return t * np.array([1.0, -1.0])[None, :, None]

    def gate(self, positions, angle, kind):
        if len(positions) == 1:
            (i,) = positions
            self.a[i] = np.cos(angle) * self.a[i] + (1j * np.sin(angle)) * self.pauli(
                i, kind
            )
            return
        lo, hi = min(positions), max(positions)
        self.move(lo)
        for i in range(lo, hi + 1):
            t = self.a[i]
            p = self.pauli(i, kind) if i in positions else t
            if i == lo:
                self.a[i] = np.concatenate(
                    (np.cos(angle) * t, (1j * np.sin(angle)) * p), axis=2
                )
            elif i == hi:
                self.a[i] = np.concatenate((t, p), axis=0)
            else:
                d, _, r = t.shape
                new = np.zeros((2 * d, 2, 2 * r), complex)
                new[:d, :, :r] = t
                new[d:, :, r:] = p
                self.a[i] = new
        for i in range(hi, lo, -1):
            self.qr_left(i)
        delta_sq = 0.0
        for i in range(lo, hi):
            t = self.a[i]
            mat = t.reshape(-1, t.shape[-1])
            u, s, vh = svd(mat, full_matrices=False, check_finite=False)
            k = min(self.dimension, max(1, int(np.count_nonzero(s > self.floor))))
            delta_sq += float(s[k:] @ s[k:])
            self.a[i] = u[:, :k].reshape(t.shape[0], 2, k)
            self.a[i + 1] = np.tensordot(s[:k, None] * vh[:k, :], self.a[i + 1], axes=1)
        self.center = hi
        self.err_sum += np.sqrt(delta_sq)
        self.err_sq_sum += delta_sq
        self.max_drop = max(self.max_drop, np.sqrt(delta_sq))

    def observe(self, target):
        toggles = [
            sum(1 << j for j, s in enumerate(target) if i in s)
            for i in range(len(self.a))
        ]
        ends = [
            sum(1 << j for j, s in enumerate(target) if i == max(s))
            for i in range(len(self.a))
        ]
        paths = {0: np.ones((1, 1), complex)}
        for i, t in enumerate(self.a):
            next_paths = {}
            for past, env in paths.items():
                for b in (0, 1):
                    parity = past ^ (toggles[i] if b else 0)
                    if parity & ends[i] != ends[i]:
                        continue
                    key = parity & ~ends[i]
                    value = t[:, b, :].conj().T @ env @ t[:, b, :]
                    if key in next_paths:
                        next_paths[key] += value
                    else:
                        next_paths[key] = value
            paths = next_paths
        norm = float(np.vdot(self.a[self.center], self.a[self.center]).real)
        return float(paths[0].item().real), norm


def coordinates(d, layers, tree):
    def mask(s):
        return sum(1 << q for q in s)

    def sites(m):
        return tuple(i for i in range(49) if m >> i & 1)

    def solve(m):
        result = 0
        for p in sorted(pivots, reverse=True):
            if m >> p & 1:
                m ^= pivots[p][0]
                result ^= pivots[p][1]
        assert not m
        return result

    basis = [1 << i for i in range(49)]
    if tree != "none":
        middle = int(tree.rsplit("-", 1)[1])
        vertical = tree.startswith("vertical")
        links = d["qubit_links"]
        idx = {s: i for i, s in enumerate(links)}
        for x in range(5):
            for y in range(4):
                loop = [
                    f"h({x},{y})",
                    f"h({x},{y + 1})",
                    f"v({x},{y})",
                    f"v({x + 1},{y})",
                ]
                replace = (
                    f"h({x},{y if y < middle else y + 1})"
                    if vertical
                    else f"v({x if x < middle else x + 1},{y})"
                )
                basis[idx[replace]] = mask(idx[s] for s in loop)
    pivots = {}
    for i, b in enumerate(basis):
        v, y = b, 1 << i
        for p in sorted(pivots, reverse=True):
            if v >> p & 1:
                v ^= pivots[p][0]
                y ^= pivots[p][1]
        assert v
        pivots[v.bit_length() - 1] = (v, y)

    def dual(z):
        return sum(((b & z).bit_count() % 2) << i for i, b in enumerate(basis))

    new = {
        "X": [(sites(solve(mask(s))), a) for s, a in layers["X"]],
        "Z": [(sites(dual(mask(s))), a) for s, a in layers["Z"]],
    }
    initial = sites(solve(mask(d["string_qubits"])))
    observed = [sites(dual(1 << i)) for i in d["string_qubits"]]
    assert all((mask(s) & mask(initial)).bit_count() % 2 for s in observed)
    return new, initial, observed


def run(d, dimension, steps, order, floor, output, tree="none"):
    layers = parse_rotations(d)
    layers, initial, observed = coordinates(d, layers, tree)
    sites = wire_order(d["qubit_links"], order)
    maps = {q: i for i, q in enumerate(sites)}
    target = [{maps[q] for q in s} for s in observed]
    state = State([q in initial for q in sites], dimension, floor)
    dt = float(Fraction(d["params"]["dt"]))
    rows = []
    ts = time.monotonic()
    for n in range(1, steps + 1):
        kinds = ["X"] if n == 1 else ["Z", "X"]
        for kind in kinds:
            ops = [(tuple(sorted(maps[q] for q in s)), qv) for s, qv in layers[kind]]
            for s, qv in sorted(ops, key=lambda p: (len(p[0]) > 1, p[0])):
                state.gate(s, qv * dt, kind)
        p, norm = state.observe(target)
        row = {
            "steps": n,
            "cap": dimension,
            "order": order,
            "tree": tree,
            "p_unnormalized": p,
            "norm_sq": norm,
            "p": p / norm,
            "kept": max(a.shape[-1] for a in state.a),
            "error_norm_bound": state.err_sum,
            "sqrt_sum_discarded": float(np.sqrt(state.err_sq_sum)),
            "largest_gate_discard": state.max_drop,
            "runtime": round(time.monotonic() - ts, 2),
        }
        rows.append(row)
        print(json.dumps(row), flush=True)
        if output:
            Path(output).write_text(json.dumps(rows, indent=2))
    return rows


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument(
        "--input",
        default=str(Path(__file__).resolve().parent / "inputs/lgt49-t4-cap33.json"),
    )
    p.add_argument("--cap", type=int, default=32)
    p.add_argument("--steps", type=int, default=4)
    p.add_argument("--floor", type=float, default=1e-13)
    p.add_argument("--order", default="column")
    p.add_argument("--tree", default="none")
    p.add_argument("--output")
    a = p.parse_args()
    run(
        json.loads(Path(a.input).read_text()),
        a.cap,
        a.steps,
        a.order,
        a.floor,
        a.output,
        a.tree,
    )

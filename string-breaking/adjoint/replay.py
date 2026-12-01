# /// script
# requires-python = ">=3.13,<3.14"
# dependencies = ["numpy==2.5.2", "scipy==1.18.1"]
# ///
"""A posteriori enclosure for a projected probability from bilateral MPS residuals.

Each complete commuting layer is contracted as a parity-phase MPO. The forward
and backward MPS computations use the sibling simulator; the residuals here use
mixed overlaps independently of the individual SVD discarded weights.
"""

import argparse
import copy
import json
import math
import os
from pathlib import Path
import sys
import time

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from simulate import State, parse_rotations, wire_order


def mixed(bra, ket, kind=None, ops=(), inverse=False):
    n = len(ket.a)
    incid = [0] * n
    ending = [[] for _ in range(n)]
    for j, (qubits, angle) in enumerate(ops):
        for i in qubits:
            incid[i] |= 1 << j
        ending[max(qubits)].append((1 << j, -angle if inverse else angle))
    env = {0: np.ones((1, 1), dtype=complex)}
    for i, (bc, kc) in enumerate(zip(bra.a, ket.a)):
        ba = [bc[:, j, :].conj().T for j in range(2)]
        ka = [kc[:, j, :] for j in range(2)]
        if kind == "X":
            # Include both Walsh normalization factors in the ket.
            ba = [ba[0] + ba[1], ba[0] - ba[1]]
            ka = [(ka[0] + ka[1]) * 0.5, (ka[0] - ka[1]) * 0.5]
        ends = sum(bit for bit, theta in ending[i])
        new = {}
        for code, mat in env.items():
            for b in range(2):
                parity = code ^ (incid[i] if b else 0)
                jump = parity & ~ends
                factor = np.exp(
                    1j
                    * sum(-theta if parity & bit else theta for bit, theta in ending[i])
                )
                v = (ba[b] @ mat @ ka[b]) * factor
                if jump in new:
                    new[jump] += v
                else:
                    new[jump] = v
        env = new
    assert list(env) == [0]
    return env[0].item()


def apply(state, kind, ops, inv=False):
    for sites, theta in reversed(ops) if inv else ops:
        state.gate(sites, -theta if inv else theta, kind)


def canonical_norm(state):
    return float(np.vdot(state.a[state.center], state.a[state.center]).real)


def dense_control():
    """Compare the parity-phase contractions with explicit five-qubit operators."""
    bits = [True, False, True, False, False]
    left = State(bits, 3, 1e-13)
    right = State(bits, 4, 1e-13)
    for st, a in [(left, 0.23), (right, -0.17)]:
        st.gate((0, 2, 4), a, "X")
        st.gate((1, 2), a / 2, "Z")
        st.gate((0, 4), -a, "X")

    def vector(st):
        out = st.a[0][0]
        for t in st.a[1:]:
            out = np.tensordot(out, t, axes=1)
        return out.reshape(-1)

    lv, rv = vector(left), vector(right)
    ops = [((0, 2), 0.3), ((1, 3, 4), -0.2), ((0, 3, 4), 0.1), ((2,), -0.4)]
    for kind in "XZ":
        for inv in [False, True]:
            v = rv.copy()
            for s, a in ops:
                mask = sum(1 << (4 - j) for j in s)
                if kind == "X":
                    acted = v[np.arange(32) ^ mask]
                else:
                    acted = (
                        np.array([(-1) ** ((j & mask).bit_count()) for j in range(32)])
                        * v
                    )
                v = np.cos(a) * v + (1j * np.sin(-a if inv else a)) * acted
            assert abs(np.vdot(lv, v) - mixed(left, right, kind, ops, inv)) < 2e-13


def project(state, target):
    ans = copy.deepcopy(state)
    for i in target:
        ans.a[i][:, 0, :] = 0.0
    for i in range(len(ans.a) - 1, 0, -1):
        ans.qr_left(i)
    ans.center = 0
    ans.err_sum = 0.0
    return ans


def residual(sq, gate_bound, observed_small):
    # Cancellation is acute when the two vectors are near-identical.
    # Use the simulator's gatewise truncation bound as an independent upper
    # bound and pad the mixed-overlap result by observed double precision.
    assert sq > -5e-11
    return min(gate_bound + observed_small, math.sqrt(max(sq, 0.0) + 5e-12))


def run(steps, cap, adjcap, ordering):
    ts = time.monotonic()
    cfg = json.loads((HERE.parent / "inputs/lgt49-t4-cap33.json").read_text())
    support = cfg["string_qubits"]
    sites = wire_order(cfg["qubit_links"], ordering)
    site_index = {q: i for i, q in enumerate(sites)}
    ops = {}
    for kind, terms in parse_rotations(cfg).items():
        ops[kind] = sorted(
            [(tuple(sorted(site_index[q] for q in s)), 0.1 * c) for s, c in terms],
            key=lambda v: (len(v[0]) > 1, v[0]),
        )
    target = [site_index[q] for q in support]
    forward = [State([q in support for q in sites], cap, 1e-13)]
    layers = list("X" + "ZX" * (steps - 1))
    errors = []
    for kind in layers:
        old = forward[-1]
        new = copy.deepcopy(old)
        apply(new, kind, ops[kind])
        d2 = (
            canonical_norm(old)
            + canonical_norm(new)
            - 2 * mixed(new, old, kind, ops[kind]).real
        )
        errors.append(residual(d2, new.err_sum - old.err_sum, 2e-9))
        forward.append(new)
    q = project(forward[-1], target)
    q.dimension = adjcap
    p = canonical_norm(q)
    delta = 0.0
    per = []
    correction = 0j
    uncertainty = 0.0
    for i in reversed(range(len(layers))):
        kind = layers[i]
        f = forward[i]
        fn = forward[i + 1]
        residual_overlap = mixed(q, f, kind, ops[kind]) - mixed(q, fn)
        correction += residual_overlap
        uncertainty += errors[i] * delta
        if i:
            before = copy.deepcopy(q)
            apply(before, kind, ops[kind], inv=True)
            sq = (
                canonical_norm(q)
                + canonical_norm(before)
                - 2 * mixed(before, q, kind, ops[kind], inverse=True).real
            )
            dd = residual(sq, before.err_sum - q.err_sum, 2e-9)
            delta += dd
            q = before
        else:
            dd = 0.0
        per.append([i, errors[i], dd, float(residual_overlap.real)])
    central = p + 2 * correction.real
    eps = sum(errors)
    # Numerical evaluations are doubles, not formally interval-arithmetic.
    padding = 5e-9
    ans = dict(
        steps=steps,
        cap=cap,
        adjcap=adjcap,
        order=ordering,
        unadjusted=p,
        linear_correction=float(2 * correction.real),
        center=central,
        forward_error=eps,
        adjoint_cross_error=2 * uncertainty,
        low=max(0.0, central - 2 * uncertainty - padding),
        high=min(1.0, central + 2 * uncertainty + eps**2 + padding),
        rows=per,
        seconds=round(time.monotonic() - ts, 2),
    )
    print(json.dumps(ans), flush=True)
    return ans


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path)
    a = parser.parse_args()
    dense_control()
    control = run(2, 24, 24, "column")
    assert control["low"] < 0.506267 < control["high"]
    result = run(4, 128, 128, "column")
    if a.output:
        a.output.write_text(json.dumps(result, indent=2) + "\n")

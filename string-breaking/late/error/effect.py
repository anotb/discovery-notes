"""Propagate the nine-link projector backwards as a four-dimensional-site MPS."""

import os

for var in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[var] = "1"
import sys, math, json, copy, hashlib
from pathlib import Path
import numpy as np
from scipy.linalg import svd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
INPUT = ROOT / "inputs/lgt49-t4-cap33.json"
assert (
    hashlib.sha256(INPUT.read_bytes()).hexdigest()
    == "0527cb5090dd5420a6169f0fc7b34394f0aac0c7aac686534ba9847ad7538541"
)
sys.path.insert(0, str(ROOT))
import simulate as sim


def setup(order="order-none"):
    cfg = json.loads(INPUT.read_text())
    q = sim.wire_order(cfg["qubit_links"], order)
    index = {v: i for i, v in enumerate(q)}
    target = sorted(index[s] for s in cfg["string_qubits"])
    ops = {
        k: sorted(
            [(tuple(sorted(index[j] for j in ss)), c * 0.1) for ss, c in v],
            key=lambda p: (len(p[0]) > 1, p[0]),
        )
        for k, v in sim.parse_rotations(cfg).items()
    }
    return target, ops


class Effect:
    def __init__(self, target, cap, tol):
        self.a = [
            (np.diag([0.0, 1.0]) if i in target else np.eye(2) / math.sqrt(2))
            .astype(complex)
            .reshape(1, 4, 1)
            for i in range(49)
        ]
        self.scale = 2 ** ((49 - len(target)) / 2)
        self.center = 0
        self.cap = cap
        self.tol = tol
        self.loss = 0.0

    def right(self, i):
        t = self.a[i]
        l, d, r = t.shape
        q, x = np.linalg.qr(t.reshape(l * d, r))
        self.a[i] = q.reshape(l, d, -1)
        self.a[i + 1] = np.tensordot(x, self.a[i + 1], axes=1)

    def left(self, i):
        t = self.a[i]
        l, d, r = t.shape
        q, x = np.linalg.qr(t.reshape(l, d * r).T)
        self.a[i] = q.T.reshape(-1, d, r)
        self.a[i - 1] = np.tensordot(self.a[i - 1], x.T, axes=1)

    def gate(self, sites, theta, kind, side):
        lo = min(sites)
        hi = max(sites)
        if kind == "X":

            def act(t):
                return t[:, [2, 3, 0, 1] if side == "L" else [1, 0, 3, 2], :]
        else:

            def act(t):
                return (
                    t
                    * np.array([1, 1, -1, -1] if side == "L" else [1, -1, 1, -1])[
                        None, :, None
                    ]
                )

        c, s = np.cos(theta), 1j * np.sin(theta)
        if lo == hi:
            t = self.a[lo]
            self.a[lo] = c * t + s * act(t)
            return
        for i in range(self.center, lo):
            self.right(i)
        for i in range(self.center, lo, -1):
            self.left(i)
        for i in range(lo, hi + 1):
            t = self.a[i]
            v = act(t) if i in sites else t
            if i == lo:
                self.a[i] = np.concatenate((c * t, s * v), axis=2)
            elif i == hi:
                self.a[i] = np.concatenate((t, v), axis=0)
            else:
                l, d, r = t.shape
                u = np.zeros((2 * l, d, 2 * r), complex)
                u[:l, :, :r] = t
                u[l:, :, r:] = v
                self.a[i] = u
        for i in range(hi, lo, -1):
            self.left(i)
        sq = 0.0
        for i in range(lo, hi):
            t = self.a[i]
            u, ss, v = svd(
                t.reshape(-1, t.shape[-1]), full_matrices=False, check_finite=False
            )
            keep = min(self.cap, max(1, np.count_nonzero(ss > self.tol)))
            sq += ss[keep:] @ ss[keep:]
            self.a[i] = u[:, :keep].reshape(t.shape[0], 4, keep)
            self.a[i + 1] = np.tensordot(
                ss[:keep, None] * v[:keep], self.a[i + 1], axes=1
            )
        self.center = hi
        self.loss += math.sqrt(sq)


def build(
    layers, cap=128, tol=1e-14, order="order-none", subset=None, greedy_last=False
):
    target, ops = setup(order)
    if subset is not None:
        cfg = json.loads(INPUT.read_text())
        positions = sim.wire_order(cfg["qubit_links"], order)
        target = sorted(positions.index(cfg["string_qubits"][int(j)]) for j in subset)
    effect = Effect(target, cap, tol)
    basis = {"Z": [1 << i for i in target], "X": []}
    effect.deferred = []
    for level in range(layers):
        kind = "X" if level % 2 == 0 else "Z"
        other = "Z" if kind == "X" else "X"
        active = []
        for sites, angle in reversed(ops[kind]):
            mask = sum(1 << s for s in sites)
            if any((mask & m).bit_count() % 2 for m in basis[other]):
                active.append((sites, angle))
                basis[kind].append(mask)
        for sites, angle in active:
            may_drop = greedy_last and level == layers - 1 and len(sites) > 1
            trial = copy.deepcopy(effect) if may_drop else effect
            trial.gate(sites, -angle, kind, "L")
            trial.gate(sites, angle, kind, "R")
            if may_drop and trial.loss * trial.scale > 1e-5:
                effect.deferred.append((sites, angle))
            else:
                effect = trial
        print(
            "suffix",
            level + 1,
            "gates",
            len(active),
            "bond",
            max(a.shape[-1] for a in effect.a),
            "discarded HS norm",
            effect.loss * effect.scale,
            "deferred",
            len(effect.deferred),
            flush=True,
        )
        if effect.loss * effect.scale > 1:
            break
    return effect


def sandwich(bra, effect, ket):
    env = np.ones((1, 1, 1), complex)
    for ab, ef, ak in zip(bra.a, effect.a, ket.a):
        b, w, d = env.shape
        bn = ab.shape[-1]
        wn = ef.shape[-1]
        dn = ak.shape[-1]
        tmp = (env.reshape(b * w, d) @ ak.reshape(d, 2 * dn)).reshape(b, w, 2, dn)
        gates = ef.reshape(w, 2, 2, wn).transpose(0, 2, 1, 3).reshape(w * 2, 2 * wn)
        tmp = (tmp.transpose(0, 3, 1, 2).reshape(b * dn, w * 2) @ gates).reshape(
            b, dn, 2, wn
        )
        env = (
            ab.reshape(2 * b, bn).conj().T
            @ tmp.transpose(0, 2, 3, 1).reshape(b * 2, wn * dn)
        ).reshape(bn, wn, dn)
    return env.item() * effect.scale

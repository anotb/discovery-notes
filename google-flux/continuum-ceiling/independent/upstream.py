# /// script
# requires-python = ">=3.12"
# dependencies = ["cirq-core==1.6.1"]
# ///
"""Numerical control using the published Cirq gates with their two fixed exterior qubits."""

import argparse
import json
import subprocess
import sys
import types
from collections import Counter
from pathlib import Path

import cirq
import numpy as np
from scipy.optimize import minimize_scalar

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("upstream", type=Path)
up = parser.parse_args().upstream.resolve()
commit = subprocess.check_output(
    ["git", "-C", str(up), "rev-parse", "HEAD"], text=True
).strip()
assert commit == "e9f8b5aea594e4f32889696a7907bbde7bb6bf71"
subprocess.run(
    [
        "git",
        "-C",
        str(up),
        "diff",
        "--quiet",
        "HEAD",
        "--",
        "recirq/lattice_gauge/lattice_gauge_experiment.py",
        "recirq/lattice_gauge/lattice_gauge_grid.py",
        "docs/lattice_gauge/lattice_gauge.ipynb",
    ],
    check=True,
)
source = types.ModuleType("recirq")
source.__path__ = [str(up / "recirq")]
sys.modules["recirq"] = source
from recirq.lattice_gauge import lattice_gauge_experiment as rec
from recirq.lattice_gauge.lattice_gauge_grid import LGTGrid

grid = LGTGrid(cirq.GridQubit(0, 0), (1, 1), rows=3, cols=2)
theta = minimize_scalar(
    lambda t: rec.mean_field_energy(t, Lx=5, Ly=4, he=1.4), bracket=(0, np.pi / 2)
).x
prep = cirq.Circuit.from_moments(
    *rec.variational_ground_state_minimal_qubits(grid, theta)
)
step = cirq.Circuit.from_moments(
    *rec.trotter_step_minimal_qubits(
        grid, 0.3, 0, 1.4, extra_z_plaquette_indices=[(0, 1), (3, 1)]
    )
)
outer = [cirq.GridQubit(-2, 1), cirq.GridQubit(6, 1)]
qs = sorted(grid.physical_qubits)
sim = cirq.Simulator(dtype=np.complex128)
out = sim.simulate(prep + step * 9, qubit_order=outer + qs).final_state_vector.reshape(
    4, -1
)
prob = np.abs(out[0]) ** 2
assert prob.sum() > 1 - 1e-12 and not np.any(out[1:])
edges = []
for q in qs:
    if q.row % 2 == 0:
        a = ((q.row) // 2, (q.col + 1) // 2)
        b = (a[0] + 1, a[1])
    else:
        a = ((q.row + 1) // 2, (q.col) // 2)
        b = (a[0], a[1] + 1)
    edges.append((a, b))
assert len({v for edge in edges for v in edge}) == 12
total = 0.0
outside = 0.0
accepted = 0
for m, p in enumerate(prob):
    if not p > 1e-22:
        continue
    used = [e for i, e in enumerate(edges) if (m >> (16 - i)) & 1]
    if any(k % 2 for k in Counter(v for e in used for v in e).values()):
        outside += p
        continue
    seen = {(0, 1)}
    for _ in range(11):
        seen |= {v for e in used if not seen.isdisjoint(e) for v in e}
    if (3, 1) in seen:
        total += p
        accepted += 1
result = {
    "commit": commit,
    "theta": theta,
    "qubits": 19,
    "steps": 9,
    "connected_probability": float(total),
    "parity_leakage_above_threshold": float(outside),
    "accepted_masks_above_threshold": accepted,
}
assert accepted == 27 and abs(total - 0.0143820352) < 2e-8
print(json.dumps(result, indent=2))

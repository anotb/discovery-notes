"""Compare amplitudes with the official ReCirq gate circuit, including the exterior qubits."""
import sys
import argparse
import types
from pathlib import Path

import cirq
import numpy as np

import simulate as model

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("recirq", type=Path, help="Root of the pinned ReCirq checkout")
args = parser.parse_args()
# Only the two lattice-gauge modules are needed from the upstream tree.
package = types.ModuleType("recirq")
package.__path__ = [str((args.recirq / "recirq").resolve())]
sys.modules["recirq"] = package
from recirq.lattice_gauge import lattice_gauge_experiment as official
from recirq.lattice_gauge.lattice_gauge_grid import LGTGrid

grid = LGTGrid(cirq.GridQubit(0, 0), (1, 1), rows=3, cols=2)
physical = {q: cirq.GridQubit(q//5 - 1, q%5 - 1) for q in model.LINKS}
outer = [cirq.GridQubit(-2, 1), cirq.GridQubit(6, 1)]
order = outer + [physical[q] for q in reversed(model.LINKS)]
assert set(physical.values()) == set(grid.physical_qubits)
excitation = outer + [physical[q] for q in model.ARCH]
theta = model.mean_field_theta(5, 4)
simulator = cirq.Simulator(dtype=np.complex128)
for string in (False, True):
    circuit = cirq.Circuit.from_moments(*official.variational_ground_state_minimal_qubits(grid, theta))
    if string:
        circuit += cirq.Moment(cirq.X.on_each(excitation))
    step = cirq.Circuit.from_moments(*official.trotter_step_minimal_qubits(
        grid, model.DT, 0.5, model.HE, extra_z_plaquette_indices=[(0, 1), (3, 1)]))
    circuit += step * 2
    amplitudes = simulator.simulate(circuit, qubit_order=order).final_state_vector.reshape(4,-1)
    target = amplitudes[3 if string else 0]
    assert abs(np.linalg.norm(target) - 1) < 1e-12
    state = model.wala(theta, string)
    signs = np.zeros(len(model.WORDS), dtype=int)
    for v, star in model.STARS.items():
        parity = np.bitwise_count(model.WORDS & star).astype(np.int8) % 2
        signs += (-1 if string and v in model.ENDPOINTS else 1)*(1 - 2*parity)
    phase = np.exp(1j*model.DT*signs)
    t = 0.5*model.DT
    rx = np.array([[np.cos(t), 1j*np.sin(t)], [1j*np.sin(t), np.cos(t)]])
    for _ in range(2):
        state = model.evolve(state, phase, rx @ model.plus_xz(0,model.HE), "recirq")
    fidelity = abs(np.vdot(state, target))**2
    assert abs(fidelity-1) < 2e-11
    print("string" if string else "vacuum", f"two-step wavefunction fidelity {fidelity:.15f}")

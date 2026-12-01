"""Evolve the zero-hopping control in the complete plaquette sector of an open grid."""
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import argparse
import json

import numpy as np


def layout(width, height):
    names = []
    for y in range(height):
        names.extend(f"h({x},{y})" for x in range(width - 1))
        if y + 1 < height:
            names.extend(f"v({x},{y})" for x in range(width))
    index = {name: i for i, name in enumerate(names)}
    faces = []
    for y in range(height - 1):
        for x in range(width - 1):
            boundary = (f"h({x},{y})", f"h({x},{y+1})", f"v({x},{y})", f"v({x+1},{y})")
            faces.append(sum(1 << index[name] for name in boundary))
    return names, index, faces


def sector_words(faces, initial):
    words = np.array([initial], dtype=np.uint64)
    for face in faces:
        words = np.concatenate((words, words ^ np.uint64(face)))
    return words


def shortest_counts(words, index, width, height):
    # Every shortest route between the chosen corners is monotone in x and y.
    row = [None] * width
    for y in range(height):
        for x in range(width):
            if (x, y) == (0, 0):
                row[x] = np.ones(len(words), dtype=np.uint16)
                continue
            count = np.zeros(len(words), dtype=np.uint16)
            if x:
                occupied = (words >> index[f"h({x-1},{y})"]) & 1
                count += row[x-1] * occupied.astype(np.uint16)
            if y:
                occupied = (words >> index[f"v({x},{y-1})"]) & 1
                count += row[x] * occupied.astype(np.uint16)
            row[x] = count
    return row[-1]


def evolve_face(state, face_index, angle):
    stride = 1 << face_index
    pairs = state.reshape(-1, 2, stride)
    lower = pairs[:, 0, :].copy()
    upper = pairs[:, 1, :]
    pairs[:, 0, :] = np.cos(angle) * lower + 1j * np.sin(angle) * upper
    upper[:] = np.cos(angle) * upper + 1j * np.sin(angle) * lower


def parse_face_weights(case, expected_faces):
    frame = [1 << q for q in range(case["qubits"])]
    found = {}
    for gate, *args in case["trotter_step"]:
        if gate == "cx":
            c, t = args
            frame[c] ^= frame[t]
        elif gate == "xx":
            mask = frame[args[0]] ^ frame[args[1]]
            assert mask not in found
            found[mask] = args[-1]
    assert frame == [1 << q for q in range(case["qubits"])]
    assert set(found) == set(expected_faces)
    return [found[face] for face in expected_faces]


def tiny_control():
    # A literal seven-link state on two adjacent faces has 128 amplitudes.
    names, index, faces = layout(3, 2)
    initial = sum(1 << index[s] for s in ("h(0,0)", "v(1,0)", "h(1,1)"))
    words = sector_words(faces, initial)
    full_bits = np.arange(1 << len(names), dtype=np.uint64)
    full = np.zeros(len(full_bits), dtype=complex)
    full[initial] = 1
    sector = np.array([1, 0, 0, 0], dtype=complex)
    field_phase = np.exp(0.4j * (len(names) - 2 * np.bitwise_count(full_bits).astype(int)))
    for _ in range(8):
        full *= field_phase
        sector *= field_phase[words]
        for j, face in enumerate(faces):
            full = np.cos(0.1) * full + 1j * np.sin(0.1) * full[full_bits ^ face]
            evolve_face(sector, j, 0.1)
        assert np.allclose(sector, full[words], atol=1e-14, rtol=0)
        assert abs(np.sum(np.abs(full)**2) - np.sum(np.abs(sector)**2)) < 1e-14
    assert shortest_counts(np.array([0, initial, (1 << len(names))-1], dtype=np.uint64),
                           index, 3, 2).tolist() == [0, 1, 3]


def run(case):
    width, height = case["lattice_sites"]
    names, index, faces = layout(width, height)
    assert names == case["qubit_links"]
    assert case["static_charges"] == [[0, 0], [width - 1, height - 1]]
    dt = float(Fraction(case["params"]["dt"]))
    angles = [dt * c for c in parse_face_weights(case, faces)]
    initial = sum(1 << q for q in case["string_qubits"])
    words = sector_words(faces, initial)
    assert len(np.unique(words)) == 1 << len(faces)
    shortest = shortest_counts(words, index, width, height)
    original = (words & initial) == initial
    assert np.all(shortest[original] >= 1)
    field = len(names) - 2 * np.bitwise_count(words).astype(np.int16)
    phase = np.exp(1j * dt * case["params"]["h_E"] * field)
    state = np.zeros(len(words), dtype=np.complex128)
    state[0] = 1
    rec = []
    for step in range(1, 9):
        state *= phase
        for j, angle in enumerate(angles):
            evolve_face(state, j, angle)
        weights = np.abs(state)**2
        norm = weights.sum()
        assert abs(norm - 1) < 2e-12
        rec.append(dict(step=step, norm=float(norm), p_original=float(weights[original].sum()),
                        p_any_shortest=float(weights[shortest != 0].sum()),
                        p_only_longer=float(weights[shortest == 0].sum()),
                        mean_shortest_count=float(np.sum(weights*shortest)), p_connected=1.0))
    return rec


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("instance", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    source = args.instance.read_bytes()
    tiny_control()
    report = dict(instance_sha256=sha256(source).hexdigest(), h_M=0,
                  note="Complete sector, double precision; endpoint connectivity follows from vertex parity.",
                  steps=run(json.loads(source)))
    content = json.dumps(report, indent=2) + "\n"
    if args.output:
        args.output.write_text(content, encoding="utf-8")
    print(content)

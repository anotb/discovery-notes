"""Check the deposited PennyLane HDF5 grouping and reproduce the extracted support."""
import argparse
from collections import Counter
import hashlib
import json
from math import pi
from pathlib import Path

import h5py

ROOT = Path(__file__).resolve().parent


def require(ok, message):
    if not ok:
        raise ValueError(message)


def old_tree(parent, index):
    name = parent["op_class_names"].asstr()[index]
    wires = json.loads(parent["op_wire_labels"].asstr()[index])
    child = parent[f"op_{index}"]
    if name == "Tensor":
        return ("Prod", [], [old_tree(child, i) for i in range(len(child["op_class_names"]))])
    if name in ("RX", "RY"):
        return (name, wires, [float(child[0])])
    return (name, wires, [])


def new_tree(node, parameters):
    name, metadata, children = node
    name = name.removeprefix("qml.")
    if name == "Prod":
        return (name, [], [new_tree(c, parameters) for c in children])
    return (name, metadata[0], list(parameters) if name in ("RX", "RY") else [])


def observable(group):
    if "treedef" in group:
        return new_tree(json.loads(group["treedef"][()].tobytes()), group["leaves"][:])
    require(len(group["op_class_names"]) == 1, "expected one operator")
    return old_tree(group, 0)


def word(tree, n):
    symbols = ["I"] * n

    def append(node):
        name, wires, children = node
        if name == "Prod":
            for child in children:
                append(child)
        elif name != "Identity":
            require(name in ("PauliX", "PauliY", "PauliZ") and len(wires) == 1, "invalid Pauli")
            i = wires[0]
            require(0 <= i < n and symbols[i] == "I", "invalid Pauli wire")
            symbols[i] = name[-1]

    append(tree)
    return "".join(symbols)


def read_hamiltonian(group, n):
    if "treedef" in group:
        name, _, children = json.loads(group["treedef"][()].tobytes())
        require(name == "qml.Sum", "expected sum")
        coefficients = group["leaves"][:]
        require(len(coefficients) == len(children), "missing coefficients")
        operators = []
        for node in children:
            require(node[0] == "qml.SProd" and node[2][0] is None, "expected scalar-product term")
            operators.append(new_tree(node[2][1], ()))
    else:
        require(list(group["op_class_names"].asstr()[:]) == ["Hamiltonian"], "expected Hamiltonian")
        legacy = group["op_0"]
        coefficients = legacy["hamiltonian_coeffs"][:]
        require(len(coefficients) == len(legacy["op_class_names"]), "missing coefficients")
        operators = [old_tree(legacy, i) for i in range(len(coefficients))]
    rows = [(word(op, n), float(c)) for op, c in zip(operators, coefficients)]
    require(all(c != 0 for _, c in rows) and len({w for w, _ in rows}) == len(rows), "zero or duplicate term")
    require(sum(set(w) == {"I"} for w, _ in rows) == 1, "expected one identity")
    return rows


def coefficients(row):
    if isinstance(row, h5py.Dataset):
        return [float(v) for v in row[:]]
    return [float(row[str(i)][()]) for i in range(len(row))]


def grouping(group, n, expected):
    cs, ops, rotations = (group[str(i)] for i in range(3))
    require(len(cs) == len(ops) == len(rotations), "mismatched group counts")
    seen = Counter()
    nontrivial = []
    all_settings = set()
    for k in range(len(cs)):
        i = str(k)
        axes = ["Z"] * n
        for j in range(len(rotations[i])):
            gate, wires, angles = observable(rotations[i][str(j)])
            wire, = wires
            angle, = angles
            require(0 <= wire < n and axes[wire] == "Z", "repeated rotation")
            if gate == "RX" and abs(angle - pi / 2) < 1e-12:
                axes[wire] = "Y"
            elif gate == "RY" and abs(angle + pi / 2) < 1e-12:
                axes[wire] = "X"
            else:
                raise ValueError("unexpected basis rotation")
        values = coefficients(cs[i])
        require(len(values) == len(ops[i]), "mismatched group length")
        contains_observable = False
        for j, c in enumerate(values):
            diagonal = word(observable(ops[i][str(j)]), n)
            require(set(diagonal) <= {"I", "Z"}, "transformed word is not diagonal")
            original = "".join(axis if d == "Z" else "I" for axis, d in zip(axes, diagonal))
            seen[(original, c)] += 1
            contains_observable |= "Z" in diagonal
        if contains_observable:
            nontrivial.append("".join(axes))
        all_settings.add("".join(axes))
    require(seen == Counter(expected), "deposited grouping differs from the Hamiltonian")
    forced = set()
    for w, _ in expected:
        if set(w) == {"I"}:
            continue
        feasible = [b for b in all_settings if all(x == "I" or x == y for x, y in zip(w, b))]
        if len(feasible) == 1:
            forced.add(feasible[0])
    require(forced == set(nontrivial), "nonconstant settings are not individually necessary in this schedule")
    return dict(deposited_rows=len(cs), identity_only_rows=len(cs) - len(nontrivial),
                distinct_nonidentity_settings=len(set(nontrivial)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("name")
    parser.add_argument("hdf5", type=Path)
    args = parser.parse_args()
    source = json.loads((ROOT / "sources.json").read_text())[args.name]
    with args.hdf5.open("rb") as raw:
        digest = hashlib.sha256()
        for chunk in iter(lambda: raw.read(1024 * 1024), b""):
            digest.update(chunk)
    require(digest.hexdigest() == source["hdf5_sha256"], "wrong HDF5 file")
    with h5py.File(args.hdf5, "r") as f:
        terms = read_hamiltonian(f["hamiltonian"], source["qubits"])
        audit = grouping(f["qwc_groupings"], source["qubits"], terms)
    words = [w for w, _ in terms]
    require(words == (ROOT / "inputs" / (args.name + ".txt")).read_text().splitlines(), "support differs")
    require(audit == source["deposited"], "group counts differ")
    print(args.name, len(terms), "terms", audit)


if __name__ == "__main__":
    main()

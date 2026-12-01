"""Propagate every elementary physical Pauli through a Clifford memory circuit."""
from collections import Counter, defaultdict
from itertools import product


def fault_sites(circuit):
    frame_x = [0] * circuit.num_qubits
    frame_z = [0] * circuit.num_qubits
    sites = []
    units = []
    records = []
    detectors = []
    logicals = [0] * circuit.num_observables
    next_site = 0
    counts = Counter()
    for instruction in circuit.flattened():
        gate = instruction.name
        args = [target.value for target in instruction.targets_copy()]
        if gate in {"TICK", "QUBIT_COORDS"}:
            continue
        if gate in {"RX", "R"}:
            for q in args:
                frame_x[q] = frame_z[q] = 0
        elif gate == "CX":
            for c, t in zip(args[::2], args[1::2]):
                frame_x[t] ^= frame_x[c]
                frame_z[c] ^= frame_z[t]
        elif gate in {"M", "MX"}:
            frame = frame_x if gate == "M" else frame_z
            records.extend(frame[q] for q in args)
        elif gate in {"DETECTOR", "OBSERVABLE_INCLUDE"}:
            signature = 0
            for t in args:
                signature ^= records[t]
            if gate == "DETECTOR":
                detectors.append(signature)
            else:
                logicals[int(instruction.gate_args_copy()[0])] ^= signature
        elif gate in {"DEPOLARIZE1", "DEPOLARIZE2", "X_ERROR", "Z_ERROR"}:
            size = 2 if gate == "DEPOLARIZE2" else 1
            if gate.startswith("DEPOLARIZE"):
                errors = [e for e in product("IXYZ", repeat=size) if set(e) != {"I"}]
            else:
                errors = [(gate[0],)]
            for idx in range(0, len(args), size):
                counts[gate] += 1
                for labels in errors:
                    bit = 1 << len(units)
                    sites.append(next_site)
                    units.append(15 // len(errors))
                    for q, pauli in zip(args[idx:idx + size], labels):
                        if pauli in "XY":
                            frame_x[q] ^= bit
                        if pauli in "ZY":
                            frame_z[q] ^= bit
                next_site += 1
        else:
            raise ValueError(gate)
    labels = [0] * len(units)
    for index, mask in enumerate(detectors + logicals):
        while mask:
            bit = mask & -mask
            labels[bit.bit_length() - 1] |= 1 << index
            mask ^= bit
    column_units = Counter()
    column_sites = defaultdict(set)
    for label, unit, site in zip(labels, units, sites):
        if label:
            column_units[label] += unit
            column_sites[label].add(site)
    return column_units, column_sites, dict(counts), len(units)

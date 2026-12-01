"""Build and project six-round BB90 circuits directly from the public board specification."""

import json
from pathlib import Path
import stim


def baseline():
    return {"instance": "bb90-d7", "sx": [[1, 3, 5, 6, 0, 2]] * 45,
            "sz": [[0, 6, 4, 3, 5, 1]] * 45}


def load_schedule(path):
    def unique(pairs):
        if len(dict(pairs)) != len(pairs):
            raise ValueError("duplicate JSON field")
        return dict(pairs)
    raw = Path(path).read_bytes()
    if len(raw) > 65536:
        raise ValueError("schedule exceeds board size limit")
    return json.loads(raw, object_pairs_hook=unique)


def geometry(schedule):
    if set(schedule) != {"instance", "sx", "sz"} or schedule["instance"] != "bb90-d7":
        raise ValueError("incorrect fields or instance")
    directions = {"A": [(9, 0), (0, 1), (0, 2)], "B": [(0, 0), (2, 0), (7, 0)]}
    layers = [[] for _ in range(7)]
    occupied = [set() for _ in layers]
    checks = {"X": [], "Z": []}
    order = {"X": {}, "Z": {}}
    for basis, key, blocks, offset, sign in [("X", "sx", "AB", 90, 1), ("Z", "sz", "BA", 135, -1)]:
        if not isinstance(schedule[key], list) or len(schedule[key]) != 45:
            raise ValueError("a basis must have 45 check rows")
        for check, timings in enumerate(schedule[key]):
            if (not isinstance(timings, list) or len(timings) != 6
                    or any(type(t) is not int or not 0 <= t <= 6 for t in timings)
                    or len(set(timings)) != 6):
                raise ValueError("each row must use six different integer layers from 0 to 6")
            data = []
            u, v = divmod(check, 3)
            for block, name in enumerate(blocks):
                for du, dv in directions[name]:
                    data.append(45 * block + 3 * ((u + sign * du) % 15) + ((v + sign * dv) % 3))
            checks[basis].append(data)
            for qubit, layer in zip(data, timings):
                ancilla = offset + check
                if qubit in occupied[layer] or ancilla in occupied[layer]:
                    raise ValueError("wire used twice in a layer")
                occupied[layer].update((qubit, ancilla))
                layers[layer].extend((ancilla, qubit) if basis == "X" else (qubit, ancilla))
                order[basis][check, qubit] = layer
    for x, x_data in enumerate(checks["X"]):
        for z, z_data in enumerate(checks["Z"]):
            overlap = set(x_data).intersection(z_data)
            if sum(order["X"][x, q] < order["Z"][z, q] for q in overlap) % 2:
                raise ValueError("invalid overlap parity")
    return layers, occupied, checks


def positions(mask):
    while mask:
        low = mask & -mask
        yield low.bit_length() - 1
        mask ^= low


def insert_basis(echelon, word):
    while word:
        col = word.bit_length() - 1
        if col not in echelon:
            echelon[col] = word
            return True
        word ^= echelon[col]
    return False


def logical_words(checks, basis):
    """Build a basis of the opposite-check kernel modulo same-side stabilizers."""
    mask = lambda row: sum(1 << i for i in row)
    opposite = "Z" if basis == "X" else "X"
    equations = {}
    for row in checks[opposite]:
        insert_basis(equations, mask(row))
    known = {}
    for row in checks[basis]:
        insert_basis(known, mask(row))
    words = []
    for free_column in sorted(set(range(90)).difference(equations), reverse=True):
        word = 1 << free_column
        for pivot in sorted(equations):
            if (word & equations[pivot]).bit_count() % 2:
                word |= 1 << pivot
        if insert_basis(known, word):
            words.append(word)
    if len(words) != 8:
        raise ValueError("the BB90 code must have eight logical observables")
    return words


def build(schedule, basis):
    layers, occupied, checks = geometry(schedule)
    data = list(range(90))
    all_wires = set(range(180))
    x_ancillas, z_ancillas = list(range(90, 135)), list(range(135, 180))
    c = stim.Circuit()
    p = 0.001
    rec = stim.target_rec
    anti = "Z_ERROR" if basis == "X" else "X_ERROR"
    c.append("R" + ("X" if basis == "X" else ""), data)
    c.append(anti, data, p)
    for round_index in range(6):
        c.append("RX", x_ancillas)
        c.append("R", z_ancillas)
        c.append("Z_ERROR", x_ancillas, p)
        c.append("X_ERROR", z_ancillas, p)
        c.append("DEPOLARIZE1", data, p)
        for pair_list, used in zip(layers, occupied):
            c.append("CX", pair_list)
            c.append("DEPOLARIZE2", pair_list, p)
            if idle := sorted(all_wires - used):
                c.append("DEPOLARIZE1", idle, p)
        c.append("Z_ERROR", x_ancillas, p)
        c.append("MX", x_ancillas)
        c.append("X_ERROR", z_ancillas, p)
        c.append("M", z_ancillas)
        c.append("DEPOLARIZE1", data, p)
        start = -90 if basis == "X" else -45
        for check in range(45):
            now = start + check
            records = [rec(now)] if round_index == 0 else [rec(now), rec(now - 90)]
            c.append("DETECTOR", records)
    c.append(anti, data, p)
    c.append("M" + ("X" if basis == "X" else ""), data)
    for check, touched in enumerate(checks[basis]):
        c.append("DETECTOR", [rec(q - 90) for q in touched] + [rec(start + check - 90)])
    for index, word in enumerate(logical_words(checks, basis)):
        c.append("OBSERVABLE_INCLUDE", [rec(q - 90) for q in positions(word)], index)
    return c


def export(schedule, basis, destination):
    model = build(schedule, basis).detector_error_model(flatten_loops=True)
    if (model.num_detectors, model.num_observables) != (315, 8):
        raise ValueError("unexpected circuit dimensions")
    columns = set()
    for operation in model.flattened():
        if operation.type != "error":
            continue
        syndrome = observable = 0
        for target in operation.targets_copy():
            if target.is_logical_observable_id():
                observable ^= 1 << target.val
            elif target.is_relative_detector_id():
                syndrome ^= 1 << target.val
            else:
                raise ValueError("unexpected non-DEM target")
        if syndrome or observable:
            columns.add((syndrome, observable))
    with Path(destination).open("w") as stream:
        print(len(columns), file=stream)
        for syndrome, observable in sorted(columns):
            slices = [(syndrome >> (45 * t)) & (2**45 - 1) for t in range(7)]
            print(observable, *slices, file=stream)
    return len(columns)

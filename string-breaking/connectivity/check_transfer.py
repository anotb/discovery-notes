"""Compare the transfer to a direct graph traversal for every computational basis state."""

import json
from collections import defaultdict
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from transfer import automaton, probability, shortest_automaton


def bfs(edges, bits, source, target):
    adjacency = defaultdict(set)
    for (i, j), b in zip(edges, bits):
        if b:
            adjacency[i].add(j)
            adjacency[j].add(i)
    distances = {source: 0}
    queue = [source]
    for v in queue:
        for neighbor in adjacency[v] - distances.keys():
            distances[neighbor] = distances[v] + 1
            queue.append(neighbor)
    return distances.get(target)


def test():
    edges = [
        ((x, y), w)
        for x in range(3)
        for y in range(3)
        for w in ((x + 1, y), (x, y + 1))
        if max(w) < 3
    ]
    rng = np.random.default_rng(142)
    for case in range(4):
        rng.shuffle(edges)
        start, end = (0, 0), (2, 2)
        bdd = automaton(edges, start, end)
        shortest = shortest_automaton(edges, start, end)
        coeff = rng.normal(size=2 ** len(edges)) + 1j * rng.normal(size=2 ** len(edges))
        coeff /= np.linalg.norm(coeff)
        cur = coeff.reshape(1, -1)
        tensors = []
        for _ in edges[:-1]:
            u, s, v = np.linalg.svd(
                cur.reshape(cur.shape[0] * 2, -1), full_matrices=False
            )
            tensors.append(u.reshape(cur.shape[0], 2, -1))
            cur = s[:, None] * v
        tensors.append(cur.reshape(cur.shape[0], 2, 1))
        brute = np.zeros(2)
        for idx, bits in enumerate(product((0, 1), repeat=len(edges))):
            length = bfs(edges, bits, start, end)
            for j, (diagram, truth) in enumerate(
                ((bdd, length is not None), (shortest, length == 4))
            ):
                pos = diagram[1]
                for layer, b in zip(diagram[0], bits):
                    pos = -1 if pos == -1 else layer[pos][b]
                assert (pos == 0) == truth
                if truth:
                    brute[j] += abs(coeff[idx]) ** 2
        contracted = np.array(
            [probability(tensors, bdd), probability(tensors, shortest)]
        )
        assert np.max(np.abs(brute - contracted)) < 1e-12, (brute, contracted)
        print(case, brute, contracted)


def check_first_step():
    from probe import HUB, run, sim

    data = json.loads((HUB / "inputs/lgt49-t4-cap33.json").read_text())
    order = sim.wire_order(data["qubit_links"], "order-none")
    pos = {q: i for i, q in enumerate(order)}
    plaquettes = [
        [pos[q] for q in support]
        for support, _ in sim.parse_rotations(data)["X"]
        if len(support) > 1
    ]
    crossings = max(
        sum(min(p) < cut <= max(p) for p in plaquettes) for cut in range(len(order) + 1)
    )
    assert crossings == 4
    # Each crossing Pauli exponential has operator Schmidt rank at most two.
    # The product-state input therefore needs at most 2**4 Schmidt values.
    with TemporaryDirectory() as tmp:
        out = Path(tmp) / "one-step.json"
        run(2**crossings, 1, "order-none", False, out)
        row = json.loads(out.read_text())["results"][0]
    assert row["state_error_bound"] < 1e-12
    assert abs(row["any_path"] - 0.91380308787924) < 1e-12
    assert abs(row["any_shortest"] - 0.91219645216548) < 1e-12


if __name__ == "__main__":
    test()
    check_first_step()

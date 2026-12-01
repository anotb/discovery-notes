"""Sample graph observables on the 49 physical links of the QArena reconstruction."""

import argparse
import json
import re
import sys
import time
from collections import Counter, deque
from copy import copy
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.stats import beta

MODEL = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(MODEL))
from simulate import State, coordinates, parse_rotations, wire_order


def bitmask(indices):
    return sum(1 << index for index in indices)


class LinkGrid:
    def __init__(self, specification):
        width, height = specification["lattice_sites"]
        self.sites = width * height
        source, sink = specification["static_charges"]
        self.source = source[0] + width * source[1]
        self.sink = sink[0] + width * sink[1]
        assert (source, sink) == ([0, 0], [width - 1, height - 1])
        self.original = bitmask(specification["string_qubits"])
        self.edges = []
        self.neighbors = [[] for _ in range(self.sites)]
        self.forward = [[] for _ in range(self.sites)]
        for q, label in enumerate(specification["qubit_links"]):
            direction, x, y = re.fullmatch(r"([hv])\((\d+),(\d+)\)", label).groups()
            x, y = int(x), int(y)
            assert 0 <= x < width - (direction == "h")
            assert 0 <= y < height - (direction == "v")
            start = x + width * y
            end = start + (1 if direction == "h" else width)
            assert (start, end) not in self.edges
            self.edges.append((start, end))
            self.neighbors[start].append((1 << q, end))
            self.neighbors[end].append((1 << q, start))
            self.forward[start].append((1 << q, end))
        assert len(self.edges) == height * (width - 1) + width * (height - 1)
        assert self.distance(self.original) == (width - 1) + (height - 1)

    def distance(self, occupied):
        """Shortest graph distance, or None if the corners are disconnected."""
        seen = 1 << self.source
        todo = deque([(self.source, 0)])
        while todo:
            site, depth = todo.popleft()
            if site == self.sink:
                return depth
            for link, other in self.neighbors[site]:
                if link & occupied and not (seen & (1 << other)):
                    seen |= 1 << other
                    todo.append((other, depth + 1))
        return None

    def shortest_count(self, occupied):
        """Count occupied Manhattan-length corner paths using right/up edges."""
        counts = [0] * self.sites
        counts[self.source] = 1
        for start, paths in enumerate(counts):
            if paths:
                for link, end in self.forward[start]:
                    if occupied & link:
                        counts[end] += paths
        return counts[self.sink]

    def classify(self, occupied):
        shortest = self.shortest_count(occupied)
        if occupied & self.original == self.original:
            return "original_present", shortest
        if shortest:
            return "original_absent_shortest_present", shortest
        if self.distance(occupied) is not None:
            return "detour_only", 0
        return "disconnected", 0


def occupations(state, rng, size, physical_probes, batch=256):
    """Yield independent physical Z-basis snapshots from one normalized MPS."""
    measurement = copy(state)
    measurement.a = state.a.copy()
    measurement.move(0)

    # For a fixed measured prefix, right orthonormality makes the squared
    # norm of each next prefix the weight of every suffix that extends it.
    tensors = [
        (np.ascontiguousarray(t[:, 0, :]), np.ascontiguousarray(t[:, 1, :]))
        for t in measurement.a
    ]
    for start in range(0, size, batch):
        n = min(batch, size - start)
        boundary = np.ones((n, 1), complex)
        bits = np.empty((n, len(tensors)), dtype=np.uint8)
        for i, (t0, t1) in enumerate(tensors):
            next0, next1 = boundary @ t0, boundary @ t1
            weight0 = np.einsum("nk,nk->n", next0.conj(), next0).real
            weight1 = np.einsum("nk,nk->n", next1.conj(), next1).real
            choose1 = rng.random(n) < weight1 / (weight0 + weight1)
            weight = np.where(choose1, weight1, weight0)
            boundary = np.where(choose1[:, None], next1, next0) / np.sqrt(
                weight[:, None]
            )
            bits[:, i] = choose1

        physical = np.zeros(n, dtype=np.uint64)
        for i, indices in enumerate(physical_probes):
            z_bits = np.bitwise_xor.reduce(bits[:, indices], axis=1).astype(np.uint64)
            physical |= z_bits << np.uint64(i)
        yield from map(int, physical)


def clopper_pearson(count, size, alpha):
    lower = float(beta.ppf(alpha / 2, count, size - count + 1)) if count else 0.0
    upper = (
        float(beta.ppf(1 - alpha / 2, count + 1, size - count)) if count < size else 1.0
    )
    return {"count": count, "fraction": count / size, "interval": [lower, upper]}


def max_event_error(norm_sq, epsilon):
    """TVD bound for the exact state compared with the normalized truncated MPS."""
    norm = np.sqrt(norm_sq)
    loss = max(0.0, (epsilon**2 - (1 - norm) ** 2) / (2 * norm))
    return float(np.sqrt(loss * (2 - loss))) if loss < 1 else 1.0


def shuffle_control(grid, snapshots, rng, repeats):
    bits = np.asarray(snapshots, dtype=np.uint64)
    powers = np.left_shift(np.uint64(1), np.arange(len(grid.edges), dtype=np.uint64))
    columns = (bits[:, None] & powers[None, :]) != 0
    connected = []
    for _ in range(repeats):
        shuffled = np.column_stack([rng.permutation(column) for column in columns.T])
        occupations = shuffled @ powers
        connected.append(
            sum(grid.distance(int(mask)) is not None for mask in occupations)
        )
    size = len(bits)
    return {
        "repeats": repeats,
        "per_link_marginals": columns.mean(axis=0).tolist(),
        "connected_counts": connected,
        "mean_connected_fraction": float(np.mean(connected) / size),
        "connected_fraction_range": [min(connected) / size, max(connected) / size],
        "interpretation": "Shuffle variation is conditional on shared empirical link marginals.",
    }


def analyze(state, grid, rng, samples, physical_probes, shuffle_rng, shuffles):
    classes = Counter()
    histogram = Counter()
    snapshots = []
    for occupied in occupations(state, rng, samples, physical_probes):
        if shuffles:
            snapshots.append(occupied)
        category, shortest_count = grid.classify(occupied)
        classes[category] += 1
        histogram[shortest_count] += 1
    original = classes["original_present"]
    other_shortest = classes["original_absent_shortest_present"]
    detour = classes["detour_only"]
    disconnected = classes["disconnected"]
    events = {
        "original_present": original,
        "original_absent_connected": other_shortest + detour,
        "disconnected": disconnected,
        "any_connection": original + other_shortest + detour,
        "any_shortest": original + other_shortest,
        "original_absent_shortest_present": other_shortest,
        "detour_only": detour,
    }
    exact_original, norm_sq = state.observe(
        [
            physical_probes[q]
            for q in range(len(physical_probes))
            if grid.original >> q & 1
        ]
    )
    mean = sum(k * count for k, count in histogram.items()) / samples
    variance = sum((k - mean) ** 2 * count for k, count in histogram.items()) / (
        samples - 1
    )
    results = {
        "samples": samples,
        "binomial_intervals": "95% joint coverage within a row by Bonferroni, sampling only",
        "events": {
            name: clopper_pearson(count, samples, 0.05 / len(events))
            for name, count in events.items()
        },
        "shortest_path_count_histogram": dict(sorted(histogram.items())),
        "mean_number_of_shortest_paths": mean,
        "mean_standard_error": (variance / samples) ** 0.5,
        "mps_original_projector": exact_original / norm_sq,
        "norm_sq": norm_sq,
        "error_norm_bound": state.err_sum,
        "event_error_allowance": max_event_error(norm_sq, state.err_sum),
        "max_bond_dimension": max(t.shape[-1] for t in state.a),
    }
    if shuffles:
        results["link_shuffle_control"] = shuffle_control(
            grid, snapshots, shuffle_rng, shuffles
        )
    return results


def run(
    specification, cap, steps, order, tree, samples, seed, matter, output, shuffles
):
    grid = LinkGrid(specification)
    layers = parse_rotations(specification)
    if not matter:
        layers["X"] = [
            (support, angle) for support, angle in layers["X"] if len(support) > 1
        ]

    # Translate each physical single-link Z operator along with the circuit.
    # The resulting Z supports turn sampled coordinate bits into physical links.
    probe_count = len(grid.edges)
    layers["Z"].extend(((q,), 0.0) for q in range(probe_count))
    layers, initial, _ = coordinates(specification, layers, tree)
    probes = layers["Z"][-probe_count:]
    layers["Z"] = layers["Z"][:-probe_count]
    sites = wire_order(specification["qubit_links"], order)
    positions = {q: i for i, q in enumerate(sites)}
    physical_probes = [tuple(positions[q] for q in support) for support, _ in probes]
    operations = {}
    for kind in layers:
        mapped = [
            (tuple(sorted(positions[q] for q in support)), angle)
            for support, angle in layers[kind]
        ]
        operations[kind] = sorted(mapped, key=lambda item: (len(item[0]) > 1, item[0]))

    state = State([q in initial for q in sites], cap, 1e-13)
    first = next(occupations(state, np.random.default_rng(0), 1, physical_probes))
    assert first == grid.original
    dt = float(Fraction(specification["params"]["dt"]))
    last = max(steps)
    seeds = np.random.SeedSequence(seed).spawn(last)
    start = time.monotonic()
    rows = []
    for step in range(1, last + 1):
        kinds = ["X"] if step == 1 else ["Z", "X"]
        for kind in kinds:
            for support, angle in operations[kind]:
                state.gate(support, angle * dt, kind)
        if step not in steps:
            continue
        row = {
            "step": step,
            "dt": dt,
            "cap": cap,
            "order": order,
            "basis": tree,
            "matter_rotations": matter,
            "seed": seed,
        }
        step_seed = seeds[step - 1]
        row.update(
            analyze(
                state,
                grid,
                np.random.default_rng(step_seed),
                samples,
                physical_probes,
                np.random.default_rng(step_seed.spawn(1)[0]),
                shuffles,
            )
        )
        row["elapsed_seconds"] = round(time.monotonic() - start, 2)
        print(json.dumps(row), flush=True)
        rows.append(row)
        if output:
            output.write_text(json.dumps(rows, indent=2) + "\n")
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input", type=Path, default=MODEL / "inputs" / "lgt49-t4-cap33.json"
    )
    parser.add_argument("--cap", type=int, default=64)
    parser.add_argument("--steps", type=int, nargs="+", default=[2, 4])
    parser.add_argument("--order", default="column")
    parser.add_argument("--tree", default="none")
    parser.add_argument("--samples", type=int, default=4000)
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--no-matter", action="store_true")
    parser.add_argument("--shuffles", type=int, default=0)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if args.samples < 2 or args.cap < 1 or min(args.steps) < 1:
        parser.error("Use a positive cap and steps, and at least two samples per step.")
    if args.shuffles < 0:
        parser.error("The shuffle count must be nonnegative.")
    run(
        json.loads(args.input.read_text()),
        args.cap,
        args.steps,
        args.order,
        args.tree,
        args.samples,
        args.seed,
        not args.no_matter,
        args.output,
        args.shuffles,
    )


if __name__ == "__main__":
    main()

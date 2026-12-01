"""Independent graph and measurement checks for the snapshot analysis."""

import json
from collections import Counter
from hashlib import sha256
from itertools import product
from math import comb
from pathlib import Path

import numpy as np
from sample_connectivity import MODEL, LinkGrid, State, bitmask, occupations


def brute_force_paths(grid):
    paths = []

    def visit(node, visited, links):
        if node == grid.sink:
            paths.append(links)
            return
        for q, (a, b) in enumerate(grid.edges):
            if node not in (a, b):
                continue
            other = b if node == a else a
            if not visited & (1 << other):
                visit(other, visited | (1 << other), links | (1 << q))

    visit(grid.source, 1 << grid.source, 0)
    return paths


def graph_check(full):
    small = LinkGrid(
        {
            "lattice_sites": [3, 2],
            "static_charges": [[0, 0], [2, 1]],
            "string_qubits": [0, 1, 4],
            "qubit_links": [
                "h(0,0)",
                "h(1,0)",
                "v(0,0)",
                "v(1,0)",
                "v(2,0)",
                "h(0,1)",
                "h(1,1)",
            ],
        }
    )
    simple_paths = brute_force_paths(small)
    classes = set()
    for snapshot in range(1 << len(small.edges)):
        occupied_paths = [p for p in simple_paths if p & snapshot == p]
        distances = [p.bit_count() for p in occupied_paths]
        category, count = small.classify(snapshot)
        assert small.distance(snapshot) == min(distances, default=None)
        assert count == distances.count(3)
        assert (category == "disconnected") == (not occupied_paths)
        assert (category == "detour_only") == (
            bool(occupied_paths) and 3 not in distances
        )
        classes.add(category)
    assert len(classes) == 4

    all_links = (1 << len(full.edges)) - 1
    assert full.shortest_count(all_links) == comb(9, 4)
    assert full.classify(full.original) == ("original_present", 1)
    assert full.classify(0) == ("disconnected", 0)


def dense_state_check():
    n = 5
    initial = 0b10001
    gates = [
        ((0, 1, 4), 0.83, "X"),
        ((0, 2), -0.37, "X"),
        ((3,), -0.41, "X"),
        ((0, 2, 3), -0.76, "Z"),
        ((3, 4), 0.93, "Z"),
        ((2,), 0.53, "Z"),
        ((0, 1, 2, 3), 0.32, "X"),
        ((0,), 0.52, "X"),
        ((0, 1, 4), 0.42, "X"),
    ]
    dense = np.zeros(1 << n, complex)
    dense[initial] = 1
    mps = State([(initial >> q) & 1 for q in range(n)], 32, 1e-13)
    for sites, angle, axis in gates:
        mps.gate(sites, angle, axis)
        mask = bitmask(sites)
        original = dense.copy()
        for b in range(1 << n):
            flipped = original[b ^ mask]
            signed = (-1) ** ((b & mask).bit_count()) * original[b]
            dense[b] = np.cos(angle) * original[b] + 1j * np.sin(angle) * (
                flipped if axis == "X" else signed
            )
    assert np.isclose(np.vdot(dense, dense).real, 1)
    assert mps.err_sum < 1e-12

    # Exercise a synthetic invertible parity transform and single-wire permutation.
    probes = ((0, 3), (4,), (1, 3), (3,), (2, 4))
    masks = [bitmask(qs) for qs in probes]
    decoded = [
        sum(((b & mask).bit_count() % 2) << q for q, mask in enumerate(masks))
        for b in range(1 << n)
    ]
    assert sorted(decoded) == list(range(1 << n))
    p = dict(zip(decoded, abs(dense) ** 2))
    samples = 50000
    counts = Counter(occupations(mps, np.random.default_rng(26113005), samples, probes))
    assert not [b for b in counts if p[b] < 1e-25]
    for b, probability in p.items():
        se = (probability * (1 - probability) / samples) ** 0.5
        assert abs(counts[b] / samples - probability) < 5 * se + 2 / samples
    target = [probes[0], probes[2]]
    projected, norm_sq = mps.observe(target)
    assert (
        abs(projected / norm_sq - sum(prob for b, prob in p.items() if b & 5 == 5))
        < 1e-12
    )


def parity_control(specification, grid):
    links = {name: q for q, name in enumerate(specification["qubit_links"])}
    loops = [
        bitmask(
            links[name]
            for name in (
                f"h({x},{y})",
                f"h({x},{y + 1})",
                f"v({x},{y})",
                f"v({x + 1},{y})",
            )
        )
        for x, y in product(range(5), range(4))
    ]
    rng = np.random.default_rng(26113006)
    words = [
        0,
        (1 << len(loops)) - 1,
        *rng.integers(0, 1 << len(loops), size=5000).tolist(),
    ]
    for word in words:
        occupancy = grid.original
        for i, loop in enumerate(loops):
            if word >> i & 1:
                occupancy ^= loop
        odd_vertices = 0
        for q, (a, b) in enumerate(grid.edges):
            if occupancy >> q & 1:
                odd_vertices ^= (1 << a) | (1 << b)
        assert odd_vertices == bitmask([grid.source, grid.sink])
        assert grid.classify(occupancy)[0] != "disconnected"


def archive_check():
    local = Path(__file__).resolve().parent
    exact = json.loads((MODEL / "no-matter" / "results.json").read_text())
    frontier = json.loads(
        (MODEL / "connectivity" / "frontier-results.json").read_text()
    )
    contraction = {row["step"]: row for row in frontier["runs"]["opt192"]["results"]}
    assert (
        sha256((MODEL / "inputs" / "lgt49-t4-cap33.json").read_bytes()).hexdigest()
        == exact["instance_sha256"]
    )
    benchmark = {row["step"]: row for row in exact["steps"]}
    for row in json.loads((local / "control-no-matter.json").read_text()):
        target = benchmark[row["step"]]
        events = row["events"]
        assert events["disconnected"]["count"] == 0
        for name, key in [
            ("original_present", "p_original"),
            ("any_shortest", "p_any_shortest"),
            ("detour_only", "p_only_longer"),
        ]:
            lower, upper = events[name]["interval"]
            assert lower <= target[key] <= upper
        assert abs(row["mps_original_projector"] - target["p_original"]) < 1e-9
    for name, steps in (
        ("tree-192", [2, 4]),
        ("physical-384", [2, 4]),
        ("control-link-shuffle", [4]),
    ):
        rows = json.loads((local / f"{name}.json").read_text())
        assert [row["step"] for row in rows] == steps
        for row in rows:
            events = row["events"]
            assert (
                sum(
                    events[k]["count"]
                    for k in (
                        "original_present",
                        "original_absent_connected",
                        "disconnected",
                    )
                )
                == row["samples"]
            )
            lower, upper = events["original_present"]["interval"]
            assert lower <= row["mps_original_projector"] <= upper
            p_original = 0.506267 if row["step"] == 2 else 0.06187652
            assert abs(row["mps_original_projector"] - p_original) < 0.001
            if name in {"physical-384", "tree-192"}:
                for event, reference in (
                    ("any_connection", "any_path"),
                    ("any_shortest", "any_shortest"),
                    ("detour_only", "detour_only"),
                ):
                    lower, upper = events[event]["interval"]
                    assert lower <= contraction[row["step"]][reference] <= upper
            if name == "control-link-shuffle":
                shuffle = row["link_shuffle_control"]
                assert len(shuffle["per_link_marginals"]) == 49
                assert (
                    shuffle["connected_fraction_range"][1]
                    < events["any_connection"]["interval"][0]
                )
    print(
        "Archived snapshots agree with separate frontier, no-matter sector and one-path projector contractions."
    )


def run_checks(spec):
    full = LinkGrid(spec)
    graph_check(full)
    dense_state_check()
    parity_control(spec, full)
    print(
        "All 128 small-grid configurations, a dense complex-state control with 50,000 "
        "snapshots, and 5,002 full-grid plaquette boundary checks passed."
    )
    archive_check()


if __name__ == "__main__":
    spec = json.loads((MODEL / "inputs" / "lgt49-t4-cap33.json").read_bytes())
    run_checks(spec)

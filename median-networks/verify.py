# /// script
# requires-python = ">=3.10"
# dependencies = ["python-sat==1.9.dev25"]
# ///
"""Check comparator counts, packed depth and central order statistics."""
import argparse
import hashlib
import json
from pathlib import Path
from zipfile import ZipFile

from pysat.solvers import Solver


HERE = Path(__file__).resolve().parent
PARENT_SHA256 = "03eeea57d6ab1690b1da6d91ba0271b6b59aa0d637c7ad9d72f5e3d7fa19db34"


def check(network):
    n, size, depth = (network[key] for key in ("N", "L", "D"))
    if n < 3 or len(network["nw"]) != size:
        raise ValueError("Invalid number of inputs or comparators.")
    left, right = (n - 1) // 2, n // 2
    centers = sorted({left, right})
    if network["outputs"] != centers:
        raise ValueError("Expected the middle wire or wires as outputs.")
    wires = list(range(1, n + 1))
    last = [0] * n
    clauses = []
    for i, (a, b) in enumerate(network["nw"]):
        if type(a) is not int or type(b) is not int or not 0 <= a < b < n:
            raise ValueError(f"Invalid ascending comparator at index {i}.")
        last[a] = last[b] = max(last[a], last[b]) + 1
        x, y = wires[a], wires[b]
        low, high = n + 2*i + 1, n + 2*i + 2
        # For binary values the low output is AND, the high output is OR.
        clauses.extend([[-low, x], [-low, y], [low, -x, -y]])
        clauses.extend([[high, -x], [high, -y], [-high, x, y]])
        wires[a], wires[b] = low, high
    if max(last) != depth:
        raise ValueError(f"Packed depth {max(last)} differs from the declared depth {depth}.")

    tests = [(k, c) for k in range(left) for c in centers]
    tests += [(c, k) for k in range(right + 1, n) for c in centers]
    with Solver(name="cadical195", bootstrap_with=clauses) as solver:
        for a, b in tests:
            # A satisfying input would put 1 on the lower wire and 0 on the upper wire.
            if solver.solve(assumptions=[wires[a], -wires[b]]):
                model = set(solver.get_model())
                bits = "".join("1" if k in model else "0" for k in range(1, n+1))
                raise ValueError(f"Output inversion on wires {a} and {b} for input {bits}.")
    return len(tests)


def derive(network, archive):
    parent = json.loads(archive.read("sorting-networks-1.0.0/networks/" + network["parent"]))
    pattern = network["specialization"]
    if len(pattern) != parent["N"] or set(pattern) - set(".LH"):
        raise ValueError("Invalid parent specialization.")
    n = pattern.count(".")
    if n != network["N"]:
        raise ValueError("Specialization changes the expected input count.")
    free = iter(range(n))
    wires = [next(free) if c == "." else -1 if c == "L" else n for c in pattern]
    reduced = []
    for a, b in parent["nw"]:
        x, y = wires[a], wires[b]
        if x == -1 or y == n:
            continue
        if x == n or y == -1:
            wires[a], wires[b] = y, x
        else:
            reduced.append((x, y))

    k = pattern.count("L") + (n-1)//2
    outputs = wires[k:k+(1 if n%2 else 2)]
    live = set(outputs)
    kept = []
    for a, b in reversed(reduced):
        pair = {a, b}
        if not pair.intersection(live):
            continue
        if not kept and pair == live:
            continue  # Only the unordered pair is required.
        kept.append((a, b))
        live.update(pair)
    names = list(range(n))
    canonical = []
    for a, b in reversed(kept):
        if names[a] > names[b]:
            names[a], names[b] = names[b], names[a]
        canonical.append([names[a], names[b]])
    if sorted(names[i] for i in outputs) != network["outputs"]:
        raise ValueError("The rewired outputs differ.")
    deleted = network["deleted_after_pruning"]
    if deleted != sorted(set(deleted)) or not all(0 <= i < len(canonical) for i in deleted):
        raise ValueError("Invalid comparator deletion indices.")
    if [pair for i, pair in enumerate(canonical) if i not in deleted] != network["nw"]:
        raise ValueError("Parent reconstruction differs from the supplied circuit.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--parents-archive", type=Path, help="Also derive the circuits from Pursley's original ZIP.")
    parser.add_argument("networks", type=Path, nargs="*", help="Check selected Pursley-derived networks (default: all nine).")
    args = parser.parse_args()
    paths = args.networks or sorted((HERE / "networks").glob("Median_*.json")) + sorted((HERE / "odd").glob("Median_*.json"))
    if not args.networks and len(paths) != 9:
        raise ValueError("Expected all nine Pursley-derived circuits.")
    networks = [json.loads(path.read_bytes()) for path in paths]
    if args.parents_archive:
        if hashlib.sha256(args.parents_archive.read_bytes()).hexdigest() != PARENT_SHA256:
            raise ValueError("The parent ZIP differs from the frozen release.")
        with ZipFile(args.parents_archive) as archive:
            for network in networks:
                derive(network, archive)
        print(f"Reconstructed {len(paths)} comparator lists from the upstream release.")
    for path, network in zip(paths, networks):
        queries = check(network)
        print(f"{path.name}: {network['L']} comparators, depth {network['D']}; "
              f"{queries} forbidden output inversions proved impossible.")


if __name__ == "__main__":
    main()

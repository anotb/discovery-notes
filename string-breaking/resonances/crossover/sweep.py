"""Compute four- and eight-step endpoint connectivity at specified matter couplings."""
import argparse
import json
import os
import sys
from hashlib import sha256
from pathlib import Path

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[variable] = "1"

BASE = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(BASE))
sys.path.insert(0, str(BASE / "connectivity"))
from simulate import State, parse_rotations, wire_order
from transfer import automaton, edges_of, probability


def evaluate(case, sites, graph, coupling, cap):
    index = {q: i for i, q in enumerate(sites)}
    layers = {}
    for axis, terms in parse_rotations(case).items():
        gates = []
        for support, coefficient in terms:
            if axis == "Z" and len(support) > 1:
                assert abs(coefficient) == 2
                coefficient *= coupling / 2
            gates.append((tuple(sorted(index[q] for q in support)), coefficient / 10))
        layers[axis] = sorted(gates, key=lambda gate: (len(gate[0]) > 1, gate[0]))
    state = State([q in case["string_qubits"] for q in sites], cap, 1e-13)
    measured = {}
    for step in range(1, 9):
        for axis in ("X" if step == 1 else "ZX"):
            for support, theta in layers[axis]:
                state.gate(support, theta, axis)
        if step in (4, 8):
            norm = float((abs(state.a[state.center])**2).sum())
            measured[step] = float(probability(state.a, graph) / norm)
    return {"coupling": coupling, "cap": cap, "P4": measured[4], "P8": measured[8],
            "difference": measured[8]-measured[4]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cap", type=int, default=48)
    parser.add_argument("--nodes", nargs="+", type=float, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    raw = (BASE / "inputs/lgt49-t4-cap33.json").read_bytes()
    assert sha256(raw).hexdigest() == "0527cb5090dd5420a6169f0fc7b34394f0aac0c7aac686534ba9847ad7538541"
    case = json.loads(raw)
    assert case["params"] == {"J_p": 1, "J_s": 2, "h_E": 4, "h_M": 1, "dt": "1/10"}
    order = "order-none"
    sites = wire_order(case["qubit_links"], order)
    graph = automaton(edges_of([case["qubit_links"][q] for q in sites]), *map(tuple, case["static_charges"]))
    rows = []
    for node in args.nodes:
        result = evaluate(case, sites, graph, node, args.cap)
        print(result, flush=True)
        rows.append(result)
    args.output.write_text(json.dumps({"order": order, "cap": args.cap, "nodes": args.nodes, "rows": rows},
                                      indent=2) + "\n", encoding="utf-8")

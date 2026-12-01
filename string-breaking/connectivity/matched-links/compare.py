"""Compare path statistics to independent links with the same one-link occupation probabilities."""
import argparse
import copy
from fractions import Fraction
from hashlib import sha256
import json
import os
from pathlib import Path
import sys

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
import numpy as np

HERE = Path(__file__).resolve().parent
PUBLIC = HERE.parents[1]
sys.path.insert(0, str(PUBLIC))
sys.path.insert(0, str(HERE.parent))
import simulate
from transfer import automaton, edges_of, probability, shortest_automaton


def occupations(state):
    marginal = []
    for i in range(len(state.a)):
        state.move(i)
        probability_by_bit = np.sum(np.abs(state.a[i])**2, axis=(0, 2))
        marginal.append(float(probability_by_bit[1] / probability_by_bit.sum()))
    return marginal


def product_ensemble(marginal, any_path, shortest_path, original_sites):
    product = [np.sqrt([1-p, p]).reshape(1, 2, 1) for p in marginal]
    return {"any": float(probability(product, any_path)),
            "shortest": float(probability(product, shortest_path)),
            "original": float(np.prod([marginal[i] for i in original_sites]))}


def run(case, cap, steps, order, evaluate_error=False):
    sites = simulate.wire_order(case["qubit_links"], order)
    index = {q: i for i, q in enumerate(sites)}
    target = [{index[q]} for q in case["string_qubits"]]
    state = simulate.State([q in case["string_qubits"] for q in sites], cap, 1e-13)
    graph = edges_of([case["qubit_links"][q] for q in sites])
    terminals = list(map(tuple, case["static_charges"]))
    paths = automaton(graph, *terminals)
    shortest_paths = shortest_automaton(graph, *terminals)
    original_sites = [index[q] for q in case["string_qubits"]]
    infinite_temperature = product_ensemble([0.5]*len(sites), paths, shortest_paths, original_sites)
    assert infinite_temperature["original"] == 1/512
    layers = simulate.parse_rotations(case)
    clocks = {}
    for axis, ops in layers.items():
        wired = [(tuple(sorted(index[q] for q in support)), c) for support, c in ops]
        clocks[axis] = sorted(wired, key=lambda p: (len(p[0]) > 1, p[0]))
    dt = float(Fraction(case["params"]["dt"]))
    rows = []
    forward_error = 0.0
    if evaluate_error:
        sys.path.insert(0, str(PUBLIC/"adjoint"))
        from replay import canonical_norm, mixed, residual
    for n in range(1, steps+1):
        for axis in (["X"] if n == 1 else ["Z", "X"]):
            if evaluate_error:
                previous = copy.deepcopy(state)
            for support, coefficient in clocks[axis]:
                state.gate(support, coefficient*dt, axis)
            if evaluate_error:
                rotations = [(s, dt*c) for s, c in clocks[axis]]
                squared = canonical_norm(previous) + canonical_norm(state) - 2*mixed(state, previous, axis, rotations).real
                forward_error += residual(squared, state.err_sum - previous.err_sum, 2e-9)
        marginals = occupations(copy.deepcopy(state))
        original, norm = state.observe(target)
        for i in (0, len(sites)//2, len(sites)-1):
            q, den = state.observe([{i}])
            assert abs(marginals[i] - q/den) < 3e-11
        full = {"any": float(probability(state.a, paths)/norm),
                "shortest": float(probability(state.a, shortest_paths)/norm),
                "original": original/norm}
        null = product_ensemble(marginals, paths, shortest_paths, original_sites)
        assert all(p["original"] <= p["shortest"]+1e-12 <= p["any"]+2e-12 for p in (full, null))
        rows.append({"step": n, "full": full, "matched_independent": null,
                     "forward_error": forward_error if evaluate_error else None,
                     "mean_occupied_edges": sum(marginals),
                     "one_link_occupations_in_instance_order": [marginals[index[q]] for q in range(len(sites))]})
        print(n, full["any"], null["any"], full["original"], null["original"], flush=True)
    return {"cap": cap, "order": order, "infinite_temperature": infinite_temperature, "steps": rows}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cap", type=int, default=64)
    parser.add_argument("--steps", type=int, default=8)
    parser.add_argument("--order", default="column")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--evaluate-error", action="store_true")
    args = parser.parse_args()
    raw = (PUBLIC/"inputs/lgt49-t4-cap33.json").read_bytes()
    result = run(json.loads(raw), args.cap, args.steps, args.order, args.evaluate_error)
    result["input_sha256"] = sha256(raw).hexdigest()
    args.output.write_text(json.dumps(result, indent=2)+"\n", encoding="utf-8")

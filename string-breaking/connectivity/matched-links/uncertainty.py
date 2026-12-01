"""Bound an independent-links comparison using one pure-state norm error budget."""
import json
from math import sqrt
from pathlib import Path

from compare import PUBLIC, automaton, edges_of, product_ensemble, shortest_automaton, simulate


def projector_range(p, epsilon):
    # The sine of the angle from the exact state to the normalized trial state
    # is at most their distance to the span of the trial, hence at most epsilon.
    c = sqrt(1-epsilon**2)
    a, b = sqrt(p), sqrt(1-p)
    lower = 0.0 if a <= epsilon else (a*c-b*epsilon)**2
    upper = 1.0 if b <= epsilon else (a*c+b*epsilon)**2
    return lower, upper


def main():
    here = Path(__file__).resolve().parent
    experiment = json.loads((here/"cap128-column.json").read_text())
    adjoint = json.loads((PUBLIC/"adjoint/four-step.json").read_text())
    assert adjoint["order"] == experiment["order"] == "column"
    assert adjoint["cap"] == experiment["cap"] == 128
    row = experiment["steps"][-1]
    assert row["step"] == adjoint["steps"] == 4
    case = json.loads((PUBLIC/"inputs/lgt49-t4-cap33.json").read_text())
    sites = simulate.wire_order(case["qubit_links"], "column")
    graph = edges_of([case["qubit_links"][q] for q in sites])
    terminals = list(map(tuple, case["static_charges"]))
    bdd = automaton(graph, *terminals)
    shortest = shortest_automaton(graph, *terminals)
    positions = [sites.index(q) for q in case["string_qubits"]]
    epsilon = row["forward_error"]
    assert epsilon is not None and abs(epsilon-adjoint["forward_error"]) < 2e-6
    marg = row["one_link_occupations_in_instance_order"]
    bands = [projector_range(marg[q], epsilon) for q in sites]
    low, high = [product_ensemble(vals, bdd, shortest, positions) for vals in zip(*bands)]
    q_lo, q_hi = projector_range(row["full"]["any"], epsilon)
    out = {"step": 4, "cap": 128, "order": "column", "state_error": epsilon,
           "quantum_connected": row["full"]["any"], "quantum_range": [q_lo, q_hi],
           "matched_product_connected": row["matched_independent"]["any"],
           "matched_product_range": [low["any"], high["any"]],
           "ratio_point": row["full"]["any"]/row["matched_independent"]["any"],
           "ratio_lower": q_lo/high["any"], "ratio_upper": q_hi/low["any"],
           "note": "Truncation analysis in double precision. Floating-point rounding is not enclosed."}
    (here/"t4-range.json").write_text(json.dumps(out,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(out,indent=2))


if __name__ == "__main__":
    main()

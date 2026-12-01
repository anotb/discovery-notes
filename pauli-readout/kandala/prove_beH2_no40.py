#!/usr/bin/env python3
"""Generate a DRAT proof that the exact BeH2 terms need at least 41 local bases.

Requires python-sat (PySAT): `uv run --with python-sat python prove_beH2_no40.py`.
The proof input is the 164 exact Table S2 words in case-data.json.
"""

from __future__ import annotations

import hashlib
import itertools
import json
from pathlib import Path

from pysat.solvers import Solver


HERE = Path(__file__).resolve().parent
DATA = json.loads((HERE / "case-data.json").read_text(encoding="utf-8"))


def covers(word: str, basis: str) -> bool:
    return all(p == "I" or p == b for p, b in zip(word, basis))


def main() -> None:
    case = DATA["benchmarks"]["BeH2"]
    words = [row["word"] for row in case["terms"]]
    clique = case["conflict_clique_lower_certificate"]["term_list"]
    if len(clique) != 40 or any(word not in words for word in clique):
        raise ValueError("Expected the stored 40-term incompatibility clique")
    for a, b in itertools.combinations(clique, 2):
        if all(x == "I" or y == "I" or x == y for x, y in zip(a, b)):
            raise ValueError(f"Clique is not pairwise incompatible: {a}, {b}")

    all_bases = ["".join(a) for a in itertools.product("XYZ", repeat=6)]
    by_clique: list[list[str]] = [[] for _ in clique]
    basis_covers: dict[str, frozenset[str]] = {}
    for basis in all_bases:
        covered_clique = [i for i, word in enumerate(clique) if covers(word, basis)]
        if len(covered_clique) > 1:
            raise ValueError("One product basis covered two incompatible clique words")
        if not covered_clique:
            continue
        i = covered_clique[0]
        by_clique[i].append(basis)
        basis_covers[basis] = frozenset(word for word in words if covers(word, basis))

    # In a 40-setting cover, the 40 pairwise incompatible clique terms force
    # exactly one setting per clique term; any setting covering none is extra.
    # Within a clique-term group, a setting with a strict subset of another's
    # coverage is dominated and can be replaced by its superset.
    candidates_by_clique: list[list[str]] = []
    dominated: list[dict[str, str]] = []
    for group in by_clique:
        best_for_coverage: dict[frozenset[str], str] = {}
        for basis in group:
            covered = basis_covers[basis]
            best_for_coverage.setdefault(covered, basis)
        unique = list(best_for_coverage.items())
        kept = []
        for covered, basis in unique:
            dominators = [
                other_basis
                for other_covered, other_basis in unique
                if covered < other_covered
            ]
            if dominators:
                dominator = min(dominators)
                dominated.append({"basis": basis, "replaced_by": dominator})
            else:
                kept.append(basis)
        candidates_by_clique.append(sorted(kept))

    clauses: list[list[int]] = []
    variable_basis: dict[int, str] = {}
    variable_clique: dict[int, int] = {}
    variable = 1
    for i, group in enumerate(candidates_by_clique):
        vars_in_group = []
        for basis in group:
            variable_basis[variable] = basis
            variable_clique[variable] = i
            vars_in_group.append(variable)
            variable += 1
        if not vars_in_group:
            raise ValueError(f"No remaining setting covers clique word {clique[i]}")
        clauses.append(vars_in_group)  # at least one setting for this clique word
        clauses.extend([[-a, -b] for a, b in itertools.combinations(vars_in_group, 2)])  # at most one

    for word in words:
        if word in clique:
            continue
        vars_covering = [
            var for var, basis in variable_basis.items() if covers(word, basis)
        ]
        if not vars_covering:
            clauses.append([])  # explicit contradiction, should not occur for this instance
        else:
            clauses.append(vars_covering)

    nvars = variable - 1
    cnf_lines = [f"p cnf {nvars} {len(clauses)}"]
    cnf_lines.extend(" ".join(map(str, clause)) + (" " if clause else "") + "0" for clause in clauses)
    cnf_text = "\n".join(cnf_lines) + "\n"
    (HERE / "beH2-no40.cnf").write_text(cnf_text, encoding="ascii")

    solver = Solver(name="cadical195", bootstrap_with=clauses, with_proof=True)
    sat = solver.solve()
    if sat:
        raise ValueError("Unexpected satisfying assignment: this would be a 40-setting cover")
    proof = solver.get_proof()
    solver.delete()
    if not proof or not any(line.strip() == "0" for line in proof):
        raise ValueError("SAT solver did not return a DRAT refutation ending in the empty clause")
    proof_text = "\n".join(proof) + "\n"
    (HERE / "beH2-no40.drat").write_text(proof_text, encoding="ascii")

    metadata = {
        "claim": "No qubit-wise commuting local product-basis cover of the exact 164 BeH2 Table S2 Pauli words has 40 or fewer settings.",
        "reduction": "A 40-term pairwise-incompatible clique forces exactly one selected setting per clique word in any cover of size <=40; no setting covering none can be used. Dominated settings within a clique-word group are replaced by a setting covering a superset.",
        "clique_terms": clique,
        "all_local_bases": 729,
        "candidate_bases_after_clique_reduction": nvars,
        "dominated_basis_count": len(dominated),
        "dominated_bases": dominated,
        "cnf_variables": nvars,
        "cnf_clauses": len(clauses),
        "cnf_sha256": hashlib.sha256(cnf_text.encode("ascii")).hexdigest(),
        "drat_sha256": hashlib.sha256(proof_text.encode("ascii")).hexdigest(),
        "solver": "PySAT CaDiCaL 1.9.5 DRAT proof logger",
        "variables": [
            {"variable": var, "basis": variable_basis[var], "clique_word": clique[variable_clique[var]]}
            for var in sorted(variable_basis)
        ],
    }
    (HERE / "beH2-no40.meta.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {nvars}-variable, {len(clauses)}-clause CNF and {len(proof)}-line DRAT proof")
    print("CNF sha256", metadata["cnf_sha256"])
    print("DRAT sha256", metadata["drat_sha256"])


if __name__ == "__main__":
    main()

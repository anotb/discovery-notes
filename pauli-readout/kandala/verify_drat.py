#!/usr/bin/env python3
"""Pure-Python DRAT checker for the BeH2 no-40-local-bases proof."""

from __future__ import annotations

import hashlib
import itertools
import json
from pathlib import Path


HERE = Path(__file__).resolve().parent


def covers(word: str, basis: str) -> bool:
    return all(p == "I" or p == b for p, b in zip(word, basis))


def rebuild() -> tuple[str, list[str]]:
    data = json.loads((HERE / "case-data.json").read_text(encoding="utf-8"))
    row = data["benchmarks"]["BeH2"]
    words = [item["word"] for item in row["terms"]]
    clique = row["conflict_clique_lower_certificate"]["term_list"]
    if len(clique) != 40:
        raise ValueError("Expected a 40-word incompatibility clique")
    for a, b in itertools.combinations(clique, 2):
        if all(x == "I" or y == "I" or x == y for x, y in zip(a, b)):
            raise ValueError(f"Clique pair is QWC-compatible: {a}/{b}")

    by_clique = [[] for _ in clique]
    coverage = {}
    for chars in itertools.product("XYZ", repeat=6):
        basis = "".join(chars)
        covered = [i for i, word in enumerate(clique) if covers(word, basis)]
        if len(covered) > 1:
            raise ValueError("A basis covers two clique words")
        if covered:
            i = covered[0]
            by_clique[i].append(basis)
            coverage[basis] = frozenset(word for word in words if covers(word, basis))

    groups = []
    for group in by_clique:
        by_coverage = {}
        for basis in group:
            by_coverage.setdefault(coverage[basis], basis)
        entries = list(by_coverage.items())
        kept = []
        for term_set, basis in entries:
            if not any(term_set < other for other, _ in entries):
                kept.append(basis)
        groups.append(sorted(kept))

    clauses = []
    var_basis, next_var = {}, 1
    for group in groups:
        variables = []
        for basis in group:
            var_basis[next_var] = basis
            variables.append(next_var)
            next_var += 1
        clauses.append(variables)
        clauses.extend([[-a, -b] for a, b in itertools.combinations(variables, 2)])
    for word in words:
        if word in clique:
            continue
        variables = [v for v, basis in var_basis.items() if covers(word, basis)]
        if not variables:
            clauses.append([])
        else:
            clauses.append(variables)

    nvars = next_var - 1
    text = f"p cnf {nvars} {len(clauses)}\n" + "".join(
        " ".join(map(str, clause)) + (" " if clause else "") + "0\n" for clause in clauses
    )
    return text, clauses


def rup(database: list[frozenset[int]], clause: frozenset[int]) -> bool:
    assignment: dict[int, bool] = {}

    def assign(literal: int) -> bool:
        variable = abs(literal)
        value = literal > 0
        old = assignment.get(variable)
        if old is not None:
            return old == value
        assignment[variable] = value
        return True

    for literal in clause:
        if not assign(-literal):
            return True

    while True:
        changed = False
        for existing in database:
            satisfied = False
            unassigned = []
            for literal in existing:
                value = assignment.get(abs(literal))
                if value is None:
                    unassigned.append(literal)
                elif value == (literal > 0):
                    satisfied = True
                    break
            if satisfied:
                continue
            if not unassigned:
                return True
            if len(unassigned) == 1:
                if not assign(unassigned[0]):
                    return True
                changed = True
        if not changed:
            return False


def drat_check(cnf: list[list[int]], proof_lines: list[str]) -> int:
    database = [frozenset(clause) for clause in cnf]
    added_empty = False
    additions = 0
    for line_no, raw in enumerate(proof_lines, 1):
        line = raw.strip()
        if not line or line.startswith("c"):
            continue
        deletion = line.startswith("d ")
        payload = line[2:] if deletion else line
        numbers = [int(token) for token in payload.split()]
        if not numbers or numbers[-1] != 0:
            raise ValueError(f"Malformed DRAT line {line_no}: {line}")
        clause = frozenset(numbers[:-1])
        if deletion:
            try:
                database.remove(clause)
            except ValueError:
                pass  # Deleting a missing clause is a harmless no-op in DRAT.
            continue

        valid = rup(database, clause)
        if not valid:
            if not clause:
                raise ValueError(f"Empty clause is not RUP at proof line {line_no}")
            pivot = next(iter(numbers[:-1]))
            valid = True
            for existing in database:
                if -pivot not in existing:
                    continue
                resolvent = set(clause)
                resolvent.discard(pivot)
                resolvent.update(existing - {-pivot})
                if any(-literal in resolvent for literal in resolvent):
                    continue
                if not rup(database, frozenset(resolvent)):
                    valid = False
                    break
        if not valid:
            raise ValueError(f"DRAT addition failed RUP/RAT at proof line {line_no}: {line}")
        database.append(clause)
        additions += 1
        if not clause:
            added_empty = True
            break
    if not added_empty:
        raise ValueError("DRAT trace did not derive the empty clause")
    return additions


def main() -> None:
    meta = json.loads((HERE / "beH2-no40.meta.json").read_text(encoding="utf-8"))
    cnf_path, proof_path = HERE / "beH2-no40.cnf", HERE / "beH2-no40.drat"
    # Git may check these text files out with CRLF on Windows. Hash the
    # canonical DIMACS text (LF) so the certificate is portable across hosts.
    cnf_bytes = cnf_path.read_bytes().replace(b"\r\n", b"\n")
    proof_bytes = proof_path.read_bytes().replace(b"\r\n", b"\n")
    if hashlib.sha256(cnf_bytes).hexdigest() != meta["cnf_sha256"]:
        raise ValueError("CNF digest does not match proof metadata")
    if hashlib.sha256(proof_bytes).hexdigest() != meta["drat_sha256"]:
        raise ValueError("DRAT digest does not match proof metadata")
    reconstructed, _ = rebuild()
    if reconstructed.encode("ascii") != cnf_bytes:
        raise ValueError("CNF does not match the reduction rebuilt from exact Table S2 terms")
    cnf_lines = cnf_bytes.decode("ascii").splitlines()
    header = cnf_lines.pop(0).split()
    if header[:2] != ["p", "cnf"]:
        raise ValueError("Bad DIMACS header")
    clauses = [[int(lit) for lit in line.split()[:-1]] for line in cnf_lines]
    if len(clauses) != int(header[3]):
        raise ValueError("DIMACS clause count mismatch")
    additions = drat_check(clauses, proof_bytes.decode("ascii").splitlines())
    try:
        drat_check(clauses, ["0"])
    except ValueError:
        pass
    else:
        raise ValueError("Negative check failed: accepted an unsupported empty-clause proof")
    print(f"PASS: independently checked {additions} DRAT additions; no 40-setting cover exists")
    print("PASS: rejected a deliberately invalid one-line proof")


if __name__ == "__main__":
    main()

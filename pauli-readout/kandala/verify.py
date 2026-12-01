#!/usr/bin/env python3
"""Verify Kandala Table S2 basis assignments and local-setting minima."""

from __future__ import annotations

import itertools
import json
import math
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csr_matrix


DATA = Path(__file__).with_name("case-data.json")


def covers(term: str, basis: str) -> bool:
    return all(p == "I" or p == b for p, b in zip(term, basis))


def all_settings(n: int) -> list[str]:
    return ["".join(chars) for chars in itertools.product("XYZ", repeat=n)]


def make_cover(terms: list[str], settings: list[str]) -> csr_matrix:
    rows, cols = [], []
    for i, term in enumerate(terms):
        for j, basis in enumerate(settings):
            if covers(term, basis):
                rows.append(i)
                cols.append(j)
    return csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(len(terms), len(settings)))


def verify_lower_weights(terms: list[str], settings: list[str], certificate: dict) -> Fraction:
    weights = {item["word"]: Fraction(item["weight"]) for item in certificate["positive_term_weights"]}
    if not set(weights).issubset(terms):
        raise ValueError("LP dual references an unknown Pauli word")
    loads = [sum((weights.get(t, Fraction(0)) for t in terms if covers(t, basis)), Fraction(0)) for basis in settings]
    if max(loads) > 1:
        raise ValueError(f"LP dual infeasible: maximum setting load={max(loads)}")
    total = sum(weights.values(), Fraction(0))
    if str(total.numerator) + "/" + str(total.denominator) != certificate["dual_value"]:
        raise ValueError("LP dual value does not match listed weights")
    lower = math.ceil(total)
    if lower != certificate["integer_lower_bound"]:
        raise ValueError("LP dual ceiling mismatch")
    return total


def verify_clique(terms: list[str], certificate: dict) -> None:
    clique = certificate["term_list"]
    if len(clique) != certificate["maximum_pairwise_incompatible_term_count"]:
        raise ValueError("Clique cardinality mismatch")
    if not set(clique).issubset(terms):
        raise ValueError("Conflict clique contains an unknown word")
    for a, b in itertools.combinations(clique, 2):
        if all(x == "I" or y == "I" or x == y for x, y in zip(a, b)):
            raise ValueError(f"Conflict clique contains compatible pair {a}, {b}")


def verify_integer_lower(terms: list[str], settings: list[str], minimum: int) -> tuple[int, float]:
    cover = make_cover(terms, settings)
    nterms, nsettings = cover.shape
    result = milp(
        c=np.zeros(nsettings),
        integrality=np.ones(nsettings, dtype=np.uint8),
        bounds=Bounds(np.zeros(nsettings), np.ones(nsettings)),
        constraints=[
            LinearConstraint(cover, np.ones(nterms), np.full(nterms, np.inf)),
            LinearConstraint(np.ones((1, nsettings)), -np.inf, np.array([minimum - 1])),
        ],
        options={"mip_rel_gap": 0.0, "time_limit": 120},
    )
    if result.status != 2:
        raise ValueError(f"Could not prove infeasible with {minimum - 1} settings: {result.message}")
    return int(result.status), float(-result.mip_dual_bound if result.mip_dual_bound else 0.0)


def main() -> None:
    data = json.loads(DATA.read_text(encoding="utf-8"))
    expected = {"LiH": (4, 99, 25), "BeH2": (6, 164, 44)}
    for name, (n, nterms_expected, published_expected) in expected.items():
        row = data["benchmarks"][name]
        terms = row["terms"]
        words = [entry["word"] for entry in terms]
        if len(words) != nterms_expected or len(set(words)) != nterms_expected:
            raise ValueError(f"{name}: term count/uniqueness check failed")
        if row["term_count"] != nterms_expected or row["candidate_local_basis_count"] != 3**n:
            raise ValueError(f"{name}: metadata count mismatch")

        published = row["published_basis_signatures"]
        if len(published) != published_expected or row["published_TPB_setting_count"] != published_expected:
            raise ValueError(f"{name}: published basis count mismatch")
        published_terms = []
        for group in published:
            basis = group["basis"]
            group_terms = group["terms"]
            if any(not covers(term, basis) for term in group_terms):
                raise ValueError(f"{name}: published TPB group {basis} fails coverage")
            published_terms.extend(group_terms)
        if sorted(published_terms) != sorted(words):
            raise ValueError(f"{name}: published TPB groups do not exactly partition the terms")

        selected = row["selected_settings"]
        if len(selected) != row["optimum_settings"]:
            raise ValueError(f"{name}: selected basis count mismatch")
        if any(len(basis) != n or set(basis) - set("XYZ") for basis in selected):
            raise ValueError(f"{name}: malformed selected setting")
        if any(not any(covers(term, basis) for basis in selected) for term in words):
            raise ValueError(f"{name}: selected settings leave a Pauli word uncovered")

        lp_value = verify_lower_weights(words, all_settings(n), row["lp_dual_lower_certificate"])
        verify_clique(words, row["conflict_clique_lower_certificate"])
        if row["solver_mip_gap"] != 0 or row["solver_dual_bound"] != row["optimum_settings"]:
            raise ValueError(f"{name}: optimization did not report a closed MIP bound")
        status, _ = verify_integer_lower(words, all_settings(n), row["optimum_settings"])
        print(
            f"{name}: {nterms_expected} terms; published {published_expected} TPB settings; "
            f"verified minimum {row['optimum_settings']}; LP lower {lp_value}; "
            f"integer infeasibility at {row['optimum_settings'] - 1} settings (status {status})"
        )


if __name__ == "__main__":
    main()

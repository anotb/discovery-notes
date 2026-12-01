"""Verify both ends of the five QWC setting-count bounds with Python 3.10+."""
import hashlib
import json
import re
from collections import Counter
from fractions import Fraction
from pathlib import Path


HERE = Path(__file__).resolve().parent
CASES = ("JW", "BK", "BKT", "PC", "BKSF")


def read_words(raw):
    lines = raw.decode("ascii").splitlines()
    if lines[0].split() != ["H2", "2"]:
        raise ValueError("Unexpected molecule header.")
    rows = []
    largest = -1
    for line in lines[1:]:
        coefficient, *tokens = line.split()
        axes = {}
        for token in tokens:
            match = re.fullmatch(r"([IXYZ])(\d+)", token)
            if match is None:
                raise ValueError(f"Invalid operator {token}.")
            index = int(match[2])
            if index in axes:
                raise ValueError(f"Repeated operator site {index}.")
            axes[index] = match[1]
            largest = max(largest, index)
        rows.append((Fraction(coefficient), axes))
    width = largest + 1
    terms = Counter()
    for coefficient, axes in rows:
        word = "".join(axes.get(i, "I") for i in range(width))
        terms[word] += coefficient
    return {word for word, coefficient in terms.items() if coefficient and word != "I"*width}, width


def compatible(a, b):
    return all(x == y or x == "I" or y == "I" for x, y in zip(a, b, strict=True))


def members(mask):
    while mask:
        first = mask & -mask
        yield first.bit_length() - 1
        mask ^= first


def maximal_groups(neighbors):
    # Bron-Kerbosch with pivoting enumerates each inclusion-maximal clique.
    def visit(chosen, candidates, excluded):
        if not candidates:
            if not excluded:
                yield chosen
            return
        pivot = max(members(candidates | excluded),
                    key=lambda i: (neighbors[i] & candidates).bit_count())
        for vertex in members(candidates & ~neighbors[pivot]):
            bit = 1 << vertex
            yield from visit(chosen | bit, candidates & neighbors[vertex],
                             excluded & neighbors[vertex])
            candidates ^= bit
            excluded |= bit

    yield from visit(0, (1 << len(neighbors)) - 1, 0)


def check(case):
    proof = json.loads((HERE / "certificates" / (case + ".json")).read_bytes())
    filename = f"H2_6-31g_{case}_0.7_AS4.txt"
    if proof["source_file"] != filename:
        raise ValueError("Case and input filename must agree.")
    raw = (HERE / "inputs" / filename).read_bytes()
    if hashlib.sha256(raw).hexdigest() != proof["source_sha256"]:
        raise ValueError(f"Input hash mismatch for {case}.")
    terms, width = read_words(raw)
    settings = proof["settings"]
    if any(len(base) != width or set(base) - set("XYZ") for base in settings):
        raise ValueError("Invalid product basis.")
    for term in terms:
        if not any(compatible(term, base) for base in settings):
            raise ValueError(f"Term {term} has no covering setting.")
    weights = proof["term_weights"]
    if not weights or set(weights) - terms or any(type(w) is not int or w <= 0 for w in weights.values()):
        raise ValueError("The lower bound requires positive integer weights on source terms.")
    words = list(weights)
    neighbors = [sum(1 << j for j, b in enumerate(words) if i != j and compatible(a, b))
                 for i, a in enumerate(words)]
    capacity = 0
    for group in maximal_groups(neighbors):
        capacity = max(capacity, sum(weights[words[i]] for i in members(group)))
    total = sum(weights.values())
    lower = (total + capacity - 1) // capacity
    if lower != len(settings) or lower != proof["optimum"]:
        raise ValueError(f"Lower {lower} and upper {len(settings)} fail to certify the claimed optimum.")
    print(f"{case}: {width} qubits, {len(terms)} nonidentity terms, {len(settings)} settings; "
          f"lower = ceil({total}/{capacity}) = {lower}.")


if __name__ == "__main__":
    for name in CASES:
        check(name)

"""Check both complete schedules and their capacity-one or capacity-two duals."""

import argparse
import hashlib
import json
from decimal import Decimal
from pathlib import Path


DIRECTORY = Path(__file__).resolve().parent
SOURCES = {
    "NH3JW": "db91f43b7d9c95c7ea607e3cbd8eca9984e4ccd1afff3d093e27c66534ca5867",
    "HClJW": "4838fec26d461f8fb082d4b031480f6ac65c84d75c88799cb8b46061cfb26b2c",
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_terms(path, digest):
    raw = path.read_bytes()
    require(hashlib.sha256(raw).hexdigest() == digest, "Original source SHA-256 mismatch")
    fields = raw.decode("ascii").split()
    require(fields and len(fields) % 2 == 0, "Incomplete input")
    n = len(fields[0])
    seen = set()
    terms = set()
    for word, value in zip(fields[::2], fields[1::2]):
        coefficient = Decimal(value)
        require(len(word) == n and set(word) <= set("IXYZ"), "Invalid Pauli word")
        require(word not in seen and coefficient.is_finite(), "Invalid or repeated term")
        seen.add(word)
        if coefficient and word != "I" * n:
            terms.add(word)
    return n, terms


def check_schedule(n, terms, bases):
    require(len(bases) == len(set(bases)), "Repeated setting")
    for basis in bases:
        require(len(basis) == n and set(basis) <= set("XYZ"), "Invalid setting")
    # axis[j][a] marks every setting that selects axis a at position j.
    axis = [{a: 0 for a in "XYZ"} for _ in range(n)]
    for i, basis in enumerate(bases):
        for j, a in enumerate(basis):
            axis[j][a] |= 1 << i
    for word in terms:
        candidates = (1 << len(bases)) - 1
        for j, a in enumerate(word):
            if a != "I":
                candidates &= axis[j][a]
        require(candidates, f"Uncovered term {word}")


def check_dual(terms, weights, cap):
    require(cap in (1, 2) and type(cap) is int, "Expected a capacity-one or capacity-two dual")
    require(set(weights) <= terms and weights, "Invalid weighted support")
    for weight in weights.values():
        require(type(weight) is int and 1 <= weight <= cap, "Invalid integer weight")
    rows = []
    # adjacency[i] contains earlier compatible words. A forbidden set of
    # positive integer weights has either an overweight pair or a triangle,
    # since the allowed capacity here is at most two.
    adjacency = []
    for word, weight in weights.items():
        x, y, z = (
            sum(1 << j for j, letter in enumerate(word) if letter == a)
            for a in "XYZ"
        )
        earlier = 0
        for k, (u, v, w, other_weight) in enumerate(rows):
            if x & (v | w) or y & (u | w) or z & (u | v):
                continue
            require(weight + other_weight <= cap, "Overweight compatible pair")
            require(not (earlier & adjacency[k]), "Three mutually compatible weighted words")
            earlier |= 1 << k
        rows.append((x, y, z, weight))
        adjacency.append(earlier)
    return (sum(weights.values()) + cap - 1) // cap


def verify(name):
    witness = json.loads((DIRECTORY / "certificates" / f"{name}.json").read_text())
    path = DIRECTORY / "inputs" / f"{name}.txt"
    require(witness["source"] == path.name and witness["source_sha256"] == SOURCES[name],
            "Certificate identifies a different source")
    n, terms = read_terms(path, SOURCES[name])
    require(witness["num_terms"] == len(terms), "Term count mismatch")
    bases = witness["bases"]
    check_schedule(n, terms, bases)
    lower = check_dual(terms, witness["weights"], witness["dual_cap"])
    require((lower, len(bases)) == (witness["lower"], witness["upper"]), "Claim mismatch")
    print(f"{name}: {len(terms)} nonidentity words; {lower} <= minimum settings <= {len(bases)}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("molecule", nargs="?", choices=tuple(SOURCES))
    selected = parser.parse_args().molecule
    for name in [selected] if selected else SOURCES:
        verify(name)

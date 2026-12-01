"""Verify the PennyLane setting minima with exact finite certificates."""
from array import array
import hashlib
import itertools
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def require(ok, message):
    if not ok:
        raise ValueError(message)


def unique_keys(pairs):
    result = {}
    for k, v in pairs:
        require(k not in result, f"duplicate key {k}")
        result[k] = v
    return result


def compatible(word, basis):
    return all(v == "I" or v == b for v, b in zip(word, basis))


def max_weight(weights, n):
    # Complete settings have ternary indices, with X=0, Y=1, Z=2.
    scores = array("I", [0]) * 3**n
    require(sum(weights.values()) < 2 ** (8 * scores.itemsize), "weights exceed accumulator width")
    for word, weight in weights.items():
        indices = [sum("XYZ".index(c) * (3**i) for i, c in enumerate(word) if c != "I")]
        for i, c in enumerate(word):
            if c == "I":
                stride = 3**i
                indices = [v + t * stride for v in indices for t in range(3)]
        for index in indices:
            scores[index] += weight
    return max(scores)


def component_pair_bound(vertices, neighbors):
    pending = set(vertices)
    pairs = 0
    while pending:
        stack = [pending.pop()]
        size = 0
        while stack:
            i = stack.pop()
            size += 1
            others = pending & neighbors[i]
            pending.difference_update(others)
            stack.extend(others)
        pairs += size // 2
    return pairs


def borane_lower(source_words, cert):
    isolated, core = cert["isolated"], cert["core"]
    witness = isolated + core
    require(len(witness) == len(set(witness)) and set(witness) <= set(source_words),
            "repeated or missing witness word")
    encoding = [(sum(1 << i for i, c in enumerate(w) if c in "XY"),
                 sum(1 << i for i, c in enumerate(w) if c in "YZ")) for w in witness]
    neighbors = [set() for _ in core]
    # Qubit-wise compatibility is equality of the two bitwise cross-products.
    for a, b in itertools.combinations(range(len(witness)), 2):
        x, z = encoding[a]
        X, Z = encoding[b]
        if (x & Z) == (z & X):
            require(a >= len(isolated), "isolated word has a compatible partner")
            i, j = a - len(isolated), b - len(isolated)
            neighbors[i].add(j)
            neighbors[j].add(i)
    triples = [(i, j, k) for i in range(len(core)) for j in neighbors[i] if j > i
               for k in neighbors[i] & neighbors[j] if k > j]
    require(all(not (neighbors[i] & neighbors[j] & neighbors[k]) for i, j, k in triples),
            "four core terms share a setting")
    # Isolated witnesses have weight 3. Check every possible residual group.
    weights = cert["core_weights"]
    require(len(weights) == len(core) and all(type(v) is int and 1 <= v <= 3 for v in weights),
            "invalid core weights")
    require(all(weights[i] + weights[j] <= 3 for i, ns in enumerate(neighbors) for j in ns),
            "compatible pair exceeds the dual cap")
    require(all(sum(weights[i] for i in t) <= 3 for t in triples), "triple exceeds the dual cap")
    fractional = cert["fractional_thirds"]
    n = len(source_words[0])
    require(all(len(b) == n and set(b) <= set("XYZ") and type(v) is int and 1 <= v <= 3
                for b, v in fractional.items()), "invalid fractional setting")
    for w in source_words:
        total = 0
        for b, v in fractional.items():
            if compatible(w, b):
                total += v
                if total >= 3:
                    break
        require(total >= 3, "fractional cover misses a term")
    mass = sum(fractional.values())
    require(mass == 3 * len(isolated) + sum(weights), "fractional upper and lower bounds disagree")
    separator = set(cert["separator"])
    vertices = set(range(len(core)))
    require(len(separator) == len(cert["separator"]) and separator <= vertices, "invalid separator")
    core_lower = len(core)
    cases = 0
    for size in range(len(triples) + 1):
        for chosen in itertools.combinations(triples, size):
            used = {i for triple in chosen for i in triple}
            if len(used) != 3 * size:
                continue
            remaining = vertices - used
            available_separator = remaining & separator
            # A disjoint pair either touches the separator or lies within a remaining component.
            max_pairs = len(available_separator) + component_pair_bound(remaining - separator, neighbors)
            core_lower = min(core_lower, size + len(remaining) - max_pairs)
            cases += 1
    return len(isolated) + core_lower, (len(isolated), len(core), len(triples), cases, core_lower, mass)


def check(name, source):
    raw = (ROOT / "inputs" / (name + ".txt")).read_text(encoding="ascii").splitlines()
    pinned = hashlib.sha256(("\n".join(raw) + "\n").encode("ascii")).hexdigest()
    require(pinned == source["support_sha256"], "support checksum differs")
    n = source["qubits"]
    require(all(len(w) == n and set(w) <= set("IXYZ") for w in raw), "malformed support")
    require(len(set(raw)) == len(raw) and "I" * n in raw, "duplicate word or missing identity")
    with (ROOT / "certificates" / (name + ".json")).open() as f:
        cert = json.load(f, object_pairs_hook=unique_keys)
    bases = cert["bases"]
    require(len(bases) == len(set(bases)), "duplicate setting")
    require(all(len(b) == n and set(b) <= set("XYZ") for b in bases), "malformed setting")
    require(all(any(compatible(w, b) for b in bases) for w in raw), "uncovered source term")
    if "core" in cert:
        lower, (isolated, core, triples, cases, core_lower, mass) = borane_lower(raw, cert)
        require(lower == len(bases), "bounds disagree")
        print(f"{name}: {len(raw)-1} nonidentity terms, {isolated} isolated plus {core} core terms, "
              f"{triples} triples, {cases} disjoint triple choices, optimum {isolated}+{core_lower}={lower}, "
              f"fractional optimum {mass}/3")
        return
    weights = cert["weights"]
    require(weights and set(weights) <= set(raw) - {"I" * n}, "weight on missing or constant term")
    require(all(type(v) is int and v > 0 for v in weights.values()), "invalid weight")
    maximum = max_weight(weights, n)
    total = sum(weights.values())
    floor = (total + maximum - 1) // maximum
    require(maximum == cert["cap"] and floor == len(bases), "bounds disagree")
    print(f"{name}: {len(raw)-1} nonidentity terms, {3**n:,} settings scored, "
          f"weight {total}, maximum {maximum}, optimum {floor}")


if __name__ == "__main__":
    for name, source in json.loads((ROOT / "sources.json").read_text()).items():
        check(name, source)

"""Verify all eight Walsh outputs, addition counts and logic depths over integer coefficients."""

import re
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parent
EXPECTED = [
    tuple((-1) ** ((i & j).bit_count() % 2) for i in range(8))
    for j in range(8)
]


def check(source, label, expected_count, expected_depth):
    vectors = {f"x{i}": tuple(int(i == j) for j in range(8)) for i in range(8)}
    depths = dict.fromkeys(vectors, 0)
    additions = 0
    for name, terms in source:
        assert name not in vectors and 1 <= len(terms) <= 2
        assert all(n in vectors and abs(weight) in (Fraction(1, 2), 1, 2, 4) for weight, n in terms)
        vectors[name] = tuple(
            sum(weight * vectors[n][i] for weight, n in terms) for i in range(8)
        )
        depths[name] = max(depths[n] for _, n in terms) + (len(terms) == 2)
        additions += len(terms) == 2
    ys = [f"y{j}" for j in range(8)]
    assert [vectors[y] for y in ys] == EXPECTED
    depth = max(depths[y] for y in ys)
    assert (additions, depth) == (expected_count, expected_depth)
    print(f"{label}: 64/64 exact coefficients, {additions} adders, depth {depth}")


def from_text(path):
    for line in path.read_text().splitlines():
        line = line.split("#")[0].strip()
        if not line:
            continue
        name, expression = [s.strip() for s in line.split("=")]
        flat = expression.replace(" ", "")
        tokens = list(re.finditer(r"([+-]?)(?:(\d+(?:/\d+)?)\*)?([A-Za-z]+\d*)", flat))
        assert "".join(t.group(0) for t in tokens) == flat
        yield name, [(Fraction(t[2] or 1) * (-1 if t[1] == "-" else 1), t[3]) for t in tokens]


def from_verilog(path):
    text = path.read_text()
    for i in range(8):
        assert f"in{i} <= din[{i}*8+:8]" in text
        assert f"x{i} = {{{{3{{in{i}[7]}}}},in{i}}}" in text
        assert f"dout[{i}*11+:11] <= y{i}" in text
    for name, expr in re.findall(r"wire signed \[10:0\] (\w+) = (.+?);", text):
        if name.startswith("x"):
            continue
        terms = re.findall(r"\((-?\d+) \* (\w+)\)", expr)
        assert " + ".join(f"({c} * {v})" for c, v in terms) == expr
        yield name, [(int(c), v) for c, v in terms]


if __name__ == "__main__":
    cases = [
        ("reference/h8-19-depth6.txt", "baseline19", 19, 6),
        ("h8-21-depth5.txt", "alternative21", 21, 5),
        ("reference/h8-22-depth4.txt", "baseline22", 22, 4),
        ("reference/h8-ar22-retimed.txt", "almanrao22", 22, 6),
    ]
    for path, name, count, depth in cases:
        check(from_text(ROOT / path), path, count, depth)
        check(from_verilog(ROOT / "hardware" / (name + ".v")), name + ".v", count, depth)
    check(from_text(ROOT / "reference/h8-ar22.txt"), "original Alman–Rao codelet without retiming", 22, 6)

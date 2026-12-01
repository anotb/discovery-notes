"""Verify the central order statistic(s) of a comparator network."""
import argparse
from functools import lru_cache
import json
from pathlib import Path
from time import perf_counter


class Diagram:
    """Reduced ordered decision diagrams. Bit 0 of an edge complements its value."""

    def __init__(self, n):
        self.nodes = [(n, 0, 0)]  # terminal false/true edges are 0/1
        self.unique = {}

    def node(self, var, low, high):
        if low == high:
            return low
        flip = low & 1
        key = (var, low ^ flip, high ^ flip)
        edge = self.unique.get(key)
        if edge is None:
            edge = 2 * len(self.nodes)
            self.unique[key] = edge
            self.nodes.append(key)
        return edge ^ flip

    def conjunction(self, a, b):
        @lru_cache(maxsize=None)
        def visit(x, y):
            if x > y:
                return visit(y, x)
            if x == 0 or x == (y ^ 1):
                return 0
            if x == 1 or x == y:
                return y
            vx, lx, hx = self.nodes[x >> 1]
            vy, ly, hy = self.nodes[y >> 1]
            top = min(vx, vy)
            low_x, high_x = (lx ^ (x & 1), hx ^ (x & 1)) if vx == top else (x, x)
            low_y, high_y = (ly ^ (y & 1), hy ^ (y & 1)) if vy == top else (y, y)
            return self.node(top, visit(low_x, low_y), visit(high_x, high_y))

        result = visit(a, b)
        visit.cache_clear()
        return result

    def disjunction(self, a, b):
        return self.conjunction(a ^ 1, b ^ 1) ^ 1

    def satisfying_mask(self, edge):
        if edge == 0:
            raise ValueError("empty set of counterexamples")
        mask = 0
        while edge > 1:
            var, low, high = self.nodes[edge >> 1]
            phase = edge & 1
            if low ^ phase:
                edge = low ^ phase
            else:
                edge = high ^ phase
                mask |= 1 << var
        return mask


class WrongMedian(ValueError):
    def __init__(self, mask):
        self.mask = mask
        super().__init__(f"wrong median output on binary input {mask:#x} (wire 0 is the low bit)")


def verify(n, gates, outputs=None):
    if type(n) is not int or n <= 0:
        raise ValueError("expected a positive wire count")

    def valid_wire(v):
        return type(v) is int and 0 <= v < n

    half = n // 2
    if outputs is None:
        outputs = [half] if n % 2 else [half - 1, half]
    output_count = 1 if n % 2 else 2
    if len(outputs) != output_count or not all(map(valid_wire, outputs)) or len(set(outputs)) != output_count:
        raise ValueError(f"expected {output_count} distinct output wire(s)")
    diagram = Diagram(n)
    wires = [diagram.node(i, 0, 1) for i in range(n)]
    finish = [0] * n
    for a, b in gates:
        if not valid_wire(a) or not valid_wire(b) or a == b:
            raise ValueError(f"invalid comparator {(a, b)}")
        x, y = wires[a], wires[b]
        wires[a] = diagram.conjunction(x, y)
        wires[b] = diagram.disjunction(x, y)
        finish[a] = finish[b] = 1 + max(finish[a], finish[b])

    # counts[j] means at least j ones among the input variables seen so far.
    counts = [1] + [0] * (half + 1)
    for i in reversed(range(n)):
        counts = [1] + [diagram.node(i, counts[j], counts[j - 1]) for j in range(1, half + 2)]
    if n % 2:
        checks = [(wires[outputs[0]], counts[half + 1])]
    else:
        a, b = (wires[v] for v in outputs)
        checks = [(diagram.conjunction(a, b), counts[half + 1]),
                  (diagram.disjunction(a, b), counts[half])]
    for actual, expected in checks:
        if actual != expected:
            difference = diagram.disjunction(diagram.conjunction(actual, expected ^ 1),
                                             diagram.conjunction(actual ^ 1, expected))
            raise WrongMedian(diagram.satisfying_mask(difference))
    return len(gates), max(finish), len(diagram.nodes) - 1


def controls():
    odd = [(0, 1), (1, 2), (0, 1)]
    if verify(3, odd)[:2] != (3, 3):
        raise RuntimeError("three-wire median control failed")
    try:
        verify(3, odd[:2])
    except WrongMedian as err:
        bits = [(err.mask >> i) & 1 for i in range(3)]
        a, b, c = bits
        if min(max(a, b), c) == sorted(bits)[1]:
            raise RuntimeError("invalid odd counterexample") from err
    else:
        raise RuntimeError("accepted the broken three-wire median")
    gates = [(0, 1), (2, 3), (0, 2), (1, 3)]
    if verify(4, gates, [1, 2])[:2] != (4, 2):
        raise RuntimeError("four-wire control failed")
    broken = gates[:2] + gates[3:]
    try:
        verify(4, broken, [1, 2])
    except WrongMedian as err:
        bits = [(err.mask >> i) & 1 for i in range(4)]
        wires = bits.copy()
        for a, b in broken:
            wires[a], wires[b] = min(wires[a], wires[b]), max(wires[a], wires[b])
        if sorted(wires[1:3]) != sorted(bits)[1:3]:
            return
        raise RuntimeError("invalid counterexample") from err
    raise RuntimeError("accepted the broken four-wire control")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("files", nargs="*", type=Path, help="network JSON (default: all published circuits)")
    base = Path(__file__).resolve().parents[1]
    files = parser.parse_args().files or sorted(p for d in ("networks", "odd", "image-filter")
                                                for p in (base / d).glob("*.json"))
    if not files:
        parser.error("no network files")
    controls()
    for file in files:
        data = json.loads(file.read_bytes())
        start = perf_counter()
        size, depth, nodes = verify(data["N"], data["nw"], data.get("outputs"))
        if (size, depth) != (data["L"], data["D"]):
            raise ValueError(f"{file.name}: gate list gives size {size}, depth {depth}")
        print(f"PASS {file.name}  size {size}  depth {depth}  nodes {nodes:,}  {perf_counter()-start:.2f}s")


if __name__ == "__main__":
    main()

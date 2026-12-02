"""Exhibit data-site permutations taking every distance-12 cover to IBM's code."""

from collections import Counter
from pathlib import Path
import json

from covers import bicycle, voltage_system, matrices
from enumerate_lifts import A, B, graph, support

HERE = Path(__file__).resolve().parent


def permute(row, p):
    return sum(1 << p[q] for q in support(row))


def main():
    classes = json.loads((HERE / "classes.json").read_text())
    results = json.loads((HERE / "distances.json").read_text())
    max_masks = [
        i
        for m, cls in classes.items()
        if min(len(results[m + "-" + s][-1]["witness"]) for s in "XZ") == 12
        for i in cls["covers"]
    ]
    X, Z = bicycle(6, 6, A, B)
    edges, basis, _ = voltage_system(X, Z, 72)
    XG, ZG = bicycle(12, 6, A, B)
    gx, gz = [[sum(1 << v for v in row) for row in H] for H in (XG, ZG)]
    g = graph(gx, gz, 144)
    color = [0] * 144 + [1] * 72 + [2] * 72
    maps = {}
    for index in max_masks:
        voltage = 0
        for j in support(index):
            voltage ^= basis[j]
        x, z = matrices(X, Z, 72, edges, voltage)
        ok, p, _ = graph(x, z, 144).isomorphic_bliss(
            g, color1=color, color2=color, return_mapping_12=True
        )
        assert ok
        perm = p[:144]
        assert sorted(perm) == list(range(144))
        for h, target in ((x, gx), (z, gz)):
            assert Counter(permute(row, perm) for row in h) == Counter(target)
        maps[index] = perm
    assert len(maps) == 6
    (HERE / "gross-maps.json").write_text(json.dumps(maps, separators=(",", ":")))
    print("Explicit Gross permutations checked for covers", sorted(maps))


if __name__ == "__main__":
    main()

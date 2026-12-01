# /// script
# requires-python = ">=3.12,<3.13"
# dependencies = ["numpy==2.5.5", "scipy==1.18.1", "python-flint==0.9.0", "numba==0.68.1", "llvmlite==0.50.0"]
# ///
"""Independent exact checks on the 49-link corner-connectivity measurement."""

import argparse
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
import json
import re
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PACKAGE = HERE.parents[1]
sys.path.insert(0, str(PACKAGE / "connectivity"))
from transfer import automaton, edges_of


def pinned_json(path, digest):
    data = path.read_bytes()
    if sha256(data).hexdigest() != digest:
        raise ValueError(f"Input digest changed: {path.name}")
    return json.loads(data)


def residual_diagram(edges, source, target):
    """Branch on edge deletion/contraction and identify equivalent graph minors."""
    def relabel(remaining, s, t):
        names = {s: 0, t: 1}
        return tuple((names.setdefault(a, len(names)), names.setdefault(b, len(names)))
                     for a, b in remaining)

    nodes = [[] for _ in edges]
    indices = [{} for _ in edges]

    def node(i, off, on):
        if off == on == -1:
            return -1
        pair = off, on
        if pair not in indices[i]:
            indices[i][pair] = len(nodes[i])
            nodes[i].append(pair)
        return indices[i][pair]

    @lru_cache(None)
    def always_accept(i):
        if i == len(edges):
            return 0
        child = always_accept(i + 1)
        return node(i, child, child)

    @lru_cache(None)
    def expand(remaining):
        if not remaining:
            return -1
        i = len(edges) - len(remaining)
        (a, b), suffix = remaining[0], remaining[1:]
        off = expand(relabel(suffix, 0, 1))
        if a == b:
            on = off
        elif {a, b} == {0, 1}:
            on = always_accept(i + 1)
        else:
            def merge(v):
                return b if v == a else v
            contracted = [(merge(x), merge(y)) for x, y in suffix]
            on = expand(relabel(contracted, merge(0), merge(1)))
        return node(i, off, on)

    root = expand(relabel(edges, source, target))
    return nodes, root, expand.cache_info().currsize


def equivalent(reference, production):
    ref, root, _ = reference
    prod, other, *_ = production
    reached = {(root, other)}
    inspected = 0
    for a, b in zip(ref, prod, strict=True):
        inspected += len(reached)
        after = set()
        for u, v in reached:
            if u == -1 or v == -1:
                assert u == v
                after.add((-1, -1))
            else:
                after.update(zip(a[u], b[v], strict=True))
        reached = after
    assert reached == {(-1, -1), (0, 0)}
    return inspected


def integer_mass(reference, weights):
    nodes, root, _ = reference
    counts = [1]
    for layer, (off, on) in zip(reversed(nodes), reversed(weights), strict=True):
        counts = [(off * counts[a] if a >= 0 else 0) + (on * counts[b] if b >= 0 else 0)
                  for a, b in layer]
    return counts[root]


def dense_case():
    """Enumerate a small entangled state with integer complex coefficients."""
    edges = [(0,1),(0,3),(3,4),(1,4),(1,2),(4,5),(2,5)]
    dims = [1,2,3,3,2,3,2,1]
    rng = np.random.default_rng(54917)
    raw = [rng.integers(-4, 5, (a, 2, b, 2)) for a,b in zip(dims,dims[1:])]
    mass = 0
    for bits in range(1 << len(edges)):
        adj = {i: [] for i in range(6)}
        for k, (u, v) in enumerate(edges):
            if (bits >> k) & 1:
                adj[u].append(v)
                adj[v].append(u)
        seen = {0}
        work = [0]
        while work:
            for v in adj[work.pop()]:
                if v not in seen:
                    seen.add(v)
                    work.append(v)
        if 5 not in seen:
            continue
        vec = [(1, 0)]
        for k, site in enumerate(raw):
            selected = site[:, (bits >> k) & 1]
            after = []
            for column in selected.transpose(1,0,2):
                re = im = 0
                for (a, b), (c, d) in zip(vec, column, strict=True):
                    re += a * int(c) - b * int(d)
                    im += b * int(c) + a * int(d)
                after.append((re, im))
            vec = after
        ((real, imag),) = vec
        mass += real*real + imag*imag
    exact = Fraction(mass, 8**(2*len(edges)))
    sites = [(r[...,0] + 1j*r[...,1]) / 8 for r in raw]
    return exact, sites, automaton(edges,0,5)


def load_kernel(folder):
    if not (folder / "compare.py").is_file():
        raise SystemExit(f"The optional contraction verifier is unavailable at {folder}")
    sys.path.insert(0, str(folder))
    from compare import State, arb, ctx, event
    from flint import fmpq
    ctx.prec = 256

    def enclose(sites, diagram, exact, centre):
        st = State([0]*len(sites), max(a.shape[-1] for a in sites), 0.0)
        st.a = sites
        st.center = centre
        p = event(st, diagram)
        assert p.contains(arb(fmpq(exact.numerator, exact.denominator)))
        return float(p.rad())
    return enclose


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--kernel", action="store_true", help="Also check the adjacent certified graph contraction.")
    parser.add_argument("--kernel-dir", type=Path, help=argparse.SUPPRESS)
    args = parser.parse_args()
    assert __debug__, "Run with assertions enabled"
    cfg = pinned_json(PACKAGE/"inputs/lgt49-t4-cap33.json", "0527cb5090dd5420a6169f0fc7b34394f0aac0c7aac686534ba9847ad7538541")
    order = pinned_json(PACKAGE/"order-none.json", "4c3b2ec6630e4616a9691bdbc63b3412be63d3d29e917c35cdd0057348b59e9b")
    labels = [cfg["qubit_links"][q] for q in order]
    grid = []
    for label in labels:
        direction, x, y = re.fullmatch(r"([hv])\((\d+),(\d+)\)", label).groups()
        u = 6*int(y) + int(x)
        grid.append((u, u+(6 if direction=="v" else 1)))
    sites = [6*y+x for x,y in cfg["static_charges"]]
    real_edges = edges_of(labels)
    assert [(6*y+x,6*v+u) for (x,y),(u,v) in real_edges] == grid
    reference = residual_diagram(grid, *sites)
    production = automaton(real_edges, *map(tuple,cfg["static_charges"]))
    inspected = equivalent(reference, production)
    count = integer_mass(reference, [(1,1)]*len(grid))
    fair = Fraction(count, 2**len(grid))
    assert count == 74568672196498
    dense, dense_sites, dense_bdd = dense_case()
    ans = {"links":len(grid), "assignments":2**len(grid), "residual_graph_states":reference[2],
           "reachable_node_pairs_checked":inspected, "connected_words":count,
           "fair_probability":str(fair), "seven_link_dense_mass":str(dense)}
    if args.kernel or args.kernel_dir:
        enclose = load_kernel((args.kernel_dir or HERE.parent/"graph-certified").resolve())
        qubit = np.array([[[(1+1j)/2],[(1-1j)/2]]])
        ans["fair_kernel_radius"] = enclose([qubit.copy() for _ in grid],production,fair,37)
        ans["dense_kernel_radius"] = enclose(dense_sites,dense_bdd,dense,2)
    print(json.dumps(ans, indent=2))


if __name__=="__main__":
    main()

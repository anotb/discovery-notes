# /// script
# requires-python = ">=3.12,<3.13"
# dependencies = ["numpy==2.5.5", "scipy==1.18.1", "python-flint==0.9.0", "numba==0.68.1", "llvmlite==0.50.0"]
# ///
"""Verify the connectivity diagram and its matrix contraction against integer arithmetic."""

from collections import Counter
from copy import deepcopy
import json
from random import Random

from compare import (
    BASE,
    State,
    arb,
    automaton,
    ball,
    ctx,
    edges_of,
    event,
    np,
    parse_rotations,
    set_star_coupling,
    wire_order,
)
from flint import acb_mat, fmpq


def is_connected(bits, edges, source, dest):
    graph = {}
    for i, (a, b) in enumerate(edges):
        if bits & (1 << i):
            graph.setdefault(a, []).append(b)
            graph.setdefault(b, []).append(a)
    seen = {source}
    queue = [source]
    for a in queue:
        for b in graph.get(a, []):
            if b not in seen:
                seen.add(b)
                queue.append(b)
    return dest in seen


def bdd_answer(bdd, bits):
    layers, node, *_ = bdd
    for i, layer in enumerate(layers):
        if node == -1:
            return False
        node = layer[node][(bits >> i) & 1]
    return node == 0


def grid(nx, ny):
    return [
        ((x, y), (x + dx, y + dy))
        for x in range(nx)
        for y in range(ny)
        for dx, dy in [(1, 0), (0, 1)]
        if x + dx < nx and y + dy < ny
    ]


def dense_weight(raw, scale, edges, source, dest):
    """Born mass of all accepted words; every multiplication below is on Python integers."""
    acc = 0
    for word in range(1 << len(edges)):
        if not is_connected(word, edges, source, dest):
            continue
        vec = [(1, 0)]
        for i, tb in enumerate(raw):
            bit = (word >> i) & 1
            nxt = []
            for col in range(tb.shape[2]):
                re = im = 0
                for row, (a, b) in enumerate(vec):
                    c, d = map(int, tb[row, bit, col])
                    re += a * c - b * d
                    im += a * d + b * c
                nxt.append((re, im))
            vec = nxt
        ((a, b),) = vec
        acc += a * a + b * b
    return fmpq(acc, scale ** (2 * len(edges)))


def check_gate_order(cfg, coupling):
    """Independently commute the supplied eight CNOT-sandwiched step words to layers."""
    terms = []
    start_shell = None
    cx = []
    after_matter = False
    for name, *args in cfg["trotter_step"]:
        if name == "cx":
            cx.append(tuple(args))
            continue
        if cx:
            if start_shell is None:
                start_shell = cx
            else:
                assert start_shell == cx
                start_shell = None
            cx = []
        if name == "rx":
            after_matter = True
        kind = "X" if name in ("rx", "xx") else "Z"
        mask = sum(1 << v for v in args[:-1])
        if start_shell:
            # Each CNOT acts on classical basis words by toggling target
            # if control is set. Conjugating an X flip pulls it back through
            # the inverse permutation. Conjugating Z evaluates its sign on
            # the images of the 49 basis vectors of the binary vector space.
            def classical(word, pairs):
                for u, v in pairs:
                    if (word >> u) & 1:
                        word ^= 1 << v
                return word

            if kind == "X":
                mask = classical(mask, reversed(start_shell))
            else:
                mask = sum(
                    1 << j
                    for j in range(49)
                    if (classical(1 << j, start_shell) & mask).bit_count() % 2
                )
        bucket = 1 if kind == "X" else (2 if after_matter else 0)
        terms.append((bucket, kind, mask, args[-1]))
    assert cx == start_shell
    word = [(2 * t + b, k, mask, v) for t in range(8) for b, k, mask, v in terms]
    # The stable sort to increasing bucket number introduces only commuting
    # inversions, so the ordered product of the exact unitaries is unchanged.
    for j, (b, k, mask, _) in enumerate(word):
        for b0, k0, mask0, _ in word[:j]:
            if b < b0 and k != k0:
                assert not ((mask & mask0).bit_count() % 2)
    parsed = {
        k: Counter((sum(1 << q for q in qs), v) for qs, v in ops)
        for k, ops in parse_rotations(cfg).items()
    }
    edges = edges_of(cfg["qubit_links"])
    vertices = set(v for edge in edges for v in edge)
    charges = set(map(tuple, cfg["static_charges"]))
    expected_stars = Counter(
        (
            sum(1 << i for i, edge in enumerate(edges) if v in edge),
            -coupling if v in charges else coupling,
        )
        for v in vertices
    )
    assert (
        Counter(
            {
                (mask, v): count
                for (mask, v), count in parsed["Z"].items()
                if mask.bit_count() > 1
            }
        )
        == expected_stars
    )
    for b in range(17):
        block = [(k, m, v) for j, k, m, v in word if j == b]
        kind = "X" if b % 2 else "Z"
        assert all(k == kind for k, _, _ in block)
        if 0 < b < 16:
            assert Counter((m, v) for _, m, v in block) == parsed[kind]
    print(
        f"J={coupling}: all 30 star supports/signs, raw CNOT action and noncommuting pairs agree."
    )


def check_full_ball(cfg, sites, diagram):
    """Contractions from opposite ends: backward complex balls against the fast forward bound."""
    state = State([q in cfg["string_qubits"] for q in sites], 6, 1e-13)
    x = [
        (tuple(sorted(sites.index(q) for q in qs)), v)
        for qs, v in parse_rotations(cfg)["X"]
    ]
    ball.apply(state, "X", sorted(x, key=lambda t: (len(t[0]) > 1, t[0])))
    leaves = [acb_mat([[1]])]
    for tensor, layer in zip(reversed(state.a), reversed(diagram[0])):
        a = [acb_mat(tensor[:, b, :].tolist()) for b in (0, 1)]
        h = [acb_mat(tensor[:, b, :].conj().T.tolist()) for b in (0, 1)]
        parents = []
        for pair in layer:
            val = acb_mat(tensor.shape[0], tensor.shape[0])
            for bit, dest in enumerate(pair):
                if dest >= 0:
                    val += a[bit] * leaves[dest] * h[bit]
            parents.append(val)
        leaves = parents
    direct = leaves[diagram[1]][0, 0]
    bounded = event(state, diagram)
    assert direct.imag.contains(0) and bounded.contains(direct.real)
    assert direct.real.rad() < arb("1e-40") and bounded.rad() < arb("1e-8")
    print(f"Full-grid backwards complex balls, cap 6 trial weight {direct.real}.")


def check():
    ctx.prec = 192
    rng = Random(20261201)
    total = 0
    for nx, ny in [(2, 3), (3, 3)]:
        edges = grid(nx, ny)
        for _ in range(3):
            rng.shuffle(edges)
            s, t = (0, 0), (nx - 1, ny - 1)
            bdd = automaton(edges, s, t)
            for word in range(1 << len(edges)):
                assert bdd_answer(bdd, word) == is_connected(word, edges, s, t)
                total += 1
    cfg = json.loads((BASE / "inputs/lgt49-t4-cap33.json").read_bytes())
    for coupling in (2, 4, 5):
        adjusted = deepcopy(cfg)
        set_star_coupling(adjusted, coupling)
        for a, b in zip(cfg["trotter_step"], adjusted["trotter_step"]):
            if a[0] in ("zz", "z1"):
                assert a[:-1] == b[:-1] and a[-1] * coupling == 2 * b[-1]
            else:
                assert a == b
        check_gate_order(adjusted, coupling)
    sites = wire_order(cfg["qubit_links"], "order-none")
    edges = edges_of([cfg["qubit_links"][q] for q in sites])
    s, t = map(tuple, cfg["static_charges"])
    diagram = automaton(edges, s, t)
    staircase = sum(1 << sites.index(q) for q in cfg["string_qubits"])
    assert is_connected(staircase, edges, s, t)
    cases = [0, 2**49 - 1, staircase, *[staircase & ~(1 << k) for k in range(49)]]
    cases += [rng.getrandbits(49) for _ in range(1024)]
    for word in cases:
        assert bdd_answer(diagram, word) == is_connected(word, edges, s, t)
    print(
        f"{total} exhaustive small-grid checks and {len(cases)} full-size bitstrings passed."
    )
    check_full_ball(cfg, sites, diagram)

    edges = grid(2, 3)
    gen = np.random.default_rng(20261201)
    dims = [1, 2, 3, 3, 3, 3, 2, 1]
    s, t = (0, 0), (1, 2)
    for c in (0, 3, 6):
        gen.shuffle(edges)
        state = State([False] * len(edges), 3, 0)
        state.center = c
        raw = [gen.integers(-9, 10, size=(a, 2, b, 2)) for a, b in zip(dims, dims[1:])]
        state.a = [(v[..., 0] + 1j * v[..., 1]) / 8 for v in raw]
        exact = dense_weight(raw, 8, edges, s, t)
        enclosed = event(state, automaton(edges, s, t))
        assert enclosed.contains(arb(exact))
        assert enclosed.rad() < arb(exact) * arb("1e-7")
        print(
            f"noncanonical center {c}, exact mass {exact}, verified radius {enclosed.rad()}"
        )
    print("Every dense-integer expectation is inside its roundoff enclosure.")


if __name__ == "__main__":
    assert __debug__
    check()

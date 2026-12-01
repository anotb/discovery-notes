"""Exact diagonal two-terminal connectivity projector for an open-boundary edge MPS."""

from functools import lru_cache

import numpy as np


def canonical(labels):
    names = {}
    return tuple(names.setdefault(x, len(names)) for x in labels)


def automaton(edges, source, target):
    """Construct a layer-wise reduced deterministic binary decision diagram."""
    if source == target:
        raise ValueError("the static charges must be distinct")
    vertices = sorted({v for e in edges for v in e} | {source, target})
    first = {
        v: next((i for i, e in enumerate(edges) if v in e), len(edges))
        for v in vertices
    }
    last = {
        v: max((i for i, e in enumerate(edges) if v in e), default=-1) for v in vertices
    }

    def live(cut):
        return [source, target] + [
            v
            for v in vertices
            if v not in (source, target) and first[v] < cut <= last[v]
        ]

    levels = [[(0, 1)]]
    children = []
    joined = (-1,)
    for i, (u, v) in enumerate(edges):
        before, after = live(i), live(i + 1)
        out = {}
        pairs = []
        for partition in levels[-1]:
            ids = []
            for bit in (0, 1):
                if partition == joined:
                    child = joined
                else:
                    groups = dict(zip(before, partition))
                    for j in (u, v):
                        if j not in groups:
                            groups[j] = max(groups.values()) + 1
                    if bit:
                        remove, keep = groups[v], groups[u]
                        groups = {
                            j: keep if label == remove else label
                            for j, label in groups.items()
                        }
                    child = (
                        joined
                        if groups[source] == groups[target]
                        else canonical(groups[x] for x in after)
                    )
                ids.append(out.setdefault(child, len(out)))
            pairs.append(ids)
        children.append(pairs)
        levels.append(list(out))
    # The terminal coefficient is one for a connected graph and zero otherwise.
    # At each depth two prefixes can share an environment iff every suffix has
    # the same decision. The constant-false suffix is represented by -1.
    previous = [0 if p == joined else -1 for p in levels[-1]]
    reduced = []
    for pairs in reversed(children):
        maps = {}
        indices = []
        for left, right in pairs:
            pair = (previous[left], previous[right])
            indices.append(-1 if pair == (-1, -1) else maps.setdefault(pair, len(maps)))
        reduced.append(list(maps))
        previous = indices
    return (
        reduced[::-1],
        previous[0],
        max(map(len, levels)),
        max(len(live(i)) for i in range(len(edges) + 1)),
    )


def probability(tensors, bdd):
    """Return the unnormalized Born weight for the event represented by the diagram.

    Tensor shapes are (left bond, occupied bit, right bond), in the same edge
    order as the graph supplied to automaton or shortest_automaton.
    """
    layers, root, _, _ = bdd
    if root == -1:
        return 0.0
    assert root == 0 and len(layers) == len(tensors)
    env = np.ones((1, 1, 1), dtype=complex)
    for i, (layer, tensor) in enumerate(zip(layers, tensors)):
        next_count = len(layers[i + 1]) if i + 1 < len(layers) else 1
        nxt = np.zeros((next_count, tensor.shape[2], tensor.shape[2]), dtype=complex)
        for bit in (0, 1):
            dests = np.array([row[bit] for row in layer])
            live = np.flatnonzero(dests >= 0)
            if not len(live):
                continue
            # Add incoming environments before applying A† E A. Each bit has
            # the same physical tensor for all transitions at this depth.
            buckets = {}
            for j in live:
                buckets.setdefault(dests[j], []).append(j)
            dest = list(buckets)
            a = np.ascontiguousarray(tensor[:, bit, :])
            # Bound temporary memory independently of the number of states.
            # In particular 90 dense matrices at a 384-dimensional bond
            # occupy over 200 MiB before a single multiplication temporary.
            batch = max(
                1, min(len(dest), 24 * 1024**2 // (16 * max(tensor.shape) ** 2))
            )
            for offset in range(0, len(dest), batch):
                group = dest[offset : offset + batch]
                left = np.zeros(
                    (len(group), tensor.shape[0], tensor.shape[0]), dtype=complex
                )
                for k, node in enumerate(group):
                    for parent in buckets[node]:
                        left[k] += env[parent]
                updated = a.conj().T @ (left @ a)
                for node, matrix in zip(group, updated):
                    nxt[node] += matrix
        env = nxt
    value = env.item()
    assert abs(value.imag) < 1e-9
    return value.real


def shortest_automaton(edges, source, target):
    """Reduced diagram for presence of at least one shortest path of the full lattice."""
    graph = {}
    for i, (u, v) in enumerate(edges):
        graph.setdefault(u, []).append((v, i))
        graph.setdefault(v, []).append((u, i))
    dist = {target: 0}
    queue = [target]
    for v in queue:
        for u, i in graph[v]:
            if u not in dist:
                dist[u] = dist[v] + 1
                queue.append(u)

    def paths(v):
        if v == target:
            yield 0
        else:
            for u, i in graph[v]:
                if dist[u] < dist[v]:
                    for suffix in paths(u):
                        yield (1 << i) | suffix

    path_masks = tuple(sorted(paths(source)))
    nodes = [{} for _ in edges]

    def minimal(masks):
        keep = []
        for mask in sorted(set(masks), key=lambda m: (m.bit_count(), m)):
            if not any(mask & x == x for x in keep):
                keep.append(mask)
        return tuple(keep)

    @lru_cache(None)
    def visit(i, masks):
        if not masks:
            return -1
        if i == len(edges):
            assert masks == (0,)
            return 0
        bit = 1 << i
        off = minimal(x for x in masks if not x & bit)
        on = minimal(x & ~bit for x in masks)
        pair = (visit(i + 1, off), visit(i + 1, on))
        return nodes[i].setdefault(pair, len(nodes[i]))

    root = visit(0, path_masks)
    return [list(n) for n in nodes], root, len(path_masks), max(map(len, nodes))


def edges_of(links):
    import re

    edges = []
    for link in links:
        direction, x, y = re.fullmatch(r"([hv])\((\d+),(\d+)\)", link).groups()
        x, y = int(x), int(y)
        edges.append(((x, y), (x + (direction == "h"), y + (direction == "v"))))
    return edges

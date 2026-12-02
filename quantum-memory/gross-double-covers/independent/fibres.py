"""Exact fibre test for a CSS two-sheet cover. No graph-bounded DFS is used."""

from collections import Counter
from pathlib import Path
import argparse
import json
from functools import reduce
from operator import xor

HERE = Path(__file__).resolve().parent
N = 72
MASK = (1 << N) - 1


def support(x):
    while x:
        v = x & -x
        yield v.bit_length() - 1
        x ^= v


def decompose(y, piv):
    v = 0
    # descending echelon substitution, including columns above a free pivot
    for k, (p, a) in piv:
        if y >> k & 1:
            y ^= p
            v ^= a
    return y, v


def system(pairs):
    rows = {}
    basis = []
    for v, a in pairs:
        while v:
            k = v.bit_length() - 1
            if k not in rows:
                rows[k] = (v, a)
                break
            p, b = rows[k]
            v ^= p
            a ^= b
        else:
            basis.append(a)
    return sorted(rows.items(), reverse=True), basis


def xor_cols(cols, v):
    return reduce(xor, (cols[i] for i in support(v)), 0)


def columns(rows):
    return [sum(((v >> j) & 1) << i for i, v in enumerate(rows)) for j in range(N)]


def allwords(filename):
    words = set()
    for l in filename.read_text().splitlines():
        base = list(map(int, l.split()))
        for a in range(6):
            for b in range(6):

                def shift(i):
                    return (i // 36) * 36 + ((i // 6 % 6 + a) % 6) * 6 + (i % 6 + b) % 6

                words.add(sum(1 << shift(i) for i in base))
    return sorted(words, key=lambda x: (x.bit_count(), x))


def invert(q):
    return (1 - q // 36) * 36 + (-((q % 36) // 6) % 6) * 6 + (-(q % 6) % 6)


def check_oracle(w, H, G, ceiling):
    assert w.bit_count() <= ceiling and all((w & h).bit_count() % 2 == 0 for h in H)
    assert decompose(w, system([(g, 0) for g in G])[0])[0] != 0


def run_sector(cover, key, words, caps):
    H = [int(r, 16) for r in cover[key]]
    G = [int(r, 16) for r in cover["z" if key == "x" else "x"]]
    assert len(H) == len(G) == 72
    lows = [h & MASK for h in H[::2]]
    highs = [h >> N for h in H[::2]]
    H0 = [a ^ b for a, b in zip(lows, highs)]
    assert all((a & b) == 0 for a, b in zip(lows, highs))
    assert all(
        (H[2 * j] >> N | (H[2 * j] & MASK) << N) == H[2 * j + 1] for j in range(36)
    )
    assert all((x & z).bit_count() % 2 == 0 for x in H for z in G)
    cols = columns(H0)
    tw = columns(lows)
    assert all(c.bit_count() == 3 for c in cols)
    assert all(sum((r >> q) & 1 for r in H) == 3 for q in range(2 * N))
    assert all(sum((r >> q) & 1 for r in G) == 3 for q in range(2 * N))
    stab, _ = system([(g, 0) for g in G])
    outcomes = []
    for bound in caps:
        tested = 0
        found = None
        # v=0 gives repeated base kernel words, so none below total wt 12.
        if bound >= 12:
            for v in words:
                if 2 * v.bit_count() > bound:
                    break
                w = v | (v << N)
                if decompose(w, stab)[0]:
                    found = w
                    break
        if bound == 12 and found is None:
            raise RuntimeError(
                "No transferred weight-12 upper witness; a full weight-12 enumeration is required."
            )
        if found is None:
            for v in words:
                weight = v.bit_count()
                if weight > bound:
                    break
                assert xor_cols(cols, v) == 0
                tested += 1
                basis, null = system([(cols[q], 1 << q) for q in support(v)])
                t = xor_cols(tw, v)
                outside = (bound - weight) // 2

                def append(corr, off):
                    combined, inside = decompose(t ^ corr, basis)
                    if combined:
                        return None
                    y = inside ^ off
                    w = (v ^ y) | (y << N)
                    if decompose(w, stab)[0]:
                        return w
                    for b in null:
                        candidate = w ^ b ^ (b << N)
                        if decompose(candidate, stab)[0]:
                            return candidate
                    return None

                found = append(0, 0)
                if found is not None:
                    break
                if outside:
                    allowed = list(support(v ^ MASK))
                    residual = [decompose(cols[j], basis)[0] for j in allowed]
                    need = decompose(t, basis)[0]
                    by = {}
                    for idx, j in enumerate(allowed):
                        if residual[idx] == need:
                            found = append(cols[j], 1 << j)
                            if found is not None:
                                break
                        if outside >= 2:
                            for earlier in by.get(residual[idx] ^ need, []):
                                found = append(
                                    cols[j] ^ cols[earlier], (1 << j) | (1 << earlier)
                                )
                                if found is not None:
                                    break
                            if found is not None:
                                break
                        by.setdefault(residual[idx], []).append(j)
                    if found is not None:
                        break
                    assert (
                        outside <= 2
                    )  # degree 12 only used for transferred weight-6 upper witness
        result = {"limit": bound, "base_words_visited": tested}
        if found is not None:
            check_oracle(found, H, G, bound)
            result["witness"] = list(support(found))
            outcomes.append(result)
            break
        outcomes.append(result)
    return outcomes


def main():
    if not __debug__:
        raise RuntimeError("Python assertions must be enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--classes", type=Path, default=HERE.parent / "classes.json")
    parser.add_argument("--base-words", type=Path, default=HERE / "base-words.txt")
    args = parser.parse_args()
    instances = json.loads(args.classes.read_bytes())
    base = allwords(args.base_words)
    mirror = sorted(
        (sum(1 << invert(q) for q in support(v)) for v in base),
        key=lambda v: (v.bit_count(), v),
    )
    hist = Counter(v.bit_count() for v in base)
    assert hist == {6: 120, 8: 990, 10: 13464}
    print("base enumerator", hist, flush=True)
    res = {}
    for idx, cl in instances.items():
        for key, words in [("x", base), ("z", mirror)]:
            row = run_sector(cl, key, words, [6, 8, 10, 12])
            res[f"{idx}-{key}"] = row
            assert "witness" in row[-1]
            print(idx, key, row[-1]["limit"], flush=True)
    receipt = json.loads((HERE / "fibre-results.json").read_bytes())
    assert res == receipt["sectors"]
    assert {str(k): v for k, v in hist.items()} == receipt["base_hist"]
    print(f"Verified {len(res)} CSS sectors using the fibre test.")


if __name__ == "__main__":
    main()

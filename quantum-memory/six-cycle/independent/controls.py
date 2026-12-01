"""Compare the C++ counter's minimum and multiplicity against small exhaustive controls."""
from itertools import combinations
import json
from pathlib import Path
from random import Random
import subprocess
import sys
import tempfile


def bruteforce(columns):
    for size in range(1, 10):
        count = 0
        for sub in combinations(columns, size):
            detector = observable = 0
            for d, o in sub:
                detector ^= d
                observable ^= o
            count += detector == 0 and observable != 0
        if count:
            return size, count
    return None, 0


def main():
    rng = Random(20261201)
    cases = []
    for _ in range(8):
        cols = set()
        while len(cols) != 18:
            mask = sum(1 << i for i in rng.sample(range(15), k=rng.randint(2, 5)))
            cols.add((mask, rng.randrange(4)))
        cases.append(sorted(cols))
    cases.append([((1 << (c * 9 + i)) | (1 << (c * 9 + ((i + 1) % 9))), int(i == 8)) for c in range(2) for i in range(9)])
    reports = []
    for i, cols in enumerate(cases):
        d, n = bruteforce(cols)
        with tempfile.NamedTemporaryFile("w", delete=False) as f:
            print(len(cols), file=f)
            for mask, obs in cols:
                print(obs, mask, 0, 0, 0, 0, 0, 0, file=f)
        try:
            raw = subprocess.run([sys.argv[1] if len(sys.argv) > 1 else "./audit_count", f.name, "9", "1"], capture_output=True, check=True).stdout
        finally:
            Path(f.name).unlink()
        hist = json.loads(raw)["weights"]
        d2 = next((w for w in range(1, len(hist)) if hist[w]), None)
        assert d == d2 and (not d or hist[d] == n), (i, hist, (d, n))
        reports.append({"case": i, "distance": d, "minimum_supports": n})
    print(json.dumps(reports, indent=2))


if __name__ == "__main__":
    main()

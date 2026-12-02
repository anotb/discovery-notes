"""Direct distance replay on every labeled cover. No graph equivalence used for distances."""

from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import os
import subprocess
import time

from covers import bicycle, voltage_system, matrices, pivots
from check_distances import syndrome_file

HERE = Path(__file__).resolve().parent
SOLVER = Path(os.environ.get("COVER_DISTANCE_SOLVER", HERE / "distance.exe")).resolve()
A = [(3, 0), (0, 1), (0, 2)]
B = [(0, 3), (1, 0), (2, 0)]


def bits(values):
    return sum(1 << v for v in values)


def run(path, cap):
    result = (
        subprocess.run(
            [str(SOLVER), str(path), str(cap)],
            check=True,
            capture_output=True,
            text=True,
        )
        .stdout.strip()
        .split()
    )
    if result[0] == "FOUND":
        word = list(map(int, result[2:-2]))
        assert len(word) == len(set(word)) == int(result[1]) and 1 <= len(word) <= cap
        return word
    assert result[0] == "NONE" and int(result[1]) == cap
    return []


def calculate(job):
    label, x, z, n, folder = job
    k = n - len(pivots(x)) - len(pivots(z))
    result = {"k": k}
    for tag, h, st in [("X", z, x), ("Z", x, z)]:
        path = folder / (str(label) + tag + ".txt")
        syndrome_file(path, h, st, n)
        for cap in range(2, 15, 2):
            word = run(path, cap)
            if word:
                assert len(word) == cap
                v = bits(word)
                assert all(not (r & v).bit_count() % 2 for r in h)
                assert len(pivots(st + [v])) == len(pivots(st)) + 1
                result[tag] = word
                break
        assert tag in result
    return label, result


def planted(folder):
    for L in [2, 4, 6, 8, 10, 12]:
        n = L + 4
        columns = []
        for start, size, logical in [(0, 4, False), (4, L, True)]:
            for j in range(size):
                # Pairwise parity around each ring forces all ring positions equal.
                rows = {start + j, start + (j + 1) % size, n + start // 2 + j // 2}
                assert len(rows) == 3
                columns.append((bits(rows), int(logical and j == 0)))
        path = folder / f"planted-{L}.txt"
        path.write_text(
            f"{n} {n + n // 2}\n" + "".join(f"{s:x} 0 {o:x}\n" for s, o in columns)
        )
        assert run(path, L - 1) == []
        assert set(run(path, L)) == set(range(4, 4 + L))


def main():
    start = time.monotonic()
    X, Z = bicycle(6, 6, A, B)
    E, basis, overlaps = voltage_system(X, Z, 72)
    assert len(basis) == 9 and overlaps == {2: 324}
    reports = {}
    with TemporaryDirectory(dir=HERE) as tmp:
        tmp = Path(tmp)
        planted(tmp)
        jobs = []
        for mask in range(512):
            s = 0
            for j, b in enumerate(basis):
                if mask >> j & 1:
                    s ^= b
            x, z = matrices(X, Z, 72, E, s)
            jobs.append((str(mask), x, z, 144, tmp))
        for label, l in [("IBM72", 6), ("IBM144", 12)]:
            x, z = bicycle(l, 6, A, B)
            jobs.append((label, list(map(bits, x)), list(map(bits, z)), 12 * l, tmp))
        with ThreadPoolExecutor(2) as pool:
            for label, result in pool.map(calculate, jobs):
                reports[label] = result
                if len(reports) % 64 == 0:
                    print("Verified", len(reports), flush=True)
    assert len(reports) == 514
    assert all(
        len(reports["IBM72"][s]) == 6 and len(reports["IBM144"][s]) == 12 for s in "XZ"
    )
    classes = json.loads((HERE / "classes.json").read_text())
    exposures = Counter()
    for rep, rec in classes.items():
        k = reports[rep]["k"]
        dx, dz = [len(reports[rep][s]) for s in "XZ"]
        assert rec["k"] == k
        for mask in rec["covers"]:
            other = reports[str(mask)]
            assert (k, dx, dz) == (other["k"], len(other["X"]), len(other["Z"]))
        exposures[k, min(dx, dz)] += len(rec["covers"])
    print(sorted(exposures.items()), "seconds", round(time.monotonic() - start, 2))
    (HERE / "direct-distances.json").write_text(
        json.dumps(reports, separators=(",", ":"))
    )


if __name__ == "__main__":
    main()

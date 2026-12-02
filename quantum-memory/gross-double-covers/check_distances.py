"""Exact static distances of color-preserving isomorphism representatives."""

from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import json
import subprocess
import time
from covers import pivots, nullspace

HERE = Path(__file__).resolve().parent


def syndrome_file(path, detectors, stabilizers, n):
    labels = []
    base = list(detectors)
    for row in nullspace(stabilizers, n):
        if len(pivots(base + [row])) > len(pivots(base)):
            labels.append(row)
            base.append(row)
    assert len(labels) == n - len(pivots(detectors)) - len(pivots(stabilizers))
    assert len(labels) <= 32
    lines = [f"{n} {len(detectors)}"]
    for i in range(n):
        syndrome = sum((r >> i & 1) << j for j, r in enumerate(detectors))
        obs = sum((r >> i & 1) << j for j, r in enumerate(labels))
        lines.append(f"{syndrome % (1 << 64):x} {syndrome >> 64:x} {obs:x}")
    path.write_text("\n".join(lines) + "\n")


def evaluate(job):
    name, detectors, stabilizers, n = job
    path = HERE / (name + ".txt")
    syndrome_file(path, detectors, stabilizers, n)
    records = []
    for ceiling in (4, 6, 8, 10, 12):
        start = time.monotonic()
        p = subprocess.run(
            [str(HERE / "distance.exe"), str(path), str(ceiling)],
            capture_output=True,
            text=True,
            check=True,
            timeout=180,
        )
        rec = p.stdout.strip().split()
        entry = {
            "ceiling": ceiling,
            "nodes": int(rec[-1]),
            "seconds": round(time.monotonic() - start, 3),
        }
        if rec[0] == "FOUND":
            witness = list(map(int, rec[2:-2]))
            v = sum(1 << j for j in witness)
            assert (
                len(witness) == len(set(witness)) == int(rec[1])
                and len(witness) <= ceiling
            )
            assert (
                len(set(witness)) == ceiling
            )  # all words have even weight and prior ceilings were excluded
            assert all((r & v).bit_count() % 2 == 0 for r in detectors)
            assert len(pivots(stabilizers + [v])) == len(pivots(stabilizers)) + 1
            entry["witness"] = witness
            records.append(entry)
            return name, records
        assert rec[0] == "NONE"
        records.append(entry)
    return name, records


def main():
    classes = json.loads((HERE / "classes.json").read_text())
    ans = {}
    jobs = []
    for mask, rec in classes.items():
        x = [int(z, 16) for z in rec["x"]]
        z = [int(y, 16) for y in rec["z"]]
        jobs += [(mask + "-X", z, x, 144), (mask + "-Z", x, z, 144)]
    with ThreadPoolExecutor(max_workers=2) as pool:
        running = [pool.submit(evaluate, j) for j in jobs]
        for task in as_completed(running):
            name, report = task.result()
            ans[name] = report
            print(name, report[-1], flush=True)
            (HERE / "distances.json").write_text(json.dumps(ans, indent=1))
    print(
        Counter(
            (rec["k"], min(len(ans[f"{mask}-{s}"][-1]["witness"]) for s in "XZ"))
            for mask, rec in classes.items()
        )
    )


if __name__ == "__main__":
    main()

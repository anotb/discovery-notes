"""Regenerate the one-cycle BB90 comparison from the pinned tropidist checkout."""
from math import prod
from pathlib import Path
import subprocess
import sys
import tempfile

from fault_sites import fault_sites

HERE = Path(__file__).resolve().parent
UPSTREAM = Path(sys.argv[1]).resolve()
sys.path[:0] = [str(UPSTREAM), str(UPSTREAM / "papers")]
import bb6_depth7 as bb
from cdist import problem, search, symmetry
from run_parallel import row_perms

SCHEDULES = {
    "baseline": ((1, 3, 5, 6, 0, 2), (0, 6, 4, 3, 5, 1)),
    "selected": ((2, 1, 4, 6, 0, 3), (0, 6, 3, 4, 5, 2)),
}
# (merged distance-nine sets, silent numerator / 15^9, decoder numerator / 15^5)
EXPECTED = {
    ("baseline", "X"): (1485, 3448475252011080, 24937592183700),
    ("baseline", "Z"): (1170, 2496974656788000, 25843953899865),
    ("selected", "X"): (1665, 919267405030080, 22265977159245),
    ("selected", "Z"): (1665, 919267405030080, 22265977159245),
}


def run(name, basis, work):
    circuit = bb.build("bb90", basis, 1, schedule=bb.to_dicts(*SCHEDULES[name]))
    dem_file = work / "circuit.stim"
    circuit.to_file(dem_file)
    q = problem.load_dem_problem(str(dem_file))
    weights, sites, site_counts, alternatives = fault_sites(circuit)
    assert (q.nrows, q.nobs, q.ncols, sum(site_counts.values()), alternatives) == (90, 8, 540, 1260, 9540)
    labels = [h | (l << q.nrows) for h, l in zip(q.h, q.l)]
    assert set(labels) == weights.keys()
    translations = row_perms(q, bb.translations("bb90"))
    sym = symmetry.from_row_perms(q, translations)
    assert sym["ok"] and len(sym["colmaps"]) == 44
    group = [tuple(range(q.ncols)), *sym["colmaps"]]
    for t in group:
        assert all(weights[labels[i]] == weights[labels[t[i]]] for i in range(q.ncols))

    engine = search.Searcher(q, rank=sym["rank"], anchors=sym["anchors"])
    table = search.Table(q, 2)
    engine.add_table(table, exact=True)
    try:
        found = engine.search(10, enum_all=True, exclusions=False, cover=True, sol_cap=1000000)
    finally:
        table.free()
    assert found["status"] == "exhausted" and found["solutions_complete"] and found["best"] == 9
    sets = {tuple(sorted(s)) for s in found["solutions"]}
    assert all(len(s) in (9, 10) and search.verify(q, s) for s in sets)
    minimum = {tuple(sorted(t[i] for i in s)) for s in sets if len(s) == 9 for t in group}
    silent = 0
    for solution in minimum:
        used = set()
        for i in solution:
            assert used.isdisjoint(sites[labels[i]])
            used.update(sites[labels[i]])
        silent += prod(weights[labels[i]] for i in solution)
    input_file = work / "patterns.txt"
    with input_file.open("w") as fp:
        print(q.ncols, len(group), len(sets), file=fp)
        for label in labels:
            print(label & ((1 << 64)-1), label >> 64, weights[label], file=fp)
        for t in group:
            print(*t, file=fp)
        for s in sorted(sets):
            print(len(s), *s, file=fp)
    line = subprocess.check_output([str(work / "decoder"), str(input_file)], text=True).strip()
    decoded = int(line.split()[-1])
    assert (len(minimum), silent, decoded) == EXPECTED[name, basis]
    print(f"{name:8s} {basis}  minimum sets {len(minimum):4}  "
          f"silent {silent}/15^9  decoded {decoded}/15^5", flush=True)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        subprocess.run(["g++", "-std=c++17", "-O3", str(HERE / "decoder.cpp"), "-o", str(work/"decoder")], check=True)
        for name in SCHEDULES:
            for basis in "XZ":
                run(name, basis, work)

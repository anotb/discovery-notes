"""Replay the lifetime comparisons using the authors' pinned numerical archives."""

import argparse
from collections import defaultdict
import csv
from fractions import Fraction as F
from hashlib import sha256
from io import StringIO
from itertools import combinations
import json
from pathlib import Path
from pickletools import genops
import re
from statistics import mean
from struct import unpack
from urllib.request import urlopen

from verify import make_menu

ATTIA = "https://raw.githubusercontent.com/chueh-ermon/battery-fast-charging-optimization/0068fd0136bcd65884f5cd94b2b967c1ba73a668/"
SEVERSON = "https://raw.githubusercontent.com/petermattia/revisit-severson-et-al/3a77c7d513126e921896315038d0f8f2645e440d/"
FILES = {
    "policies_all.csv": (
        ATTIA + "data/policies_all.csv",
        "b2ecf3955bc08d6982f830dfee4f8f092560e4aa249d117c9eff427373414109",
    ),
    "final_results.csv": (
        ATTIA + "figures/SI/validation_plots/final_results.csv",
        "4656ab11497c2bef9cfe9d35fc9824df645738cda02e95c054293e5eafc87ad5",
    ),
    "4_bounds.pkl": (
        ATTIA + "figures/SI/validation_plots/4_bounds.pkl",
        "96b3c7498972784bc821f3b31cb4dcfcf15e2969aba28ad06a1d4a5aa8c98e42",
    ),
    "external.csv": (
        SEVERSON + "lifetime_charging_time/severson_et_al_SI_table9.csv",
        "34be34f86521c12daf0bbb962dca0bd3bd65089b7bc8bcea85f84480e6fd3cb3",
    ),
}


def get(name, folder):
    url, digest = FILES[name]
    if folder:
        content = (folder / name).read_bytes()
    else:
        with urlopen(url, timeout=30) as response:
            content = response.read()
    assert sha256(content).hexdigest() == digest
    return content


def cmp(a, b):
    return (a > b) - (a < b)


def concordance(scores, lives):
    protocol = cell = F(0)
    for i, j in combinations(range(len(scores)), 2):
        s = cmp(scores[i], scores[j])
        protocol += F(1 + s * cmp(mean(lives[i]), mean(lives[j])), 2)
        cell += sum(F(1 + s * cmp(y, z), 2) for y in lives[i] for z in lives[j])
    return protocol, cell


def main(folder):
    policies, _ = make_menu()
    source = [
        [F(x) for x in row]
        for row in csv.reader(
            StringIO(get("policies_all.csv", folder).decode("utf-8-sig"))
        )
    ]
    assert len(source) == 224 and all(
        tuple(row[:3]) == p[:3] and abs(row[3] - p[3]) <= F(1, 2000)
        for row, p in zip(source, policies)
    )
    by_key = {p[:3]: p for p in policies}
    rows = list(
        csv.DictReader(StringIO(get("final_results.csv", folder).decode("utf-8-sig")))
    )
    selected = [by_key[tuple(F(row[c]) for c in ("C1", "C2", "C3"))] for row in rows]
    lives = [[int(row["P" + str(i)]) for i in range(1, 6)] for row in rows]
    assert len(lives) == 9
    # Read the four numerical buffers without importing or executing the pickle.
    buffers = [
        v for op, v, _ in genops(get("4_bounds.pkl", folder)) if op.name == "BINBYTES"
    ]
    assert list(map(len, buffers)) == [5376, 1792, 1792, 1792]
    params = unpack("<672d", buffers[0])
    estimates = {
        tuple(F(str(x)) for x in params[3 * i : 3 * i + 3]): v
        for i, v in enumerate(unpack("<224d", buffers[-1]))
    }
    assert set(estimates) == set(by_key)
    heat = concordance([-sum(p) for p in selected], lives)
    squared = concordance([-sum(x * x for x in p) for p in selected], lives)
    closed = concordance([estimates[p[:3]] for p in selected], lives)
    weighted = concordance(
        [-sum((i + 1) * x for i, x in enumerate(p)) for p in selected], lives
    )
    assert heat == squared == (F(69, 2), F(722))
    assert closed == (F(33), F(1401, 2)) and weighted == (F(20), F(1061, 2))
    assert all(
        sorted(p) != sorted([F(26, 5), F(24, 5), F(24, 5), F(156, 35)])
        for p in selected
    )
    correct = identical = incomparable = 0
    for i, j in combinations(range(9), 2):
        p, q = selected[i], selected[j]
        points = set(p + q)
        curve = [
            sum(max(0, x - k) / x for x in p) - sum(max(0, x - k) / x for x in q)
            for k in points
        ]
        if all(x == 0 for x in curve):
            identical += 1
        elif min(curve) < 0 < max(curve):
            incomparable += 1
        else:
            assert cmp(sum(curve), 0) * cmp(mean(lives[i]), mean(lives[j])) < 0
            correct += 1
    assert (correct, identical, incomparable) == (28, 1, 7)

    cohorts = defaultdict(lambda: defaultdict(list))
    for row in csv.DictReader(
        StringIO(get("external.csv", folder).decode("utf-8-sig"))
    ):
        rates = re.fullmatch(
            r"([0-9.]+)C\(([0-9.]+)%\)-([0-9.]+)C", row["Charging policy"]
        )
        a, s, b = map(F, rates.groups())
        cohorts[row["Batch date"]][a, s / 100, b].append(int(row["Cycle life"]))
    out = {}
    for date, groups in cohorts.items():
        profiles = []
        for (a, s, b), y in groups.items():
            elapsed = 60 * (s / a + (F(4, 5) - s) / b)
            heat_cost = s * a + (F(4, 5) - s) * b
            profiles.append((elapsed, heat_cost, mean(y)))
        rows = []
        for match in [F(".05"), F(".15"), F(".30"), None]:
            count = 0
            heat_agree = time_agree = F(0)
            for (t, h, y), (u, k, z) in combinations(profiles, 2):
                if match is not None and abs(t - u) > match:
                    continue
                count += 1
                heat_agree += F(1 + cmp(k, h) * cmp(y, z), 2)
                time_agree += F(1 + cmp(t, u) * cmp(y, z), 2)
            rows.append([str(match), count, str(heat_agree), str(time_agree)])
        out[date] = dict(
            cells=sum(map(len, groups.values())),
            protocols=len(groups),
            match_results=rows,
        )
    assert [
        out[k]["match_results"][1][1:] for k in ("5/12/17", "6/30/17", "4/12/18")
    ] == [[22, "14", "11"], [780, "1059/2", "487"], [21, "33/2", "9"]]
    return dict(
        validation_protocol_pairs=36,
        validation_cell_pairs=900,
        heating=list(map(str, heat)),
        closed_loop=list(map(str, closed)),
        weighted_stage_cost=list(map(str, weighted)),
        convex_order=dict(
            strictly_ordered_and_correct=correct,
            identical=identical,
            incomparable=incomparable,
        ),
        external=out,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--inputs",
        type=Path,
        help="Folder with the four source files under their filenames in FILES.",
    )
    ap.add_argument("--output", type=Path)
    args = ap.parse_args()
    report = json.dumps(main(args.inputs), indent=2)
    print(report)
    if args.output:
        args.output.write_text(report + "\n", encoding="utf-8")

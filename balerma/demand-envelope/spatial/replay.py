"""Test pressure-driven irrigation delivery on unchanged published pipe selections."""

import csv
from fractions import Fraction
from hashlib import sha256
import json
import math
from pathlib import Path
import re
from tempfile import TemporaryDirectory
from urllib.request import urlopen
from wntr.epanet.toolkit import ENepanet

HERE = Path(__file__).resolve().parent
NETWORK = HERE / "BIN.inp"
CERT = HERE.parents[1] / "certificate.csv"
MODEL_URL = "https://www.exeter.ac.uk/v8media/universityofexeter/emps/research/cws/downloads/data/3-epanet/BIN.inp"
COLUMNS = ("resilience_search_mm", "demand_growth_search_mm")


def parse_model(raw):
    sections = {}
    for text in raw.decode("latin-1").splitlines():
        line = text.partition(";")[0].strip()
        if line == "[END]":
            break
        if line.startswith("["):
            section = sections.setdefault(line, [])
        elif line:
            section.append(line.split())
    demand = {row[0]: Fraction(row[2]) for row in sections["[JUNCTIONS]"]}
    xy = {
        row[0]: tuple(Fraction(n) for n in row[1:3])
        for row in sections["[COORDINATES]"]
    }
    assert len(demand) == 443 and all(d >= 0 for d in demand.values())
    return demand, xy


def spread(demand, order):
    """Each selected demand is raised by 50%, with a partial final junction."""
    remaining = sum(demand.values()) / 2
    added = {}
    for n in order:
        used = min(remaining, demand[n])
        if used:
            added[n] = used / 2
        remaining -= used
        if not remaining:
            break
    assert remaining == 0 and sum(added.values()) == sum(demand.values()) / 4
    return added


def trial(engine, ids, demand, add):
    expected = {
        n: float((d + add.get(n, 0)) * Fraction(45, 100)) for n, d in demand.items()
    }
    for n, i in ids.items():
        engine.ENsetnodevalue(i, 1, float(demand[n] + add.get(n, 0)))
    engine.ENinitH(0)
    engine.ENrunH()
    assert not engine.Warnflag
    pressure = {n: engine.ENgetnodevalue(i, 11) for n, i in ids.items()}
    served = {n: engine.ENgetnodevalue(i, 9) for n, i in ids.items()}
    requested = sum(expected.values())
    delivery = sum(served.values())
    # Independent check of the node pressure-to-flow response, in L/s.
    formula = {
        n: d * min(1, max(0, pressure[n] / 20) ** 0.5) for n, d in expected.items()
    }
    error = max(abs(formula[n] - served[n]) for n in ids)
    assert error < 0.02, (error, requested, delivery)
    return dict(
        requested_lps=requested,
        delivered_lps=delivery,
        short_lps=requested - delivery,
        minimum_pressure_m=min(pressure.values()),
        below20=sum(p < 20 for p in pressure.values()),
        physical_short_lps=sum(expected[n] - formula[n] for n in ids),
        formula_max_error_lps=error,
    )


def inputs():
    raw = (
        NETWORK.read_bytes()
        if NETWORK.exists()
        else urlopen(MODEL_URL, timeout=30).read()
    )
    assert (
        sha256(raw).hexdigest()
        == "4fcd41b5da07b4e4b77cb90b86e97e1a6dea307a864269030d9e32172054d3af"
    )
    demand, xy = parse_model(raw)
    # Strict convergence makes individual service gaps interpretable.
    model = raw.split(b"[END]", 1)[0].decode("latin-1") + "[END]\n"
    model = model.replace(
        "[OPTIONS]",
        "[OPTIONS]\n DEMAND MODEL PDA\n MINIMUM PRESSURE 0\n REQUIRED PRESSURE 20\n PRESSURE EXPONENT 0.5\n",
    )
    model = re.sub(r"(?im)^\s*Accuracy\s+0\.001\s*$", r" Accuracy 0.000001", model)
    model = re.sub(r"(?im)^\s*Trials\s+40\s*$", r" Trials 250", model)
    return demand, xy, model


def simulate(cases, model, demand):
    with CERT.open(newline="") as f:
        pipes = list(csv.DictReader(f))
    assert len(pipes) == 454
    results = {}
    with TemporaryDirectory() as folder:
        root = Path(folder)
        for column in COLUMNS:
            path = root / (column + ".inp")
            path.write_bytes(model.encode("latin-1"))
            engine = ENepanet(version=2.2)
            engine.ENopen(
                str(path), str(path.with_suffix(".rpt")), str(path.with_suffix(".bin"))
            )
            try:
                ids = {n: engine.ENgetnodeindex(n) for n in demand}
                for row in pipes:
                    engine.ENsetlinkvalue(
                        engine.ENgetlinkindex(row["pipe_id"]), 0, float(row[column])
                    )
                engine.ENopenH()
                try:
                    results[column] = {
                        name: trial(engine, ids, demand, add)
                        for name, add in cases.items()
                    }
                finally:
                    engine.ENcloseH()
            finally:
                engine.ENclose()
    return results


if __name__ == "__main__":
    demand, xy, model = inputs()
    cases = {"baseline": {}, "uniform_25": {n: q / 4 for n, q in demand.items()}}
    for i in range(8):
        x, y = math.cos(math.pi * i / 8), math.sin(math.pi * i / 8)
        if i == 4:
            x = 0
        order = sorted(
            demand,
            key=lambda k: (round(x * float(xy[k][0]) + y * float(xy[k][1]), 10), k),
        )
        cases[f"axis{i}_low"] = spread(demand, order)
        cases[f"axis{i}_high"] = spread(demand, reversed(order))
    results = simulate(cases, model, demand)
    for col, rows in results.items():
        assert abs(rows["baseline"]["short_lps"]) < 0.03
        held = [r for k, r in rows.items() if k.startswith("axis")]
        print(
            col,
            "baseline",
            rows["baseline"],
            "uniform",
            rows["uniform_25"],
            "held shortfalls",
            min(r["short_lps"] for r in held),
            max(r["short_lps"] for r in held),
            flush=True,
        )
    (HERE / "results.json").write_text(json.dumps(results, indent=2) + "\n")

"""Rebuild the three designs from their changed pipe sizes and evaluate them."""

import csv
import ctypes
from decimal import Decimal
from pathlib import Path
import sys
import tempfile
import urllib.request
import hashlib

from wntr.epanet.toolkit import ENepanet

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from check_certificate import PRICE, check_pressure, input_tables, read_model
from official_front import evaluator

SOURCE = "https://ndownloader.figshare.com/files/52678526"
SHA256 = "b1a98a90eea9627da417c6922dbba485a1dce4ccf5d8e493d3dfcb067aca1118"
EXPECTED = {
    "published": Decimal("1921802.922"),
    "four_changes": Decimal("1921665.602"),
    "pareto_improvement": Decimal("1921313.002"),
    "pressure_margin": Decimal("1999978.812"),
}


def published_design():
    cached = HERE / "Optimal_design_BIN.txt"
    if cached.exists():
        data = cached.read_bytes()
    else:
        with urllib.request.urlopen(SOURCE, timeout=30) as response:
            data = response.read()
    if hashlib.sha256(data).hexdigest() != SHA256:
        raise ValueError("Figshare certificate does not match the published snapshot.")
    return data


def read_designs(baseline):
    with (HERE.parent / "certificate.csv").open(newline="") as source:
        two_million = {row["pipe_id"]: Decimal(row["pareto_point_mm"]) for row in csv.DictReader(source)}
    cases = {
        "published": baseline,
        "four_changes": baseline.copy(),
        "pareto_improvement": baseline.copy(),
        "pressure_margin": two_million.copy(),
    }
    with (HERE / "changes.csv").open(newline="") as source:
        seen = set()
        for row in csv.DictReader(source):
            name, pipe = row["design"], row["pipe_id"]
            if name == "published" or (name, pipe) in seen:
                raise ValueError("A change would alter the baseline or reuse a pipe.")
            before, after = Decimal(row["before_mm"]), Decimal(row["after_mm"])
            if cases[name][pipe] != before or after not in PRICE or before == after:
                raise ValueError(f"{name}, pipe {pipe}: invalid diameter change")
            cases[name][pipe] = after
            seen.add((name, pipe))
    return cases


def main():
    exeter = read_model()
    reference = published_design()
    lengths, nodes, _ = input_tables(exeter)
    theirs, their_nodes, baseline = input_tables(reference)
    if lengths != theirs or set(nodes) != set(their_nodes):
        raise ValueError("Published networks differ in pipe lengths or junctions.")
    cases = read_designs(baseline)
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as directory:
        work = Path(directory)
        model = work / "exeter.inp"
        model.write_bytes(exeter)
        reference_model = work / "published.inp"
        reference_model.write_bytes(reference.split(b"[END]",1)[0] + b"[END]\n")
        engine = ENepanet(version=2.0)
        objective = evaluator(work, engine)
        scores = {}
        for name, sizes in cases.items():
            cost = sum(lengths[i] * PRICE[d] for i, d in sizes.items())
            engine.ENopen(str(model), str(work / "check.rpt"), str(work / "check.bin"))
            try:
                order = sorted(lengths, key=engine.ENgetlinkindex)
                vector = (ctypes.c_double * 454)(*[list(PRICE).index(sizes[i]) for i in order])
                result, constraint = (ctypes.c_double * 2)(), (ctypes.c_double * 1)()
                objective.evaluate(vector, result, constraint)
            finally:
                engine.ENclose()
            if cost != EXPECTED[name] or constraint[0] != 0:
                raise ValueError(f"{name}: unexpected cost or evaluator constraint")
            scores[name] = -result[1]
            print(f"{name}: EUR {cost:,.3f}; resilience {scores[name]:.9f}; "
                  f"Exeter constraint {constraint[0]:.1f}")
            for version in (2.0, 2.2):
                minimum, failed = check_pressure(model, version, sizes, nodes)
                published_min, published_failed = check_pressure(reference_model, version, sizes, nodes)
                print(f"  EPANET {version}: minimum {minimum:.9f} m (Exeter model), "
                      f"{published_min:.9f} m (Figshare model)")
                floor = 20.1 if name == "pressure_margin" else 20.0
                if failed or published_failed or min(minimum, published_min) < floor:
                    raise ValueError(f"{name}: failed pressure criterion")
        for name in ("four_changes", "pareto_improvement"):
            if not (EXPECTED[name] < EXPECTED["published"] and scores[name] > scores["published"]):
                raise ValueError(f"{name}: candidate does not improve both objectives")


if __name__ == "__main__":
    main()

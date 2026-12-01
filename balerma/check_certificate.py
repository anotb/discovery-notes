"""Replay all 454 commercial pipe choices in the published Balerma model."""

import argparse
import csv
import hashlib
import tempfile
import urllib.request
from decimal import Decimal
from pathlib import Path

from wntr.epanet.toolkit import ENepanet


ROOT = Path(__file__).resolve().parent
MODEL_URL = (
    "https://www.exeter.ac.uk/v8media/universityofexeter/emps/research/"
    "cws/downloads/data/3-epanet/BIN.inp"
)
MODEL_SHA256 = "4fcd41b5da07b4e4b77cb90b86e97e1a6dea307a864269030d9e32172054d3af"
BASELINE_URL = (
    "https://static-content.springer.com/esm/art%3A10.1007%2Fs11269-014-0608-0/"
    "MediaObjects/11269_2014_608_MOESM1_ESM.txt"
)
BASELINE_SHA256 = "b6dc723bfc105296a758aadd39c941351f70d1fb381b84c3020371ec3f505b69"
PRICE = dict(zip(
    map(Decimal, "113 126.6 144.6 162.8 180.8 226.2 285 361.8 452.2 581.8".split()),
    map(Decimal, "7.22 9.10 11.92 14.84 18.38 28.60 45.39 76.32 124.64 215.85".split()),
))


def checked_input(filename, url, checksum):
    local = ROOT / filename
    if local.exists():
        raw = local.read_bytes()
    else:
        with urllib.request.urlopen(url, timeout=30) as response:
            raw = response.read()
    if hashlib.sha256(raw).hexdigest() != checksum:
        raise ValueError(f"Checksum mismatch for {filename}")
    return raw


def read_model():
    raw = checked_input("BIN.inp", MODEL_URL, MODEL_SHA256)
    # The source includes editor metadata after the EPANET end marker.
    return raw.split(b"[END]", 1)[0] + b"[END]\n"


def input_tables(raw):
    lengths = {}
    diameters = {}
    junctions = []
    section = None
    for text in raw.decode("latin-1").splitlines():
        line = text.partition(";")[0].strip()
        if line.startswith("["):
            section = line
        elif line:
            fields = line.split()
            if section == "[PIPES]":
                lengths[fields[0]] = Decimal(fields[3])
                diameters[fields[0]] = Decimal(fields[4])
            elif section == "[JUNCTIONS]":
                junctions.append(fields[0])
    assert len(lengths) == 454 and len(junctions) == 443
    return lengths, junctions, diameters


def check_pressure(model, version, diameters, junctions, multiplier=1.0):
    engine = ENepanet(version=version)
    engine.ENopen(str(model), str(model.with_suffix(".rpt")), str(model.with_suffix(".bin")))
    try:
        for pipe_id, diameter in diameters.items():
            engine.ENsetlinkvalue(engine.ENgetlinkindex(pipe_id), 0, float(diameter))
        if multiplier != 1.0:
            for node in junctions:
                i = engine.ENgetnodeindex(node)
                original = engine.ENgetnodevalue(i, 1)
                engine.ENsetnodevalue(i, 1, original * multiplier)
        engine.ENopenH()
        try:
            engine.ENinitH(0)
            engine.ENrunH()
            readings = [engine.ENgetnodevalue(engine.ENgetnodeindex(node), 11)
                        for node in junctions]
        finally:
            engine.ENcloseH()
    finally:
        engine.ENclose()
    return min(readings), sum(value < 20 for value in readings)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--growth", action="store_true",
                        help="also check the two similar-cost demand-growth examples")
    arguments = parser.parse_args()
    raw = read_model()
    lengths, junctions, _ = input_tables(raw)
    with (ROOT / "certificate.csv").open(newline="") as source:
        rows = list(csv.DictReader(source))
    assert len(rows) == len(lengths) and {row["pipe_id"] for row in rows} == set(lengths)
    original = checked_input("Balerma2014.txt", BASELINE_URL, BASELINE_SHA256)
    _, _, baseline = input_tables(original)
    changed = sum(Decimal(row["least_cost_mm"]) != baseline[row["pipe_id"]] for row in rows)
    print(f"Pipe diameters changed from Barlow and Tanyimboh's design: {changed}")
    for row in rows:
        row["barlow_2014_mm"] = baseline[row["pipe_id"]]
    with tempfile.TemporaryDirectory() as directory:
        model = Path(directory) / "model.inp"
        model.write_bytes(raw)
        for column in rows[0]:
            if column == "pipe_id":
                continue
            diameters = {r["pipe_id"]: Decimal(r[column]) for r in rows}
            cost = sum(lengths[i] * PRICE[d] for i, d in diameters.items())
            print(f"{column}: EUR {cost:,.3f}")
            for version in (2.0, 2.2):
                minimum, failed = check_pressure(model, version, diameters, junctions)
                print(f"  EPANET {version}: minimum {minimum:.9f} m, failures {failed}/443")
                if failed:
                    raise ValueError(f"{column}: design violates the pressure floor")
            if arguments.growth and column in {"resilience_search_mm", "demand_growth_search_mm"}:
                floor, failed = check_pressure(model, 2.2, diameters, junctions, 1.25)
                print(f"  At 25% growth: minimum {floor:.4f} m, failures {failed}/443")
                low, high = 1.0, 1.6
                for _ in range(22):
                    mid = (low + high) / 2
                    _, failed = check_pressure(model, 2.2, diameters, junctions, mid)
                    if failed:
                        high = mid
                    else:
                        low = mid
                print(f"  Limiting demand multiplier: [{low:.7f}, {high:.7f}]")


if __name__ == "__main__":
    main()

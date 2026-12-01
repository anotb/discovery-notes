"""Recompute the simultaneous high-demand corner in both EPANET engines."""

import csv
from hashlib import sha256
import json
from pathlib import Path
import re
from tempfile import TemporaryDirectory
from urllib.request import urlopen
from wntr.epanet.toolkit import ENepanet

HERE = Path(__file__).resolve().parent
URL = "https://www.exeter.ac.uk/v8media/universityofexeter/emps/research/cws/downloads/data/3-epanet/BIN.inp"
raw = urlopen(URL, timeout=30).read()
assert (
    sha256(raw).hexdigest()
    == "4fcd41b5da07b4e4b77cb90b86e97e1a6dea307a864269030d9e32172054d3af"
)
model = raw.split(b"[END]", 1)[0].decode("latin-1") + "[END]\n"
model = re.sub(r"(?im)^\s*Accuracy\s+0\.001\s*$", " Accuracy 0.000001", model)
demands = {}
for line in model.splitlines():
    line = line.partition(";")[0].strip()
    if line.startswith("["):
        section = line
    elif line and section == "[JUNCTIONS]":
        node, _, value, *_ = line.split()
        demands[node] = float(value)
assert len(demands) == 443
with (HERE.parent / "certificate.csv").open(newline="") as f:
    prior = list(csv.DictReader(f))
with (HERE / "pipe-sizes.csv").open(newline="") as f:
    pipes = list(csv.DictReader(f))
designs = {
    "resilience": {r["pipe_id"]: r["resilience_search_mm"] for r in prior},
    "growth": {r["pipe_id"]: r["demand_growth_search_mm"] for r in prior},
    "envelope": {r["pipe_id"]: r["new_design_mm"] for r in pipes},
}
saved = json.loads((HERE / "epanet-corner.json").read_bytes())
with TemporaryDirectory() as tmp:
    for label, diameters in designs.items():
        for version in (2.0, 2.2):
            path = Path(tmp) / "corner.inp"
            path.write_bytes(model.encode("latin-1"))
            engine = ENepanet(version=version)
            engine.ENopen(
                str(path), str(path.with_suffix(".rpt")), str(path.with_suffix(".bin"))
            )
            try:
                for pipe, diameter in diameters.items():
                    engine.ENsetlinkvalue(
                        engine.ENgetlinkindex(pipe), 0, float(diameter)
                    )
                nodes = [engine.ENgetnodeindex(n) for n in demands]
                for index, demand in zip(nodes, demands.values()):
                    engine.ENsetnodevalue(index, 1, 1.5 * demand)
                engine.ENopenH()
                try:
                    engine.ENinitH(0)
                    engine.ENrunH()
                    status = engine.errcode
                    pressures = [engine.ENgetnodevalue(i, 11) for i in nodes]
                finally:
                    engine.ENcloseH()
            finally:
                engine.ENclose()
            target = saved[label][str(version)]
            assert status == target["solver_status"]
            assert sum(v < 20 for v in pressures) == target["below_floor"]
            assert abs(min(pressures) - target["minimum_pressure_m"]) < 0.001
            print(label, version, "minimum pressure", min(pressures), "m")

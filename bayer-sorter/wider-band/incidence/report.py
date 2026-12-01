"""Independent aggregation and conservation checks. Uses the Python standard library."""
import json
import hashlib
from pathlib import Path
from statistics import mean
import argparse

here = Path(__file__).resolve().parent
protocol_bytes = (here / "protocol.json").read_bytes().replace(b"\r\n", b"\n")
protocol = json.loads(protocol_bytes)
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("data", type=Path, nargs="?", default=here/"results.json")
args = parser.parse_args()
data = json.loads(args.data.read_text())
assert hashlib.sha256(protocol_bytes).hexdigest() == data["protocol_sha256"]
rows = data["rows"]
waves = protocol["wavelengths_nm"]
print("status",data["status"],"rows",len(rows),"of 36")
assert data["status"] == "complete", "The solver output is incomplete"
assert set(rows) == {f"{case}/{w}/{name}" for case in protocol["cases_degrees"]
                     for w in waves for name in ("parent", "candidate")}
assert all(r["valid"] for r in rows.values())
assert all(abs(x-1) <= .01 for r in rows.values() for x in r["closure"])
assert set(data["summaries"]) == {*protocol["cases_degrees"], "off_axis_equal_mean"}
for name, path in (("parent", here.parent.parent/"parent.json"), ("candidate", here.parent/"candidate.json")):
    raw = path.read_bytes().replace(b"\r\n", b"\n")
    assert hashlib.sha256(raw).hexdigest() == protocol[name+"_sha256"]

def verify(case_names):
    for name in ("parent","candidate"):
        band = []
        for indexes, ids in (([0],waves[:2]), ([1,2],waves[2:4]), ([3],waves[4:])):
            cell = []
            for w in ids:
                for c in case_names:
                    key = f"{c}/{w}/{name}"
                    row = rows[key]
                    for pol,q in enumerate(row["quadrants"]):
                        assert abs(sum(q)+row["reflection"][pol]-row["closure"][pol]) < 1e-12
                        cell.append(sum(q[j] for j in indexes))
            band.append(mean(cell))
        print("+".join(case_names),name,"BGR",*[f"{v:.8f}" for v in band],"min",f"{min(band):.8f}")
        summary_name = case_names[0] if len(case_names)==1 else "off_axis_equal_mean"
        rec = data["summaries"][summary_name][name]
        assert max(abs(x-rec[y]) for x,y in zip(band,("blue","green","red"))) < 1e-12
        assert abs(min(band)-rec["worst"]) < 1e-12
        if summary_name == "normal":
            assert abs(min(band)-protocol["control"][name+"_normal"]) < protocol["control"]["absolute_score_tolerance"]

for names in (["normal"], ["plus_x"], ["minus_x"], ["plus_x","minus_x"]):
    verify(names)
if rows:
    closure = [(abs(x-1),k,p,x) for k,r in rows.items() for p,x in enumerate(r["closure"])]
    print("maximum |T+R-1|, row, pol, closure",max(closure))
    off_axis = [x for x in closure if not x[1].startswith("normal/")]
    if off_axis:
        print("maximum off-axis |T+R-1|, row, pol, closure",max(off_axis))
    diffs = []
    for k in rows:
        other=k.replace("/parent","/candidate")
        if "/parent" not in k or other not in rows:
            continue
        for field in ("transmission","reflection"):
            for p in range(2):
                diffs.append((abs(rows[k][field][p]-rows[other][field][p]),k,p,field))
    if diffs:
        print("max translated-parent whole-cell discrepancy",max(diffs))

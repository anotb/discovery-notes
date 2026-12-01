"""Reconstruct sampled pupil efficiencies and angular sensitivity from per-ray powers."""
import hashlib
import argparse
import json
import math
from pathlib import Path
from statistics import mean

here = Path(__file__).resolve().parent
protocol = json.loads((here/"protocol.json").read_text())
waves = protocol["wavelengths_nm"]
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--primary",type=Path,default=here/"results.json")
parser.add_argument("--rim",type=Path,default=here/"rim.json")
parser.add_argument("--archive",type=Path,default=here.parent/"incidence/results.json")
parser.add_argument("--out",type=Path,help="Optional detailed machine-readable result.")
args=parser.parse_args()
base = args.archive
prior = json.loads(base.read_text())
data = json.loads(args.primary.read_text())
digest=lambda path: hashlib.sha256(path.read_bytes().replace(b"\r\n",b"\n")).hexdigest()
assert digest(base) == data["cardinal_reference_sha256"]
assert data["protocol_sha256"] == digest(here/"protocol.json")
if data["status"] != "complete":
    print("status",data["status"],len(data["rows"]),"of 38 direct solves complete")
    raise SystemExit
assert len(data["rows"]) == 38 and data["modes"] == 997
for row in data["rows"].values():
    assert row["valid"]
    for index, quadrant in enumerate(row["quadrants"]):
        assert abs(sum(quadrant) + row["reflection"][index] - row["closure"][index]) < 1e-12
        assert abs(row["closure"][index] - 1) <= .01

modes = {"normal":{"normal":1},"cardinal_ring":{"plus_x":.5,"minus_x":.5},
         "diagonal_ring":{"45":.25,"135":.5,"225":.25},
         "eight_ray_ring":{"plus_x":.25,"minus_x":.25,"45":.125,"135":.25,"225":.125},
         "pupil":{"normal":.25,"plus_x":.1875,"minus_x":.1875,"45":.09375,"135":.1875,"225":.09375}}
# Equal weighting of the two orthogonal incident polarizations at every node.
def ray(case, w, name):
    if case in ("normal","plus_x","minus_x"):
        x=prior["rows"][f"{case}/{w}/{name}"]
    else:
        x=data["rows"][f"8/{case}/{w}/{name}"]
    assert x["valid"] and all(abs(v-1)<=.01 for v in x["closure"])
    return [mean(x["quadrants"][p][j] for p in range(2)) for j in range(4)]

def color(w,q):
    return q[0] if w<500 else q[1]+q[2] if w<600 else q[3]

def summarize(weights):
    assert abs(sum(weights.values())-1)<1e-12
    result={}
    for name in ("parent","candidate"):
        eff={w:sum(weight*color(w,ray(case,w,name)) for case,weight in weights.items()) for w in waves}
        band = [mean([eff[waves[i]],eff[waves[i+1]]]) for i in (0,2,4)]
        result[name] = dict(zip(("blue","green","red"),band))
        result[name].update(worst=min(band),per_wavelength=eff)
    result["gain_pp"] = 100*(result["candidate"]["worst"]-result["parent"]["worst"])
    return result

result={"node_panels":{},"nodes":{}}
for k,w in modes.items(): result["node_panels"][k]=summarize(w)
for n in modes["pupil"]: result["nodes"][n]=summarize({n:1})
for k,prior_name in (("normal","normal"),("cardinal_ring","off_axis_equal_mean")):
    for n in ("parent","candidate"):
        assert abs(result["node_panels"][k][n]["worst"]-prior["summaries"][prior_name][n]["worst"])<1e-13
for n in ("parent","candidate"):
    for b in ("blue","green","red"):
        p=result["node_panels"]["pupil"][n][b]
        center=result["node_panels"]["normal"][n][b]
        ring=result["node_panels"]["eight_ray_ring"][n][b]
        assert abs(p-(center+3*ring)/4)<1e-12
    q=result["node_panels"]["pupil"][n]
    print(n,"BGR",*[f"{q[c]:.8f}" for c in ("blue","green","red")],"worst",q["worst"])

diag = [(k,r) for k,r in data["rows"].items() if k.split("/")[1] in ("45","135","225")]
result["largest_diagonal_closure_residual"] = max(
    (abs(x-1),k,p,x) for k,r in diag for p,x in enumerate(r["closure"]))
result["largest_paired_diagonal_wholecell_discrepancy"] = max(
    (abs((sum(r["quadrants"][p]) if field=="T" else r["reflection"][p]) -
         (sum(data["rows"][k.replace("parent","candidate")]["quadrants"][p]) if field=="T" else
          data["rows"][k.replace("parent","candidate")]["reflection"][p])),k,p,field)
    for k,r in diag if k.endswith("/parent") for p in (0,1) for field in ("T","R"))
theta_rim=math.degrees(math.asin(math.sqrt(1.5)*math.sin(math.radians(8))))
rimfile=args.rim
if rimfile.is_file():
    rim=json.loads(rimfile.read_text())
    if rim["status"]=="complete":
        assert len(rim["rows"]) == 4 and rim["protocol_sha256"] == digest(here/"rim-protocol.json")
        assert rim["cardinal_reference_sha256"] == digest(base)
        rp={"normal":{},"8deg_cardinals":{},"rim":{},"rim_directional":{}}
        for n in ("parent","candidate"):
            vals=[]
            for az in (0,180):
                record=rim["rows"][f"{theta_rim}/{az}/667/{n}"]
                assert record["valid"] and all(abs(x-1)<=.01 for x in record["closure"])
                v=mean(q[3] for q in record["quadrants"])
                rp["rim_directional"].setdefault(str(az),{})[n]=v
                vals.append(v)
            rp["rim"][n]=mean(vals)
            rp["8deg_cardinals"][n]=result["node_panels"]["cardinal_ring"][n]["per_wavelength"][667]
            rp["normal"][n]=result["node_panels"]["normal"][n]["per_wavelength"][667]
        result["rim_667nm_red"]=rp

for k,x in result["node_panels"].items():
    print(k, "parent", x["parent"]["worst"], "candidate", x["candidate"]["worst"], "gain pp",x["gain_pp"])
for k,x in result["nodes"].items():
    print("direction",k,"gain pp",x["gain_pp"])
if "rim_667nm_red" in result:
    for k,z in result["rim_667nm_red"]["rim_directional"].items():
        print("667nm rim direction",k,"pp gain",100*(z["candidate"]-z["parent"]))
    pair=result["rim_667nm_red"]["rim"]
    print("667nm rim pair gain pp",100*(pair["candidate"]-pair["parent"]))
print("max diagonal |R+T-1|",result["largest_diagonal_closure_residual"])
if args.out:
    args.out.write_text(json.dumps(result,indent=2)+"\n")

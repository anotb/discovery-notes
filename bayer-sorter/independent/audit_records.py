"""Read every invrs Bayer archive file with the standard library and audit the stored limits."""
import argparse
import base64
import hashlib
import json
from pathlib import Path
import struct

HERE=Path(__file__).resolve().parent
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument("--archive",type=Path,default=HERE/"leaderboard")
parser.add_argument("--out",type=Path,default=HERE/"archive-audit.json")
args=parser.parse_args()
TABLE=args.archive/"challenges/bayer_sorter/leaderboard.txt"


def unbox(obj):
    node=obj[1]["array"][1]
    return node,base64.b64decode(node["bytes"])


def scalar(obj):
    node,raw=unbox(obj)
    assert node["shape"]==[] and node["dtype"]=="float32"
    return struct.unpack("<f",raw)[0]


def main():
    rows=[]
    for line in TABLE.read_text().splitlines():
        value=dict(e.split("=",1) for e in line.split(", "))
        f=args.archive/value["path"]
        val=json.loads(f.read_bytes())
        d,raw=unbox(val["density_metasurface"])
        n,m=d["shape"];bits=[x[0] for x in struct.iter_unpack("<f",raw)]
        assert n==m==200 and set(bits)=={0.,1.}
        z=scalar(val["offset_monitor_substrate"]);h=scalar(val["thickness_metasurface"])
        rows.append(dict(id=f.stem,score=float(value["eval_metric"]),w_nm=10*float(value["minimum_width"]),
                     s_nm=10*float(value["minimum_spacing"]),z_um=z,h_um=h,
                     z_bounds=[val["offset_monitor_substrate"][1][s] for s in ["lower_bound","upper_bound"]],
                     score_rgb=[float(value[f"efficiency_{color}_mean"]) for color in ["red","green","blue"]],
                     solid_fraction=sum(bits)/len(bits),diagonal=all(bits[i*n+j]==bits[j*n+i] for i in range(n) for j in range(i)),
                     strict_z=2.-1e-6<=z<=2.5+1e-6, strict_h=.4-1e-6<=h<=.8+1e-6,
                     repository_sha256=hashlib.sha256(f.read_bytes().replace(b"\r\n", b"\n")).hexdigest()))
    rows.sort(key=lambda x:-x["score"])
    summary={}
    for floor in [60,80,100,120]:
        for strict in (False,True):
            valid=[r for r in rows if min(r["w_nm"],r["s_nm"])>=floor and (not strict or r["strict_z"] and r["strict_h"])]
            summary[f"{floor}nm-{'within_default_bounds' if strict else 'archived'}"]={
                "n":len(valid),"highest":valid[0] if valid else None}
    report={"solutions":rows,"best_by_floor":summary}
    args.out.write_text(json.dumps(report,indent=2)+"\n")
    for r in rows:print(f"{r['score']:.9f} w/s={r['w_nm']:.0f}/{r['s_nm']:.0f} h={r['h_um']:.6f} z={r['z_um']:.6f} {r['z_bounds']} valid={r['strict_z'] and r['strict_h']} diag={r['diagonal']} {r['id'][17:25]}")


if __name__=="__main__":main()

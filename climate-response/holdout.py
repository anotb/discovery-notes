"""Compare the frozen feasible ranges with the two held-out simulation periods."""

import argparse
from collections import Counter
import json
from pathlib import Path
from statistics import median

from source.longrun_source import annual_anomalies

HERE = Path(__file__).resolve().parent


def extrapolations(y, j):
    last = y[-1] - y[-2]
    previous = y[-2] - y[-3]
    n = j - 5
    out = {"persistence": y[-1], "linear": y[-1] + (n+0.5)*last, "exponential": None}
    if previous > 0 and 0 < last < previous:
        r = last/previous
        out["exponential"] = y[-1] + last * (sum(r**k for k in range(1,n+1)) + r**(n+1)/2)
    return out


def score():
    inputs=json.loads((HERE/"spectra.json").read_bytes())["first_six"]
    early=annual_anomalies(end_year=150)
    for name,values in early.items():
        assert inputs[name]==[int(round(10000*float(v.mean()))) for v in values.reshape(6,25)]
    targets={j:annual_anomalies(start_year=25*j+1,end_year=25*(j+2)) for j in (22,38)}
    out=[]
    for frozen in json.loads((HERE/"early-bounds.json").read_bytes()):
        name,j=frozen["model"],frozen["j"]
        truth=float(targets[j][name].mean())
        projections=extrapolations([v/10000 for v in inputs[name]],j)
        record=dict(**frozen,observed=truth,point_predictions=projections)
        if "low" not in frozen:
            record["classification"]="infeasible"
        elif truth < frozen["low"][0] or truth > frozen["high"][1]:
            record["classification"]="outside"
        elif frozen["low"][1] <= truth <= frozen["high"][0]:
            record["classification"]="inside"
        else:
            record["classification"]="indeterminate"
        out.append(record)
    return out


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write",action="store_true")
    args=parser.parse_args()
    data=score()
    path=HERE/"holdout.json"
    if args.write:
        path.write_text(json.dumps(data,indent=2)+"\n",encoding="utf-8")
    else:
        assert data==json.loads(path.read_bytes())
    for j in (22,38):
        for eps,domain in ((.05,"all"),(.1,"all"),(.2,"all"),(.1,"finite")):
            selected=[r for r in data if (r["j"],r["epsilon"],r["domain"])==(j,eps,domain)]
            feasible=[r for r in selected if "low" in r]
            widths=[r["high"][0]-r["low"][1] for r in feasible]
            print(j,eps,domain,dict(Counter(r["classification"] for r in selected)),
                  "median attainable width",round(median(widths),4),"wider than 1K",sum(v>1 for v in widths))
        rows=[r for r in data if (r["j"],r["epsilon"],r["domain"])==(j,.1,"all")]
        for k in ("persistence","linear","exponential"):
            errors=[abs(r["point_predictions"][k]-r["observed"]) for r in rows if r["point_predictions"][k] is not None]
            print(k,"median absolute error",round(median(errors),4),"on",len(errors),"models")
        for r in rows:
            print(r["model"],round(r["observed"],4),r["classification"])


if __name__=="__main__":
    main()

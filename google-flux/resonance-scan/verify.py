"""Recompute all field contrasts and reproduce the original local observable."""
import argparse
import gzip
import hashlib
import json
import math
from pathlib import Path
import statistics

HERE = Path(__file__).resolve().parent
FIELDS = (1, 1.4, 1.8, 2.2, 2.6, 3)
COEFFICIENTS = {1: -.5, 1.8: .5, 2.2: .5, 3: -.5}
ARMS = {"string": [("wala+string", 1)], "vacuum": [("wala+no_string", 1)],
        "string_minus_vacuum": [("wala+string", 1), ("wala+no_string", -1)]}
EVENTS = {
    "connected": lambda g: bool(g & 1),
    "original": lambda g: bool(g & 2),
    "A1": lambda g: bool(g & 4),
    "A2": lambda g: bool(g & 8),
    "A1_with_route": lambda g: (g & 5) == 5,
    "A1_without_route": lambda g: (g & 5) == 4,
}


def t975(df):
    """Invert the Student t CDF by bisection and composite Simpson integration."""
    normalizer = math.exp(math.lgamma((df + 1) / 2) - math.lgamma(df / 2)) / math.sqrt(df * math.pi)
    def cdf(x):
        step = x / 128
        density = [normalizer * math.exp(-.5 * (df + 1) * math.log1p((j * step)**2 / df))
                   for j in range(129)]
        return .5 + step/3*(density[0] + density[-1] + 4*sum(density[1:-1:2]) + 2*sum(density[2:-1:2]))
    low, high = 1., 4.
    for _ in range(37):
        mid = (low + high) / 2
        if cdf(mid) < .975:
            low = mid
        else:
            high = mid
    return (low + high) / 2


def contrast(parts):
    value = sum(weight * mean for weight, (mean, _) in parts)
    variances = [(weight * se)**2 for weight, (_, se) in parts]
    variance = sum(variances)
    df = variance**2 / sum(v*v/29 for v in variances)
    margin = t975(df) * math.sqrt(variance)
    # Sum of SEs bounds the SE over correlations *between* the condition estimates.
    extreme_margin = t975(29) * sum(math.sqrt(v) for v in variances)
    return {"estimate": value, "welch_95": [value-margin,value+margin],
            "correlation_sensitivity_t29": [value-extreme_margin, value+extreme_margin]}


def analyze():
    with gzip.open(HERE / "counts.json.gz", "rt", encoding="utf8") as f:
        data = json.load(f)
    assert len(data) == 36
    rows = []
    stats = {}
    maximum_error = 0.
    for record in data:
        arm, coupling, field = (record[k] for k in ("arm","coupling","he"))
        assert (record["Je"],record["Jm"],record["step"],record["dt"]) == (1.,1.,10,.2)
        assert len(record["blocks"]) == 30
        row = {"arm":arm,"coupling":coupling,"he":field}
        for block in record["blocks"]:
            assert len(block) == 2 and all(len(bins) == 16 for bins in block)
            assert all(isinstance(x,int) and x>=y>=0 for x,y in zip(*block))
            assert sum(block[0]) == 607390
            assert all(bins[g] == 0 for bins in block for g in range(16) if (g & 3) == 2)
        for selection, name in enumerate(("all","selected")):
            bins = [block[selection] for block in record["blocks"]]
            row[name] = {"shots": sum(sum(b) for b in bins)}
            for event, indicator in EVENTS.items():
                rates = [sum(n for g,n in enumerate(b) if indicator(g))/sum(b) for b in bins]
                m, se = statistics.mean(rates), statistics.stdev(rates)/math.sqrt(30)
                stats[arm,coupling,field,name,event] = (m,se)
                row[name][event] = m
        if arm=="wala+string":
            maximum_error=max(maximum_error,abs(record["published_A1"]-row["selected"]["A1"]))
        rows.append(row)
    assert len(stats) == 36*2*len(EVENTS)
    assert maximum_error < 1e-12
    assert sum(r['all']['shots'] for r in rows)==655981200
    assert sum(r['selected']['shots'] for r in rows)==195210
    results=[]
    for label,arms in ARMS.items():
        for coupling in (.25,.5):
            for name in ("all","selected"):
                for event in EVENTS:
                    sign = -1 if event in ("connected","original") else 1
                    parts = [(aw*lw*fw*sign,stats[arm,l,h,name,event]) for arm,aw in arms
                             for l,lw in [(coupling,1),(0,-1)] for h,fw in COEFFICIENTS.items()]
                    result=contrast(parts)
                    results.append(dict(arm=label,coupling=coupling,selection=name,event=event,**result))
    return {"maximum_A1_error":maximum_error,"rows":rows,"contrasts":results}


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output",type=Path,help="write all field cells and contrasts")
    args=ap.parse_args()
    result=analyze()
    print("Reproduced all 18 published A1 values; largest absolute error:",result["maximum_A1_error"])
    for r in result["contrasts"]:
        if r["event"]=="connected" and r["selection"]=="selected":
            print(r["arm"],r["coupling"],"loss contrast and 95% interval (percentage points):",
                  *(f"{v*100:.4f}" for v in [r["estimate"],*r["welch_95"]]))
    if args.output:
        args.output.write_text(json.dumps(result,indent=2)+"\n",encoding="utf8")

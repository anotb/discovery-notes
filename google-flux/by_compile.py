"""Equal-compiled-circuit means for the Fig. 5b/c flux-snapshot analysis."""
import argparse
import json
import os
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np
from scipy.stats import t as student

from score import EDGES, LINK_IDS, graph_events, product_distribution


def summarize(values):
    x = np.asarray(values, dtype=float)
    n = len(x)
    mean = x.mean()
    se = x.std(ddof=1)/np.sqrt(n)
    width = student.ppf(0.975,n-1)*se
    return {"mean": float(mean),"se_across_compilations": float(se),
            "t95": [float(mean-width), float(mean+width)]}


def weighted_counts(ids, counts, events, bits):
    n = int(counts.sum())
    assert n > 0
    w = counts / n
    rates = w @ bits[ids]
    product = product_distribution(rates)
    measured = {key: float(counts[mask[ids]].sum()/n) for key, mask in events.items()}
    model = {f"product_{key}": float(product[mask].sum()) for key, mask in events.items()}
    # Two internal sites (14, 10 in the published qubit map), unaffected by exterior links.
    sites = [("A1",14,(9,13,19)),("A2",10,(5,11,15))]
    vertices = {}
    for name, _, links in sites:
        places = [LINK_IDS.index(q) for q in links]
        vertices[name] = float(w @ np.logical_xor.reduce(bits[ids][:,places],axis=1))
    return {**measured, **model, **vertices, "excess": measured["connected"]-model["product_connected"]}


def process(path, bits, events):
    meta = json.loads(path.with_suffix("").with_suffix(".hist.json").read_text())
    assert meta["link_ids"] == LINK_IDS
    rows = []
    with np.load(path,allow_pickle=False) as z:
        ptr, ids, counts = z["indptr"], z["indices"], z["counts"]
        before, after = z["shots_before"], z["shots_after"]
        assert len(ptr)==len(meta["conditions"])*30+1 and ptr[-1]==len(ids)==len(counts)
        for condition in meta["conditions"]:
            i = condition["row"]
            records = []
            for j in range(30):
                low,high = ptr[30*i+j:30*i+j+2]
                c = counts[low:high]
                assert c.sum()==after[i,j]
                rec = weighted_counts(ids[low:high],c,events,bits)
                rec.update(block=j, shots_before=int(before[i,j]), shots_after=int(after[i,j]))
                records.append(rec)
            assert sum(r["shots_after"] for r in records)==condition["shots_after"]
            metrics = {k:summarize([r[k] for r in records]) for k in rec if k not in
                       ("block","shots_before","shots_after")}
            rows.append({**{k:condition[k] for k in ("Je","Jm","he","lambda","dt","initial_state","step")},
                         "shots_before":condition["shots_before"],"shots_after":condition["shots_after"],
                         "compiled_mean":metrics,"blocks":records})
    return rows


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("blocks",type=Path,nargs="+")
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    bits, events = graph_events()
    rows = []
    for path in args.blocks:
        rows.extend(process(path,bits,events))
    args.output.write_text(json.dumps({"rows":rows},separators=(",",":"))+"\n",encoding="utf-8")
    for row in rows:
        if row["step"] in (0,9):
            keys=("connected","original","straight","product_connected","excess","A1","A2")
            print(row["initial_state"],row["lambda"],row["step"],
                  " ".join(f"{k}={row['compiled_mean'][k]['mean']:.6f}" for k in keys))

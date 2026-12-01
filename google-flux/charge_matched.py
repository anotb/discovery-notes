"""Randomize the route at fixed vertex parities and total occupied-link count."""
import argparse
import json
from pathlib import Path

import numpy as np

from by_compile import summarize
from score import EDGES, LINK_IDS, graph_events


def conditional_tables(bits, events):
    charge = np.zeros(len(bits), dtype=np.uint16)
    for edge, (_, u, v) in enumerate(EDGES):
        charge ^= bits[:, edge].astype(np.uint16) * ((1 << u) | (1 << v))
    assert np.all(np.bitwise_count(charge) % 2 == 0)
    syndromes = np.unique(charge, return_counts=True)
    assert len(syndromes[0]) == 2048 and np.all(syndromes[1] == 64)
    length = bits.sum(axis=1, dtype=np.int32)
    raw_group = charge.astype(np.int32)*18 + length
    groups, index, count = np.unique(raw_group, return_inverse=True, return_counts=True)
    n_conn = np.bincount(index,weights=events["connected"],minlength=len(groups)).astype(int)
    n_orig = np.bincount(index,weights=events["original"],minlength=len(groups)).astype(int)
    may_change = (n_conn > 0) & (n_conn < count)
    return {"connected": n_conn[index]/count[index], "original": n_orig[index]/count[index],
            "can_change": may_change[index], "multiplicity": count[index],
            "n_classes":len(groups), "ambiguous_classes":int(may_change.sum())}


def compute(path, null, events):
    meta=json.loads(path.with_suffix("").with_suffix(".hist.json").read_text())
    assert meta["link_ids"] == LINK_IDS
    out=[]
    with np.load(path,allow_pickle=False) as z:
        ptr, ids, weights = z["indptr"], z["indices"], z["counts"]
        for config in meta["conditions"]:
            blocks=[]
            for j in range(30):
                i=30*config["row"]+j
                lo,hi=ptr[i:i+2]
                mask=ids[lo:hi]
                count=weights[lo:hi]
                assert count.sum()==z["shots_after"][config["row"],j] and count.sum()>0
                p=count/count.sum()
                connected=p @ events["connected"][mask]
                expected=p @ null["connected"][mask]
                original=p @ events["original"][mask]
                original_expected=p @ null["original"][mask]
                blocks.append(dict(connected=float(connected), matched=float(expected),
                                   difference=float(connected-expected),
                                   expected_original=float(original_expected),
                                   original=float(original), original_difference=float(original-original_expected),
                                   ambiguous=float(p @ null["can_change"][mask])))
            out.append({**{k:config[k] for k in ("initial_state","lambda","step")},
                        "summary":{k:summarize([b[k] for b in blocks]) for k in blocks[0]},
                        "blocks":blocks})
    return out


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("data",type=Path)
    ap.add_argument("--output",type=Path,required=True)
    args=ap.parse_args()
    bits, events=graph_events()
    null=conditional_tables(bits,events)
    rows=[]
    for name in sorted(args.data.glob("*.batches.npz")):
        rows.extend(compute(name,null,events))
    assert len(rows)==60
    result={"classes":null["n_classes"],"ambiguous_classes":null["ambiguous_classes"],"rows":rows}
    args.output.write_text(json.dumps(result,separators=(",",":"))+"\n",encoding="utf8")
    print("Classes",result["classes"],"ambiguous",result["ambiguous_classes"])
    for r in rows:
        if r["step"] in (0,9):
            print(r["initial_state"],r["lambda"],r["step"],
                  *(f"{k}={r['summary'][k]['mean']:.5f}" for k in ("connected","matched","difference","ambiguous")))

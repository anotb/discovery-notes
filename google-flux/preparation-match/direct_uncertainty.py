"""Across-compilation uncertainty for common-mixture contrasts of unheralded shots."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.stats import t

from direct_match import by_class, group_indices
from score import graph_events


def contrast(blocks_a, blocks_b):
    a, y_a = blocks_a.mean(axis=0)
    b, y_b = blocks_b.mean(axis=0)
    s = a+b
    assert np.all(s > 0)
    w = (a*b/s).sum()
    delta = ((b*y_a-a*y_b)/s).sum()/w
    grad_a = np.array([(-b*(y_a+y_b)-delta*b*b)/(s*s), b/s]) / w
    grad_b = np.array([(a*(y_a+y_b)-delta*a*a)/(s*s), -a/s]) / w
    influence = [np.einsum("bik,ik->b", blocks, grad)
                 for blocks, grad in ((blocks_a, grad_a), (blocks_b, grad_b))]
    def se(values):
        return float(np.std(values,ddof=1)/np.sqrt(len(values)))
    se_a, se_b = map(se,influence)
    # The original public bitstrings include no pairing labels between arms.
    worst_se = se_a + se_b
    critical = t.ppf(.975,29)
    return {"difference":float(delta), "se_a":se_a,"se_b":se_b,
            "unpaired_se":float(np.hypot(se_a,se_b)),
            "conservative_se":worst_se,
            "sensitivity_interval":[float(delta-critical*worst_se),float(delta+critical*worst_se)]}


def load_blocks(path, key, group, conn):
    with np.load(path, allow_pickle=False) as z:
        counts = z[key]
    assert counts.shape == (30,1<<17) and np.min(counts)>=0
    return np.stack([by_class(row,group,conn)/row.sum() for row in counts])


if __name__ == "__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("prepared",type=Path)
    ap.add_argument("control",type=Path)
    ap.add_argument("--key",default="counts")
    ap.add_argument("--output",type=Path,required=True)
    args=ap.parse_args()
    bits,ev=graph_events()
    conn=ev["connected"]
    group,_=group_indices(bits,conn)
    a,b=[load_blocks(p,args.key,group,conn) for p in (args.prepared,args.control)]
    result=contrast(a,b)
    # Explicit reweighting gives an independent derivative check; leave out each
    # whole compilation at fixed remaining weights for a finite-difference check.
    jack=[]
    for swap in (False,True):
        ref = b if swap else a
        diffs=[]
        for j in range(30):
            sample = np.delete(ref,j,axis=0)
            x,y = (a,sample) if swap else (sample,b)
            leave_out=contrast(x,y)["difference"]
            diffs.append(leave_out)
        jack.append(float(np.std(diffs,ddof=1)*29/np.sqrt(30)))
    result["delete_one_jackknife_se"]=jack
    assert all(abs(x-y)<0.1*max(x,y) for x,y in zip(jack,(result["se_a"],result["se_b"]),strict=True))
    assert abs(result["difference"]-.006306)<.000001
    print(json.dumps(result,indent=2))
    args.output.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")

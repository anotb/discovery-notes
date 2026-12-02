"""Post-hoc group-polarity sensitivity; one bit per group estimated on acquisitions 0 and 1."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.stats import binomtest


ANCHOR="neural_network_decoder_even_odd"
CAUSAL="neural_network_decoder"


def calculate(root,results):
    sizes={}
    training={}
    for run in sorted(root.glob("dataset_[01]/d3_*/*/r*")):
        patch,basis,duration=run.relative_to(root).parts[1:]
        key="/".join((patch,basis,duration))
        truth=np.fromfile(run/"obs_flips_actual.b8",np.uint8)
        neural=np.fromfile(run/"decoding_results"/ANCHOR/"obs_flips_predicted.b8",np.uint8)
        assert truth.shape==neural.shape==(50000,) and max(truth)<=1 and max(neural)<=1
        training[key]=training.get(key,0)+int(np.count_nonzero(truth!=neural))
        sizes[key]=sizes.get(key,0)+len(truth)
    assert len(training)==90 and set(sizes.values())=={100000}
    flagged=[k for k in training if training[k]>sizes[k]/2]
    check=json.loads(results.read_text())["rows"]
    out={"training_ranked":sorted(training.items(),key=lambda s:-s[1]),"flagged":flagged}
    for name in (ANCHOR,CAUSAL):
        raw,hybrid,good,bad=0,0,0,0
        for row in check:
            a=row[name]
            flip=row["run"].split("/",1)[1] in flagged
            raw+=50000-a["before"] if flip else a["before"]
            hybrid+=50000-a["after"] if flip else a["after"]
            good+=a["regressions"] if flip else a["rescues"]
            bad+=a["rescues"] if flip else a["regressions"]
        assert raw-hybrid==good-bad
        v=binomtest(good,good+bad)
        ci=v.proportion_ci()
        out[name]=dict(neural=raw,hybrid=hybrid,rescues=good,regressions=bad,net=good-bad,
                       exact_p=v.pvalue,
                       conditional_gain_percentage_points=[(2*y-1)*(good+bad)/45000 for y in ci])
    return out


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path);p.add_argument("independent_test_counts",type=Path)
    p.add_argument("--out",type=Path)
    a=p.parse_args();data=calculate(a.root,a.independent_test_counts)
    if a.out:a.out.write_text(json.dumps(data,indent=2)+"\n")
    print("Top two training groups",data["training_ranked"][:2])
    print({k:v for k,v in data.items() if k!="training_ranked"})

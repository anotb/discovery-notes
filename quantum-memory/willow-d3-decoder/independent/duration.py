"""Probe the frozen model's dependence on the reported duration of east-X/20."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from catboost import CatBoostClassifier
from replay import ANCHORS, OTHERS, bitfile, decide


def test(inputs,score_file,rule_file,model_file):
    rule=json.loads(rule_file.read_text())
    assert sha256(model_file.read_bytes()).hexdigest()==rule["model_sha256"]
    model=CatBoostClassifier();model.load_model(str(model_file))
    path=inputs/"dataset_3/d3_east/X/r20"
    score=np.load(score_file)
    dec=path/"decoding_results"
    truth=bitfile(path/"obs_flips_actual.b8")
    votes=np.column_stack([bitfile(dec/m/"obs_flips_predicted.b8") for m in OTHERS])
    out={}
    for m in ANCHORS:
        anchor=bitfile(dec/m/"obs_flips_predicted.b8")
        out[m]={}
        switches={v:decide(anchor,votes,score["scores"],score["counts"],"d3_east","X","r"+str(v),rule,model)
                  for v in (19,20,21)}
        for value,f in switches.items():
            rescues=np.count_nonzero((truth!=anchor)&f)
            regressions=np.count_nonzero((truth==anchor)&f)
            out[m][value]=dict(rescues=int(rescues),regressions=int(regressions),net=int(rescues-regressions),
                changed_from_recorded_duration=int(np.count_nonzero(f!=switches[20])))
    out["duration_splits"]=model.get_borders()[8]
    return out


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for s in ("inputs","score_file","rule_file","model_file"):p.add_argument(s,type=Path)
    p.add_argument("--out",type=Path);a=p.parse_args()
    d=test(a.inputs,a.score_file,a.rule_file,a.model_file)
    if a.out:a.out.write_text(json.dumps(d,indent=2)+"\n")
    print(d)

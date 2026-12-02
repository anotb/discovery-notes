"""Independent replay of a frozen decision rule on the complete d3 test acquisition.

Loads the frozen CatBoost weights without retraining. Rebuilds all four model
posteriors from the original DEMs and all count features from the detector bits.
Writes affected-decision hashes per acquisition condition.
"""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from backward import audit_run, brute, PRIORS
from sample import counts


ANCHORS=["neural_network_decoder_even_odd","neural_network_decoder"]
OTHERS=[*PRIORS,"chromobius_decoder_with_si1000_prior"]


def bitfile(path):
    data=np.fromfile(path,np.uint8)
    assert len(data)==50000 and np.max(data)<=1
    return data


def decide(anchor,votes,post,summary,patch,basis,duration,rule,boost):
    disagreement=votes!=anchor[:,None]
    opposition=np.where(anchor[:,None],post,-post)
    candidate=disagreement.any(axis=1)|(opposition>0).any(axis=1)
    if rule["rule"]=="unchanged":
        return np.zeros(len(anchor),bool)
    if rule["rule"]=="model":
        return opposition[:,0]>rule["threshold"]
    assert rule["rule"]=="boost"
    idx=np.nonzero(candidate)[0]
    fixed=np.tile([int(duration[1:]),int(basis=="Z"),int(patch=="d3_east"),int(patch=="d3_north")],
                  (len(idx),1))
    mat=np.concatenate((disagreement[idx],opposition[idx],fixed,summary[idx]),axis=1).astype("float32")
    prediction=boost.predict_proba(mat,thread_count=3)[:,1]
    flips=np.zeros(len(anchor),bool)
    flips[idx[prediction>rule["threshold"]]]=True
    return flips


def run(args):
    import math
    from catboost import CatBoostClassifier
    brute()
    xp=np
    if args.gpu:import cupy as xp
    rule=json.loads(args.freeze.read_bytes())
    assert sha256(args.model.read_bytes()).hexdigest()==rule["model_sha256"]
    model=CatBoostClassifier()
    model.load_model(str(args.model))
    outputs=[]
    for run in sorted((args.root/"dataset_3").glob("d3_*/*/r*")):
        _,patch,basis,duration=run.relative_to(args.root).parts
        dec=run/"decoding_results"
        others=np.column_stack([bitfile(dec/m/"obs_flips_predicted.b8") for m in OTHERS])
        anchors=[bitfile(dec/m/"obs_flips_predicted.b8") for m in ANCHORS]
        idx=np.arange(50000)
        independent=audit_run(run,idx,xp)
        summaries=counts(run,idx)
        flips=[decide(anchor,others,independent,summaries,patch,basis,duration,rule,model) for anchor in anchors]
        row=dict(run=run.relative_to(args.root).as_posix())
        if args.reference:
            inp=np.load(args.reference/("_".join(run.relative_to(args.root).parts)+".npz"))
            ref=inp["scores"]
            np.testing.assert_array_equal(summaries,inp["counts"])
            diff=np.max(np.abs(ref-independent),axis=0)
            np.testing.assert_allclose(ref,independent,atol=1e-7,rtol=0)
            row["posterior_max_error"]=diff.tolist()
            for anchor,pred in zip(anchors,flips):
                official=decide(anchor,others,ref,inp["counts"],patch,basis,duration,rule,model)
                np.testing.assert_array_equal(official,pred)
        # No source outcome bit is opened before both immutable reversal arrays
        # have been computed for this run.
        truth=bitfile(run/"obs_flips_actual.b8")
        for name,anchor,pred in zip(ANCHORS,anchors,flips):
            wrong=anchor!=truth
            ix=np.flatnonzero(pred).astype("<u4")
            row[name]=dict(rescues=int(np.count_nonzero(pred&wrong)),regressions=int(np.count_nonzero(pred&~wrong)),
                           before=int(wrong.sum()),after=int(np.count_nonzero(wrong^pred)),
                           flips_sha256=sha256(ix.tobytes()).hexdigest())
        row["calibrated_simplex"]=int(np.count_nonzero(others[:,0]!=truth))
        row["calibrated_full_posterior"]=int(np.count_nonzero((independent[:,0]<0)!=truth))
        outputs.append(row)
        if len(outputs)%5==0:print("Verified runs",len(outputs),flush=True)
    assert len(outputs)==90
    out={"shots":4500000}
    for name in ANCHORS:
        out[name]={k:sum(r[name][k] for r in outputs) for k in ("rescues","regressions","before","after")}
    if args.reference:out["max_error"]=np.max([row["posterior_max_error"] for row in outputs],axis=0).tolist()
    print(out,flush=True)
    if args.out:args.out.write_text(json.dumps(dict(total=out,rows=outputs),indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path);p.add_argument("freeze",type=Path);p.add_argument("model",type=Path)
    p.add_argument("--reference",type=Path);p.add_argument("--gpu",action="store_true");p.add_argument("--out",type=Path)
    run(p.parse_args())

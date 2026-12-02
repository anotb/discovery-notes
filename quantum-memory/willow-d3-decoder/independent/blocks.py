"""Sensitivity of paired count differences to input-preparation blocks and run sampling."""
import argparse
import json
from pathlib import Path
import zipfile
from hashlib import sha256

import numpy as np
from catboost import CatBoostClassifier
from replay import decide, bitfile, ANCHORS, OTHERS


def bootstrap(effects,reps=30000):
    # Effects are counts in 5,000-shot preparation blocks, grouped by hardware
    # condition. Resample ten blocks within each run, holding the tested mix of
    # conditions fixed; separately exchange whole 50,000-shot runs.
    rng=np.random.default_rng(77107)
    size,width=effects.shape
    total=[]
    whole=[]
    for _ in range(reps//250):
        counts=rng.multinomial(width,np.ones(width)/width,size=(250,size))
        total.extend((counts*effects).sum(axis=(1,2)))
        pick=rng.integers(0,size,(250,size))
        whole.extend(effects.sum(1)[pick].sum(1))
    return {"net":int(effects.sum()),"runs_positive":int(np.sum(effects.sum(1)>0)),
            "blocks_positive":int(np.sum(effects>0)),
            "resampled_fixed_runs":np.quantile(total,[.025,.975]).tolist(),
            "resampled_whole_runs":np.quantile(whole,[.025,.975]).tolist()}


def run(args):
    rule=json.loads(args.freeze.read_text())
    assert sha256(args.model.read_bytes()).hexdigest()==rule["model_sha256"]
    model=CatBoostClassifier();model.load_model(str(args.model))
    rows=[]
    with zipfile.ZipFile(args.archive) as z:
        for path in sorted((args.root/"dataset_3").glob("d3_*/*/r*")):
            ds,patch,basis,rr=path.relative_to(args.root).parts
            name=path.relative_to(args.root).as_posix()
            rawbits=np.frombuffer(z.read("google_superdense_color_code_d3_d5/"+name+"/sweep_bits.b8"),np.uint8)
            rawbits=rawbits.reshape(10,5000,-1)
            assert np.all(rawbits == rawbits[:,:1,:])
            meters=np.load(args.reference/("_".join([ds,patch,basis,rr])+".npz"))
            post,cts=meters["scores"],meters["counts"]
            dec=path/"decoding_results"
            votes=np.column_stack([bitfile(dec/m/"obs_flips_predicted.b8") for m in OTHERS])
            truth=bitfile(path/"obs_flips_actual.b8")
            row={"run":name}
            for m in ANCHORS:
                anchor=bitfile(dec/m/"obs_flips_predicted.b8")
                mask=decide(anchor,votes,post,cts,patch,basis,rr,rule,model)
                wrong=anchor!=truth
                row[m]=(mask.astype(np.int8)*np.where(wrong,1,-1)).reshape(10,5000).sum(1).tolist()
            rows.append(row)
    flagged=np.array([row["run"].endswith("d3_east/X/r20") for row in rows])
    assert len(rows)==90 and sum(flagged)==1
    out={}
    for m in ANCHORS:
        effects=np.array([r[m] for r in rows])
        calibrated=np.where(flagged[:,None],-effects,effects)
        out[m]={"raw":bootstrap(effects),"calibrated":bootstrap(calibrated),
                "excluding_east_X_20":bootstrap(effects[~flagged])}
    if args.out:args.out.write_text(json.dumps(dict(stats=out,rows=rows),indent=2)+"\n")
    print(json.dumps(out))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for arg in ("root","reference","archive","freeze","model"):p.add_argument(arg,type=Path)
    p.add_argument("--out",type=Path)
    run(p.parse_args())

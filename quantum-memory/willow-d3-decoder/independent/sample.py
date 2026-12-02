"""Reproduce deterministic sample scores and detector-count features."""
import argparse
import json
from pathlib import Path
import numpy as np
from backward import audit_run, brute, model, PRIORS, PATTERN


def counts(path,ids):
    all_coords={}
    for line in (path/"decoding_results"/PRIORS[0]/"error_model.dem").read_text().splitlines():
        if line.startswith("detector("):
            _,coords,target=PATTERN.fullmatch(line).groups()
            _,_,t,kind=map(int,coords.split(","))
            all_coords[int(target[1:])]=(t,kind)
    ticks=sorted({x[0] for x in all_coords.values()})
    data=np.fromfile(path/"detection_events.b8",np.uint8).reshape(50000,-1)[ids]
    table=np.zeros((len(ids),len(ticks),6),np.uint8)
    seen=set()
    for det,(tick,kind) in all_coords.items():
        assert (tick,kind) not in seen
        seen.add((tick,kind))
        table[:,ticks.index(tick),kind]=(data[:,det//8]>>(det%8))&1
    by_check=table.sum(axis=1)
    totals=table.sum(axis=2)
    ls=[by_check,by_check[:,:3].sum(1)[:,None],by_check[:,3:].sum(1)[:,None],
        totals[:,[0,-1]],totals.max(1)[:,None]]
    for offset in (1,2,3,6):
        ls.append((table[:,:-offset]*table[:,offset:]).sum(axis=1))
    return np.column_stack(ls)


def run(root,ref,output,split,shots):
    brute()
    paths=sorted(p for p in root.glob("dataset_*/*/[XZ]/r*") if p.relative_to(root).parts[0] in split
                 and p.name in {"r03","r17","r29"})
    assert len(paths)==len(split)*3*2*3
    rng=np.random.default_rng(481)
    diffs=[]
    for i,path in enumerate(paths):
        ids=rng.choice(50000,shots,replace=False)
        key="_".join(path.relative_to(root).parts)
        ref_data=np.load(ref/(key+".npz"))
        verify=counts(path,ids)
        np.testing.assert_array_equal(verify,ref_data["counts"][ids])
        score=audit_run(path,ids)
        diff=np.max(abs(score-ref_data["scores"][ids]),axis=0)
        np.testing.assert_allclose(score,ref_data["scores"][ids],atol=5e-8,rtol=0)
        diffs.append(diff)
    out=dict(datasets=split,runs=len(paths),shots=shots*len(paths),
             score_max_abs_diff=np.max(diffs,axis=0).tolist(),count_features_equal=True)
    if output:output.write_text(json.dumps(out,indent=2)+"\n")
    print(out)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path);p.add_argument("reference",type=Path)
    p.add_argument("--dataset",nargs="+",default=["dataset_0","dataset_1"])
    p.add_argument("--shots",type=int,default=256);p.add_argument("--out",type=Path)
    a=p.parse_args();run(a.root,a.reference,a.out,a.dataset,a.shots)

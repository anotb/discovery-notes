"""Independent reverse-time decoder for Willow's published d5 colour-code calls.

All kernel operations propagate ordinary nonnegative fault probabilities.
Usage: python backward.py PATH_TO_color_code_distance_5 [--gpu] [--training]
Supply --scores DIR to check frozen whole-shot scores from the forward decoder.
"""
import argparse
from collections import defaultdict
from functools import lru_cache
import json
from pathlib import Path
import re

import numpy as np


FREQUENCY = "tesseract_decoder_with_frequency_calibrated_prior"
SI1000 = "tesseract_decoder_with_si1000_prior"
N = 512
PATTERN = re.compile(r"([a-z_]+)\(([^)]+)\) (.*)")


def read_model(path):
    coords = {}
    faults = []
    for line in path.read_text().splitlines():
        kind, arg, target = PATTERN.fullmatch(line).groups()
        if kind == "detector":
            idx = int(target.removeprefix("D"))
            assert idx not in coords
            coords[idx] = tuple(map(int, arg.split(",")))
        else:
            assert kind == "error"
            p = float(arg)
            assert 0 <= p <= 1
            faults.append((p, target.split()))
    assert set(coords) == set(range(len(coords)))
    last = max(pos[2] for pos in coords.values())
    # Number the retained checks in reverse lexicographic order.
    def check(pos):
        x,y,_,typ = pos
        return x,y,typ
    sites = sorted({check(pos) for pos in coords.values() if pos[2] == last}, reverse=True)
    assert len(sites) == 9
    assert set(sites) == {check(pos) for pos in coords.values() if pos[2] == 0}
    assert len({p[-1] // 3 for p in sites}) == 1
    key = {idx:(pos[2],sites.index(check(pos))) for idx,pos in coords.items() if check(pos) in sites}
    bit = np.empty((last+1,9),dtype=int)
    assert set(key.values()) == {(t,i) for t in range(last+1) for i in range(9)}
    for idx,(t,i) in key.items():
        bit[t,i]=idx
    groups = [defaultdict(list) for _ in range(last+1)]
    for p, targets in faults:
        logical = 0
        kept = []
        for tok in targets:
            if tok == "^":
                continue
            if tok == "L0":
                logical ^= 1
            else:
                assert tok.startswith("D")
                det = int(tok[1:])
                if det in key:
                    kept.append(key[det])
        # Each fault belongs to its LAST retained time. Unobserved logical
        # faults go to the final layer. ^ never splits a physical mechanism.
        time = max((t for t,i in kept),default=last)
        mask = logical << 18
        for t,i in kept:
            assert 0 <= time-t <= 1
            mask ^= 1 << (i + 9*(time-t))
        if mask and p:
            groups[time][mask].append(p)
    blocks=[]
    for group in groups:
        merged=[]
        for mask,ps in sorted(group.items()):
            # Probability of an odd count of identical independent actions.
            odd=0.
            for p in sorted(ps):
                odd = odd*(1-p)+(1-odd)*p
            merged.append((mask,odd))
        blocks.append(tuple(merged))
    return bit, blocks, len(coords)


def posterior_function(xp):
    indices=xp.arange(2*N*N,dtype=xp.int32)
    @lru_cache(maxsize=10)
    def kernels(block):
        # State bits 0:9 are this layer, 9:18 previous layer, 18 logical.
        # Convolve the actual two-point law of each independent mechanism.
        dist=xp.zeros(2*N*N,dtype=xp.float64)
        dist[0]=1.
        for action,p in block:
            dist=(1-p)*dist+p*dist[indices ^ action]
        assert abs(float(dist.sum())-1)<5e-13
        # Row = observed block parity at present, col = carry to the past.
        return tuple(xp.ascontiguousarray(x.T) for x in dist.reshape(2,N,N))

    def posterior(obs, blocks):
        n=len(obs)
        even=xp.zeros((n,N)); even[:,0]=1
        odd=xp.zeros_like(even)
        masks=xp.arange(N)[None,:]
        row=xp.arange(n)[:,None]
        for t in reversed(range(len(blocks))):
            u,v=kernels(blocks[t])
            index=masks ^ xp.asarray(obs[:,t,None])
            a,b=even[row,index],odd[row,index]
            even=a@u+b@v
            odd=a@v+b@u
            normalization=(even+odd).sum(axis=1)
            assert float(normalization.min())>0
            even/=normalization[:,None]
            odd/=normalization[:,None]
        assert float((even[:,1:]+odd[:,1:]).sum())==0
        result=even[:,0]-odd[:,0]
        return result if xp is np else xp.asnumpy(result)
    return posterior


def labels(path):
    v=np.fromfile(path,np.uint8)
    assert len(v)==10000 and max(v)<=1
    return v


def run(args):
    xp=np
    if args.gpu:
        import cupy as xp
    predict=posterior_function(xp)
    cal="traditional_calibration" if args.training else "traditional_calibration_and_rl_fine_tuning"
    rows=[]
    levels=(0,.01,.025,.05,.1,.2,.3,.5,.75,2.)
    net=np.zeros((2,len(levels)),dtype=np.int64)
    for path in sorted((args.root/cal).glob("[XZ]/r*")):
        basis,name=path.parent.name,path.name
        f,s=(labels(path/"decoding_results"/method/"obs_flips_predicted.b8") for method in (FREQUENCY,SI1000))
        disputed=np.flatnonzero(f!=s)
        pick=np.arange(len(f)) if args.all_shots else disputed
        bits,blocks,count=read_model(path/"decoding_results"/FREQUENCY/"error_model.dem")
        meta=json.loads((path/"metadata.json").read_text())
        assert meta["rounds"]+1==len(blocks) and meta["basis"]==basis and meta["shots"]==len(f)
        packed=np.fromfile(path/"detection_events.b8",np.uint8).reshape(len(f),-1)
        assert packed.shape[1]==(count+7)//8
        # Decode b8 directly with byte indexing and little-endian bit shifts.
        data=(packed[pick][:,bits//8] >> (bits%8)) & 1
        obs=data @ (1<<np.arange(9))
        mean=np.concatenate([predict(obs[i:i+1024],blocks) for i in range(0,len(pick),1024)])
        score=np.where(f[pick],mean,-mean)
        maximum_difference=None
        if args.scores is not None:
            reference=np.load(args.scores/cal/basis/(name+".npz"))
            assert np.array_equal(reference["idx"],np.arange(len(f)))
            expected=reference["score"][pick]
            maximum_difference=float(np.max(np.abs(score-expected)))
            np.testing.assert_allclose(score,expected,atol=1.e-7,rtol=0)
            assert np.array_equal(score>.5,expected>.5)
        flip=np.zeros(len(f),bool)
        flip[pick]=(score>.5) & (f[pick]!=s[pick])
        logical=labels(path/"obs_flips_actual.b8")
        before=f!=logical
        if args.training:
            selected=f[pick]!=s[pick]
            for j,threshold in enumerate(levels):
                correctable=score>threshold
                for kind,group in enumerate((selected,~selected)):
                    net[kind,j]+=np.where(before[pick],1,-1)[group & correctable].sum()
        gain=int((flip & before).sum())
        loss=int((flip & ~before).sum())
        row=dict(basis=basis,rounds=meta["rounds"],shots=len(f),disputed=len(disputed),
                 errors=int(before.sum()),si_errors=int((s!=logical).sum()),gain=gain,loss=loss,
                 after=int(np.count_nonzero((f ^ flip)!=logical)),max_score_difference=maximum_difference)
        if args.all_shots:
            row["standalone"]=int(np.count_nonzero((mean<0)!=logical))
        rows.append(row)
        print(basis,name,gain,loss,maximum_difference,flush=True)
    assert len(rows)==24
    out={k:sum(row[k] for row in rows) for k in ["shots","disputed","errors","si_errors","gain","loss","after"]}
    if args.all_shots:
        out["standalone"]=sum(row["standalone"] for row in rows)
    if args.training:
        out["training_disagreement_gains"]=net[0].tolist()
        out["selected_disagreement_threshold"]=max(zip(net[0].tolist(),levels))[1]
        if args.all_shots:
            out["training_agreement_gains"]=net[1].tolist()
            out["selected_agreement_threshold"]=max(zip(net[1].tolist(),levels))[1]
    print(json.dumps(out),flush=True)
    if args.out:
        args.out.write_text(json.dumps(dict(counts=out,runs=rows),indent=2)+"\n")


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path); p.add_argument("--out",type=Path)
    p.add_argument("--scores",type=Path); p.add_argument("--gpu",action="store_true")
    p.add_argument("--all-shots",action="store_true"); p.add_argument("--training",action="store_true")
    run(p.parse_args())

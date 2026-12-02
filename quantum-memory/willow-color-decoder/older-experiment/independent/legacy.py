"""Reverse-time independent replay on the four distance-five 2025 acquisitions."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import numpy as np

from backward import read_model, posterior_function

FREQ="simplex_decoder_with_frequency_calibrated_prior"
SI="simplex_decoder_with_si1000_prior"
NN="neural_network_decoder_even_odd"


def run(args):
    xp=np
    if args.gpu:
        import cupy as xp
    posterior=posterior_function(xp)
    rows=[]
    for path in sorted(args.root.glob("dataset_*/d5/[XZ]/r*")):
        meta=json.loads((path/"metadata.json").read_text())
        ds,_,basis,name=path.relative_to(args.root).parts
        dec=path/"decoding_results"
        freq,si,neural=[np.fromfile(dec/m/"obs_flips_predicted.b8",np.uint8) for m in (FREQ,SI,NN)]
        assert all(v.shape==(50000,) and v.max()<=1 for v in (freq,si,neural))
        assert (meta["basis"],meta["shots"],meta["rounds"])==(basis,50000,int(name[1:]))
        mask=np.flatnonzero(freq!=si)
        bits,blocks,n=read_model(dec/FREQ/"error_model.dem",moving_checks=True)
        assert len(bits)==int(name[1:])+1
        raw=np.fromfile(path/"detection_events.b8",np.uint8).reshape(len(freq),(n+7)//8)
        obs=((raw[mask][:,bits//8]>>(bits%8))&1)@(1<<np.arange(9))
        # Summing in sign-separated ordinary probabilities avoids cancellation
        # when building each block's latent fault probabilities.
        mean=np.concatenate([posterior(obs[i:i+1024],blocks) for i in range(0,len(mask),1024)])
        score=np.where(freq[mask],mean,-mean)
        local=mask[score>.5].astype("<u4")
        if args.picks:
            expected=np.load(args.picks/("_".join([ds,"d5",basis,name])+".npy"))
            np.testing.assert_array_equal(local,expected)
        truth=np.fromfile(path/"obs_flips_actual.b8",np.uint8)
        assert truth.shape==freq.shape and truth.max()<=1
        good=int(np.count_nonzero(freq[local]!=truth[local]))
        bad=len(local)-good
        before=int(np.count_nonzero(freq!=truth))
        rows.append(dict(run=f"{ds}/d5/{basis}/{name}",shots=len(freq),disagreed=len(mask),
                         gain=good,loss=bad,before=before,after=before-good+bad,
                         si_errors=int(np.count_nonzero(si!=truth)),nn_errors=int(np.count_nonzero(neural!=truth)),
                         threshold_gap=float(np.min(np.abs(score-.5))),flip_sha=sha256(local.tobytes()).hexdigest()))
        if len(rows)%10==0:
            print(len(rows),rows[-1]["run"],flush=True)
    assert len(rows)==120
    totals={key:sum(row[key] for row in rows) for key in
            ("shots","disagreed","gain","loss","before","after","si_errors","nn_errors")}
    totals["threshold_gap"]=min(row["threshold_gap"] for row in rows)
    print(totals,flush=True)
    if args.out:
        args.out.write_text(json.dumps(dict(counts=totals,runs=rows),indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path); p.add_argument("--gpu",action="store_true")
    p.add_argument("--picks",type=Path); p.add_argument("--out",type=Path)
    run(p.parse_args())

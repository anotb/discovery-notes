"""Replay frozen threshold selection and paired scores from shot-level decisions."""
import json
from pathlib import Path
import numpy as np
from scipy.stats import binomtest

HERE = Path(__file__).resolve().parent
GRID = (0, .01, .025, .05, .1, .2, .3, .5, .75, 2)


def unpack(record):
    truth, calibrated, si = ((record >> bit) & 1 for bit in range(3))
    return calibrated != truth, si != truth, record >> 3


def counts(record, cutoff, agree_cutoff=2):
    base, si, count = unpack(record)
    differ = base != si
    switch = np.where(differ, count > GRID.index(cutoff), count > GRID.index(agree_cutoff))
    fixes = int(np.sum(base & switch))
    losses = int(np.sum(~base & switch))
    standalone = int(np.sum(base ^ (count > 0)))
    return dict(shots=len(base), calibrated=int(base.sum()), si=int(si.sum()),
                disputed=int(differ.sum()), rescues=fixes, regressions=losses,
                errors=int(base.sum())-fixes+losses, standalone=standalone)


def main():
    with np.load(HERE/"shots.npz") as data:
        assert len(data.files) == 48
        splits = {k: [n for n in sorted(data.files) if n.startswith(k+"_")] for k in ("traditional", "tuned")}
        for names in splits.values():
            assert len(names)==24 and all(data[n].shape==(10000,) and data[n].dtype==np.uint8 for n in names)
        training = np.concatenate([data[n] for n in splits["traditional"]])
        f, s, buckets = unpack(training)
        def gain(eligible, cutoff):
            switch = eligible & (buckets > GRID.index(cutoff))
            return int(np.sum(f & switch)) - int(np.sum(~f & switch))
        dis = max(GRID,key=lambda h:(gain(f!=s,h),h))
        agree = max(GRID,key=lambda h:(gain(f==s,h),h))
        frozen=json.loads((HERE/"frozen-rule.json").read_text())
        assert (dis,agree) == (frozen["threshold_disagree"],frozen["threshold_agree"]) == (.5,2)
        for h in GRID:
            assert gain(f!=s,h)==frozen["traditional_net_disagree"][str(h)]
            assert gain(f==s,h)==frozen["traditional_net_agree"][str(h)]
        rows = {n:counts(data[n],dis,agree) for n in splits["tuned"]}
        held = np.concatenate([data[n] for n in splits["tuned"]])
        result=counts(held,dis,agree)
        assert result == dict(shots=240000,calibrated=44781,si=48580,disputed=26753,
                              rescues=1546,regressions=1365,errors=44600,standalone=56106)
        assert counts(held,0)["errors"]==45283
        assert counts(training,dis,agree)["errors"]==56951
    trial=binomtest(result["rescues"],result["rescues"]+result["regressions"])
    ci=trial.proportion_ci()
    delta={k:r["rescues"]-r["regressions"] for k,r in rows.items()}
    basis={b:sum(v for k,v in delta.items() if "_"+b+"_" in k) for b in ("X","Z")}
    assert basis=={"X":64,"Z":117}
    assert sum(v>0 for v in delta.values())==20
    keep=[181-d for d in delta.values()]
    assert (min(keep),max(keep))==(158,197)
    print("Traditional thresholds (disagree, agree):",dis,agree)
    print("Held-out counts:",result)
    print("Net rescues by basis:",basis,"and by run:",delta)
    print("Paired exact two-sided p:",trial.pvalue, "conditional rescue-fraction 95% interval:",tuple(ci))
    print("Omitting any one run leaves",min(keep),"to",max(keep),"net rescues.")


if __name__=="__main__":
    main()

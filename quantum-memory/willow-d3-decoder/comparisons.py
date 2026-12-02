"""Two training-only comparators and the finite hard-vote lookup ceiling."""
import argparse
import json
from collections import defaultdict
from pathlib import Path
from zipfile import ZipFile
import numpy as np
from scipy.stats import binomtest
from get import BASE,NN,NNOUT,FR,SI,RL

HERE=Path(__file__).resolve().parent
HARD=(FR,SI,RL,'chromobius_decoder_with_si1000_prior')


def pattern(votes,anchor):
    # Each of four bits is one decoder's disagreement with the anchor.
    return votes^(15*anchor)


def source_training(path):
    counts=defaultdict(lambda:np.zeros((2,16),int))
    with ZipFile(path) as z:
        for f in z.namelist():
            pieces=f.split('/')
            if len(pieces)!=6 or pieces[0]!=BASE or pieces[1] not in ('dataset_0','dataset_1') or not pieces[2].startswith('d3_') or pieces[-1]!='obs_flips_actual.b8':continue
            run='/'.join(pieces[:-1])
            def load(n):
                a=np.frombuffer(z.read(run+'/'+n),np.uint8)
                assert a.shape==(50000,) and a.max()<=1
                return a
            def decision(d):return load(f'decoding_results/{d}/obs_flips_predicted.b8')
            y=load('obs_flips_actual.b8');anchor=decision(NN)
            votes=sum(decision(d)<<k for k,d in enumerate(HARD))
            code=pattern(votes,anchor);key='/'.join(pieces[2:5])
            counts[key][0]+=np.bincount(code,weights=y!=anchor,minlength=16).astype(int)
            counts[key][1]+=np.bincount(code,minlength=16)
    return {k:ab.tolist() for k,ab in counts.items()}


def check(training):
    flagged={k for k,v in training.items() if 2*sum(v[0])>sum(v[1])}
    assert flagged=={'d3_east/X/r20'}
    assert sorted([sum(v[0]) for v in training.values()])[-2:]==[41968,64757]
    assert all(sum(v[1])==100000 for v in training.values())
    out={}
    with np.load(HERE/'decisions.npz') as dec,np.load(HERE/'hard-votes.npz') as raw:
        assert set(dec)==set(raw) and len(dec.files)==90
        for cohort in ('all','paper','other'):
            for tag,start in ((NN,1),(NNOUT,3)):
                stats=defaultdict(int)
                for k in sorted(dec.files):
                    group=k.split('/',1)[1]
                    if cohort=='paper' and group.endswith(('/r03','/r20')):continue
                    if cohort=='other' and group in flagged:continue
                    record=dec[k];anchor=(record>>start)&1;hybrid=(record>>(start+1))&1
                    y=record&1
                    c=pattern(raw[k],anchor)
                    wrong=anchor!=y
                    hist=np.bincount(c,minlength=16)
                    miss=np.bincount(c,weights=wrong,minlength=16).astype(int)
                    floor=int(np.minimum(miss,hist-miss).sum())
                    # No complement symmetry: allow a separate answer for
                    # each absolute combination, including both neural bits.
                    absolute=(raw[k]<<1)|anchor
                    both=(raw[k]<<2)|(((record>>1)&1)<<1)|((record>>3)&1)
                    for label,code,width in [('absolute_five_floor',absolute,32),('absolute_six_floor',both,64)]:
                        size=np.bincount(code,minlength=width)
                        true=np.bincount(code,weights=y,minlength=width).astype(int)
                        stats[label]+=int(np.minimum(true,size-true).sum())
                    train=np.array(training[group])
                    lookup=anchor^((2*train[0]>train[1])[c])
                    correct_group=group in flagged
                    adj_anchor=anchor^correct_group
                    adj_hybrid=hybrid^correct_group
                    stats['shots']+=len(record)
                    stats['oracle_floor']+=floor
                    for name,v in (('anchor',anchor),('hybrid',hybrid),('hard_lookup',lookup),('polarity_anchor',adj_anchor),('polarity_hybrid',adj_hybrid)):
                        stats[name]+=int((v!=y).sum())
                    for pair,a,b in [('polarity',adj_anchor,adj_hybrid),('lookup_vs_raw',lookup,hybrid),('lookup_vs_adjusted',lookup,adj_hybrid)]:
                        stats[pair+'_fix']+=int(((a!=y)&(b==y)).sum())
                        stats[pair+'_regress']+=int(((a==y)&(b!=y)).sum())
                out[cohort,tag]=dict(stats)
                print(cohort,tag,{s:stats[s] for s in ('anchor','hybrid','hard_lookup','polarity_anchor','polarity_hybrid','oracle_floor','absolute_five_floor','absolute_six_floor')})
                for pair in ('polarity','lookup_vs_raw','lookup_vs_adjusted'):
                    g,b=stats[pair+'_fix'],stats[pair+'_regress'];res=binomtest(g,g+b)
                    print(' ',pair,'rescues/regressions',g,b,'paired p',res.pvalue)
    assert (out['all',NN]['hard_lookup'],out['all',NNOUT]['hard_lookup'])==(930668,925674)
    assert (out['all',NN]['polarity_hybrid'],out['all',NNOUT]['polarity_hybrid'])==(927030,923352)
    assert (out['paper',NN]['absolute_five_floor'],out['paper',NNOUT]['absolute_five_floor'])==(831466,827527)
    assert (out['all',NN]['absolute_five_floor'],out['all',NNOUT]['absolute_five_floor'])==(924935,918819)
    assert (out['all',NN]['absolute_six_floor'],out['paper',NN]['absolute_six_floor'])==(912264,821653)
    return out


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--archive',type=Path,help='independently rebuild all 90 tables from nine million training shots')
    opt=p.parse_args()
    training=json.loads((HERE/'training-patterns.json').read_text())
    if opt.archive:assert source_training(opt.archive)==training
    check(training)

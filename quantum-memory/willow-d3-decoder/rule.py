"""Train and freeze on 0-2, then evaluate the single frozen rule on acquisition 3."""
from pathlib import Path
import argparse,hashlib,json
import numpy as np
from scipy.stats import binomtest
from catboost import CatBoostClassifier
from get import BASE,H,FR,SI,RL,NN,NNOUT

FR_GRID=(0,.05,.10,.20,.30,.40,.50,.60,.70,.80,.90,.95,.99)
CB_GRID=(.50,.51,.52,.53,.54,.55,.575,.60,.65,.70,.75,.80,.90)
CHROM='chromobius_decoder_with_si1000_prior'


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def readbit(path):
    raw=np.fromfile(path,np.uint8)
    assert raw.shape==(50000,) and np.all(raw<=1),path
    return raw


def load(run,anchor):
    ds,patch,basis,duration=run.relative_to(H/'raw'/BASE).parts
    key='_'.join((ds,patch,basis,duration))
    with np.load(H/'features'/(key+'.npz')) as local:
        post=local['scores'];cts=local['counts']
    n=readbit(run/'decoding_results'/anchor/'obs_flips_predicted.b8')
    y=readbit(run/'obs_flips_actual.b8')
    decoded=np.column_stack([readbit(run/'decoding_results'/d/'obs_flips_predicted.b8') for d in (FR,SI,RL,CHROM)])
    votes=decoded!=n[:,None]
    signed=post*(2*n[:,None].astype(float)-1)
    maybe=np.any(votes,1)|np.any(signed>0,1)
    # Binary categorical indicators, with the last patch as reference.
    fixed=np.broadcast_to(np.array([int(duration[1:]),int(basis=='Z'),int(patch=='d3_east'),int(patch=='d3_north')]),(len(y),4))
    x=np.column_stack([votes[maybe],signed[maybe],fixed[maybe],cts[maybe]]).astype(np.float32)
    return dict(key=key,ids=np.flatnonzero(maybe),x=x,wrong=y!=n,signed=signed[:,0],post=post,truth=y,actual=y,
                simplex=decoded[:,0],neural=n)


def train_model(runs):
    xx=[];yy=[]
    for p in runs:
        s=load(p,NN)
        xx.append(s['x']);yy.append(s['wrong'][s['ids']].astype(np.uint8))
    X=np.concatenate(xx);Y=np.concatenate(yy)
    print('candidate training shots:',len(Y),flush=True)
    model=CatBoostClassifier(depth=6,iterations=300,learning_rate=.08,random_seed=733,task_type='GPU',
                             verbose=False,allow_writing_files=False,thread_count=6)
    model.fit(X,Y)
    model.save_model(str(H/'d3-frozen.cbm'))
    return model


def decide(row,model):
    pred=np.zeros(50000,float)
    pred[row['ids']]=model.predict_proba(row['x'],thread_count=4)[:,1]
    return pred


def tally(wrong,flips):
    good=int((wrong&flips).sum());bad=int((~wrong&flips).sum())
    return good,bad


def rules():
    return [('unchanged',2)]+[('model',v) for v in FR_GRID]+[('boost',v) for v in CB_GRID]+[('boost',2)]


def freeze():
    assert not (H/'frozen.json').exists()
    root=H/'raw'/BASE
    train=sorted(root.glob('dataset_[01]/*/*/r*'));val=sorted(root.glob('dataset_2/*/*/r*'))
    assert (len(train),len(val))==(180,90)
    model=train_model(train)
    alt=rules()
    results={q:[0,0] for q in alt}
    for p in val:
        s=load(p,NN);prob=decide(s,model)
        for rule,h in alt:
            margin=s['signed'] if rule=='model' else prob
            good,bad=tally(s['wrong'],margin>h)
            results[rule,h][0]+=good;results[rule,h][1]+=bad
    ordered=sorted(alt,key=lambda q:(results[q][0]-results[q][1],-sum(results[q]),-['unchanged','model','boost'].index(q[0]),q[1]),reverse=True)
    best=ordered[0]
    out=dict(rule=best[0],threshold=best[1],
             model_sha256=digest(H/'d3-frozen.cbm'),protocol_sha256=digest(H/'protocol.md'),
             code_sha256={p:digest(H/p) for p in ('rule.py','predict.py')},
             validation=[dict(family=q[0],threshold=q[1],rescues=results[q][0],regressions=results[q][1]) for q in alt])
    (H/'frozen.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf8')
    print('frozen',best,results[best],out['model_sha256'],flush=True)


def analyze():
    f=json.loads((H/'frozen.json').read_bytes());assert digest(H/'d3-frozen.cbm')==f['model_sha256']
    model=CatBoostClassifier();model.load_model(str(H/'d3-frozen.cbm'))
    rows=[]
    for p in sorted((H/'raw'/BASE).glob('dataset_3/*/*/r*')):
        result={'run':p.relative_to(H/'raw'/BASE).as_posix()}
        for anchor in (NN,NNOUT):
            s=load(p,anchor);y=s['wrong'];conf=s['signed'] if f['rule']=='model' else decide(s,model)
            switch=conf>f['threshold']
            green,red=tally(y,switch)
            result[anchor]=[int(y.sum()),green,red,int(y.sum())-green+red]
            result['simplex_frequency']=int((s['simplex']!=s['truth']).sum())
            result['posterior_frequency']=int(((s['post'][:,0]<0)!=s['truth']).sum())
        rows.append(result)
    assert len(rows)==90
    out={'rows':rows}
    for name,test in [('all',lambda row:True),('X/r03',lambda r:r.endswith('/X/r03')),('others',lambda r:not r.endswith('/X/r03')),('paper_durations',lambda r:r[-3:] not in ('r03','r20'))]+[(k,lambda r,k=k:k in r) for k in ('d3_east','d3_north','d3_west','/X/','/Z/')]:
        group=[r for r in rows if test(r['run'])]
        agg={'shots':50000*len(group),'simplex':sum(r['simplex_frequency'] for r in group),'posterior':sum(r['posterior_frequency'] for r in group)}
        for anchor in (NN,NNOUT):
            base,good,bad,final=map(int,np.sum([r[anchor] for r in group],axis=0));v=binomtest(good,good+bad) if good+bad else None
            effects=[r[anchor][1]-r[anchor][2] for r in group]
            agg[anchor]=dict(baseline=base,rescues=good,regressions=bad,errors=final,net=good-bad,p=v.pvalue if v else None,
                             positive_runs=sum(e>0 for e in effects),negative_runs=sum(e<0 for e in effects),
                             leave_one=[good-bad-max(effects),good-bad-min(effects)])
        out[name]=agg
    (H/'results.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf8')
    print(json.dumps(out['all'],indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('phase',choices=('freeze','test'))
    if p.parse_args().phase=='freeze':freeze()
    else:analyze()

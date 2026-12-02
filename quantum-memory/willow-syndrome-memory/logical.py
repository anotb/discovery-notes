"""Conditional logical-error association using matched detector-count strata."""
import collections,json,math
from pathlib import Path
import numpy as np
import stim
from scipy.special import erfc
import argparse
HERE=Path(__file__).resolve().parent
HOLDOUT={14,22,30,38,46}
def layers_for(circuit):
    layers=collections.defaultdict(dict)
    for i,coords in circuit.get_detector_coordinates().items():
        x,y,t,kind=map(int,coords)
        layers[t][x,y,kind]=i
    return layers, None

def measure(root):
    circuit=stim.Circuit.from_file(root/'circuit_ideal.stim')
    layers, _=layers_for(circuit)
    lo, hi=sorted(layers)[1], sorted(layers)[-2]
    t=(lo+hi-1-6)//2
    keys=sorted(layers[t])
    idx=np.array([layers[a][k] for a in [t,t+1,t+6,t+7] for k in keys])
    meta=json.loads((root/'metadata.json').read_bytes());n=meta['shots']
    packed=np.fromfile(root/'detection_events.b8',np.uint8).reshape(n,-1)
    assert not np.any(packed[:,-1]>>(circuit.num_detectors%8 or 8))
    selected=(packed[:,idx//8]>>(idx%8).astype(np.uint8))&1
    early,late=np.split(selected,2,axis=1)
    marked=np.any(early & late,axis=1)
    x=early.sum(axis=1,dtype=int);y=late.sum(axis=1,dtype=int)
    others=np.unpackbits(np.arange(256,dtype=np.uint8)[:,None],axis=1).sum(axis=1,dtype=int)[packed].sum(axis=1)-x-y
    actual=np.fromfile(root/'obs_flips_actual.b8',np.uint8)
    assert max(actual)<=1 and len(actual)==n
    out={}
    for prior in ['frequency_calibrated','si1000']:
        f=root/'decoding_results'/('tesseract_decoder_with_'+prior+'_prior')/'obs_flips_predicted.b8'
        predicted=np.fromfile(f,np.uint8)
        assert len(predicted)==n and max(predicted)<=1
        failed=actual ^ predicted
        for match,width in [('windows',None),('full',8)]:
            strata=x+37*y
            if width is not None: strata=strata+37**2*(others//width)
            _, group=np.unique(strata,return_inverse=True)
            tables=np.bincount(4*group+2*marked+failed,minlength=4*(group.max()+1)).reshape(-1,4)
            n0=tables[:,0]+tables[:,1];n1=tables[:,2]+tables[:,3];ns=n0+n1; nf=tables[:,1]+tables[:,3]
            keep=(n0>0)&(n1>0)
            n0,n1,ns,nf,t1f=[v[keep].astype(float) for v in [n0,n1,ns,nf,tables[:,3]]]
            u=n0*n1/ns
            out[prior+'.'+match]={
                'weight':u.sum(),'score':(t1f-n1*nf/ns).sum(),'var':(u*nf*(ns-nf)/ns/(ns-1)).sum(),
                'weighted_marked_fail':(u*t1f/n1).sum(),'weighted_unmarked_fail':(u*(nf-t1f)/n0).sum(),
                'overlap_shots':int(ns.sum()),'all_marked':int(marked.sum()),'all_failed':int(failed.sum()),'n':n}
    return dict(calibration=root.parent.parent.name,rounds=meta['rounds'],basis=meta['basis'],measures=out)

def aggregate(rows):
    first=rows[0]['measures']
    res={}
    for prior in first:
        sums={k:sum(r['measures'][prior][k] for r in rows) for k in first[prior]}
        z=sums['score']/math.sqrt(sums['var'])
        sums.update(risk_difference=sums['score']/sums['weight'],z=z,p_two=float(erfc(abs(z)/math.sqrt(2))),marked_risk=sums['weighted_marked_fail']/sums['weight'],unmarked_risk=sums['weighted_unmarked_fail']/sums['weight'])
        res[prior]=sums
    return res
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('extracted',type=Path,help='Folder containing extracted color_code_distance_5')
    root=parser.parse_args().extracted/'color_code_distance_5'
    paths=sorted(p.parent for p in root.glob('*/*/r*/metadata.json') if p.parent.name!='r006')
    assert len(paths)==44
    rows=[measure(p) for p in paths]
    results={}
    for held in [False,True]:
        for cal in sorted({d['calibration'] for d in rows}):
            for bas in ['X','Z','both']:
                s=[d for d in rows if (d['rounds'] in HOLDOUT)==held and d['calibration']==cal and (d['basis']==bas or bas=='both')]
                results[f'{held}.{cal}.{bas}']=aggregate(s)
    expected=json.loads((HERE/'logical.json').read_bytes())
    assert all(abs(results[left][right]['risk_difference']-v['risk_difference']) < 1e-12 for left,d in expected.items() for right,v in d.items())
    print({k:v['frequency_calibrated.full']['risk_difference'] for k,v in results.items()})

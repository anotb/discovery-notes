"""Verify the Fig. 4 response maps, holdout comparison and register-order controls."""
import csv
import hashlib
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
FACES = [{x+1, x+5, x+7, x+11} for x in (0, 2, 10, 12, 20, 22)]


def raw_moments(c):
    # Shape: field, probe, step, block, tag sign, observable.
    n = c[...,17].astype(np.int64)
    z = n[...,None] - 2*c[...,:17].astype(np.int64)
    total = n.sum(-1)
    assert total.min() > 1
    joint = (z[...,0,:] - z[...,1,:])/total[...,None]
    aux = (n[...,0] - n[...,1])/total
    final = z.sum(-2)/total[...,None]
    centered = (joint-aux[...,None]*final) * (total/(total-1))[...,None]
    return joint, centered


def close(scores, predictions):
    x = predictions.ravel()
    y = scores.ravel()
    rmse = np.sqrt(np.mean((x-y)**2))
    return dict(points=len(x), rmse=float(rmse), rms_observed=float(np.sqrt(np.mean(y*y))),
                correlation=float(np.corrcoef(x,y)[0,1]) if x.std()>1e-12 else None)


def read():
    sources = json.loads((HERE/'source.json').read_text(encoding='utf8'))
    for name,expected in sources['files'].items():
        assert hashlib.sha256((HERE/name).read_bytes()).hexdigest()==expected
    with np.load(HERE/'counts.npz',allow_pickle=False) as db:
        return {key:db[key] for key in db.files}


def response(c,adjust=False):
    joint, centered = raw_moments(c)
    x = centered if adjust else joint
    return x[:,:,:,:15].mean(axis=3) + 1j*x[:,:,:,15:].mean(axis=3)


def conditional(c):
    # Ratio of joint probabilities in the equally weighted mixture of source blocks.
    n = c[...,17].astype('float64')
    total = n.sum(-1)
    p = (c[...,18]/total[...,None]).mean(axis=0)
    branches = (n/total[...,None]).mean(axis=0)
    return list(p/branches)


def main():
    if not __debug__:
        raise RuntimeError('Run without -O to enable all checks.')
    data=read()
    fields, probes, links = data['fields'], data['probes'], data['links']
    counts = data['counts']
    assert counts.shape == (7,10,10,30,2,2,21)
    assert np.all(counts[:,:,:,:,1] <= counts[:,:,:,:,0])
    assert np.all(counts[...,:17] <= counts[...,17,None])
    assert np.all(counts[...,19:] <= counts[...,18,None])
    models=np.load(HERE/'ideal.npz',allow_pickle=False)
    observed=response(counts[:,:,:,:,1])
    controls=np.array([observed[:,i,0,list(links).index(q)] for i,q in enumerate(probes)])
    assert controls.real.min()>.70 and np.abs(controls.imag).max()<.18
    mask=np.array([q!=l for q in probes for l in links]).reshape(1,10,1,17)
    held=np.isin(fields,[0,.2,.4,.8])[:,None,None,None]*mask
    pilot=np.isin(fields,[.1,.6,1.4])[:,None,None,None]*np.isin(probes,[15,19])[None,:,None,None]*mask
    held=np.broadcast_to(held,observed.shape)
    pilot=np.broadcast_to(pilot,observed.shape)
    assert int(held.sum())==6400 and int(pilot.sum())==960
    # For each variant compare unadjusted and pilot-only calibrated predictions.
    scored={}
    for name in ['p000','p001','p010','p011','p100','p101','p110','p111']:
        x=models[name][...,:17]
        # Array axes in ideal.npz: field, probe, time, link.
        assert x.shape==observed.shape
        xt=x.imag
        scales=[]
        for step in range(10):
            v=pilot[:,:,step]
            a=xt[:,:,step][v]
            b=observed.imag[:,:,step][v]
            scales.append(float(np.clip(a@b/(a@a),0,2)) if a@a>1e-15 else 1.)
        beta=np.array(scales)[None,None,:,None]
        scored[name]=dict(raw=close(observed.imag[held],xt[held]),
                          attenuated=close(observed.imag[held],(xt*beta)[held]),scales=scales)
    near=np.array([[any(q in face and l in face for face in FACES) for l in links] for q in probes])
    centered=response(counts[:,:,:,:,1],adjust=True).imag
    causal={}
    for label,sel in [('same_plaquette',near),('no_common_plaquette',~near)]:
        a=held[:,:,1,:] & sel
        pred=models['p000'][:,:,1,:17].imag[a]
        if label.startswith('no_common'): assert max(abs(pred))<1e-12
        causal[label]=close(centered[:,:,1,:][a],pred)
    # Published diagonal curves at t>0 were reserved to test the Q23 slot inference.
    qindex=list(probes).index(23)
    ref=data['authors_zz']
    assert ref.shape==(7,10,10)
    published=np.isfinite(ref[:,qindex,1:])
    target=ref[:,qindex,1:][published]
    assert len(target)==27
    uncorrected=response(data['q23_declared'][:,None,:,: ,1])[:,0,:,11].real
    corrected=observed[:,qindex,:,11].real
    fix=dict(documented=close(target,uncorrected[:,1:][published]),
             corrected=close(target,corrected[:,1:][published]))
    file_results=[]
    for hi,h in enumerate(fields):
        if h not in [0,.2,.4,.8]:continue
        for qi,q in enumerate(probes):
            valid=links!=q
            obs=observed[hi,qi].imag[:,valid]
            p0=models['p000'][hi,qi,:,:17].imag[:,valid]
            p1=models['p111'][hi,qi,:,:17].imag[:,valid]
            file_results.append({'field':float(h),'probe':int(q),'methods_sse':float(((p0-obs)**2).sum()),'recirq_sse':float(((p1-obs)**2).sum())})
    # Out-of-group stability is a deterministic sensitivity check, without treating
    # the many final links measured in a single hardware shot as independent.
    groups={}
    for key in ("field","probe"):
        groups[key]={}
        for key_value in sorted({r[key] for r in file_results}):
            kept=[r for r in file_results if r[key]!=key_value]
            groups[key][str(key_value)]=(sum(r["recirq_sse"]-r["methods_sse"] for r in kept)/(160*len(kept)))
    robustness={}
    x0=models['p000'][...,:17].imag
    x1=models['p111'][...,:17].imag
    for label,y in [('postselected',observed.imag),('centered',centered),('all_shots',response(counts[:,:,:,:,0]).imag)]:
        robustness[label]={'methods':close(y[held],x0[held]),'recirq':close(y[held],x1[held])}
    endpoint={}
    for h in (.1,.6,1.4):
        hi=list(fields).index(h)
        for q in (15,19):
            qi=list(probes).index(q)
            c=counts[hi,qi,9,:15,1]
            p0,p1=conditional(c)
            endpoint[f'{h}/{q}']=[p0,p1,p1-p0]
    print(json.dumps(dict(raw_shots=int(counts[:,:,:,:,0,:,17].sum()),retained_shots=int(counts[:,:,:,:,1,:,17].sum()),
                          phase_zero_control=[float(controls.real.min()),float(controls.real.max()),float(abs(controls.imag).max())],
                          heldout=scored,first_step=causal,bit_order=fix,files=file_results,leave_one_out_mse_gain=groups,sensitivity=robustness,
                          conditionals_at_t2p7=endpoint),indent=2))


if __name__ == '__main__':
    main()

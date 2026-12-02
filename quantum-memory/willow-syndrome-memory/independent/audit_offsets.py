"""Independent all-offset six-round replay for Google's 2024 superdense colour code."""
import argparse
import collections
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import stim

HERE=Path(__file__).resolve().parent
LAG=6


def coordinate_map(circuit, rounds, guard):
    by_layer=collections.defaultdict(dict)
    coords=circuit.get_detector_coordinates()
    for idx, (x,y,layer,typ) in coords.items():
        by_layer[int(layer)][(int(x),int(y),int(typ))]=idx
    interior=sorted(t for t,g in by_layer.items() if len(g)==18)
    assert interior==list(range(1,rounds))
    boundary=sorted(t for t,g in by_layer.items() if len(g)!=18)
    assert boundary[0]==0 and boundary[-1]>=rounds and len(boundary)==2
    layers={i:(int(v[2]) if guard==4 else min(int(v[2]),rounds)) for i,v in coords.items()}
    keys=sorted(by_layer[1])
    assert all(set(keys)==set(by_layer[t]) for t in interior)
    starts=[t for t in interior if t%LAG>=guard and t+LAG in interior]
    left=[by_layer[t][k] for t in starts for k in keys]
    right=[by_layer[t+LAG][k] for t in starts for k in keys]
    even={i for i,t in layers.items() if t in interior and t%LAG>=guard and (t//LAG)%2==0}
    odd={i for i,t in layers.items() if t in interior and t%LAG>=guard and (t//LAG)%2==1}
    return left,right,even,odd,layers


def check_dem(text,even,odd,layers):
    dem=stim.DetectorErrorModel(text)
    assert dem.num_detectors==len(layers)
    max_span=0
    for ins in dem.flattened():
        if ins.type!='error':
            continue
        ids=set()
        for token in ins.targets_copy():
            if token.is_relative_detector_id():
                ids.symmetric_difference_update([token.val])
        if not ids:
            continue
        ages=[layers[i] for i in ids]
        max_span=max(max_span,max(ages)-min(ages))
        assert not (ids & even and ids & odd)
    assert max_span<=4
    return max_span


def record_scores(path,left,right,detectors,shots):
    buf=np.memmap(path,mode='r',dtype=np.uint8,shape=(shots,(detectors+7)//8))
    assert path.stat().st_size==buf.size
    raw_sum=raw_square=n_pairs=joint=0
    # Keep every dot product of an adjacent two-shot record together before squaring.
    for start in range(0,shots,512):
        d=np.unpackbits(buf[start:start+512],axis=1,count=detectors,bitorder='little').astype(np.int8)
        joint+=int(np.count_nonzero(d[:,left] & d[:,right]))
        delta=d[::2]-d[1::2]
        score=(delta[:,left]*delta[:,right]).sum(axis=1,dtype=np.int64)
        raw_sum+=int(np.sum(score))
        raw_square+=int(score@score)
        n_pairs+=len(score)
    return raw_sum,raw_square,n_pairs,joint


def replay(root, guard):
    paths=sorted(root.glob('google_superdense_color_code_d3_d5/dataset_*/d5/[XZ]/r*/circuit_ideal.stim'))
    assert len(paths)==120
    total=collections.Counter()
    spans={}
    for file in paths:
        source=file.parent
        meta=json.loads((source/'metadata.json').read_bytes())
        rounds=meta['rounds']
        shots=meta['shots']
        assert shots==50000
        circuit=stim.Circuit.from_file(file)
        left,right,even,odd,layers=coordinate_map(circuit,rounds,guard)
        dems=sorted(source.glob('decoding_results/*/error_model.dem'))
        assert len(dems)==4
        for file_dem in dems:
            content=file_dem.read_bytes()
            key=(hashlib.sha256(content).hexdigest(),tuple(layers.values()))
            if key not in spans:
                spans[key]=check_dem(content.decode(),even,odd,layers)
            assert spans[key] <= guard
            total['dem_files']+=1
        if not left:
            continue
        assert max(spans[(hashlib.sha256(f.read_bytes()).hexdigest(),tuple(layers.values()))] for f in dems)==guard
        s,q,n,joint=record_scores(source/'detection_events.b8',left,right,circuit.num_detectors,shots)
        total.update(s=s,q=q,n=n,coordinates=n*len(left),runs=1,shots=shots,joint=joint,cross=joint-s)
    total['maximum_span']=max(spans.values())
    return dict(total)


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('raw',type=Path,help='Archive extraction root with google_superdense_color_code_d3_d5/')
    ap.add_argument('--output',type=Path,default=HERE/'legacy.json')
    ap.add_argument('--round-index',action='store_true',help='Sensitivity with final readout mapped to the final round and one guard layer')
    args=ap.parse_args()
    obs=replay(args.raw,1 if args.round_index else 4)
    expected=(67371,30720231,4800000) if args.round_index else (24567,10603217,4400000)
    assert (obs['s'],obs['q'],obs['shots'])==expected
    obs['covariance']=obs['s']/(2*obs['coordinates'])
    obs['log_p_bound']=-max(0,obs['s'])**2/(2*obs['q'])
    args.output.write_text(json.dumps(obs,indent=2)+'\n',encoding='utf-8')
    print(obs)

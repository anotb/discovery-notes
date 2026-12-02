"""Replay the frozen detector-to-logical-bit rule from the original experiment."""
import argparse
import hashlib
import io
import json
from pathlib import Path
import tempfile
from zipfile import ZipFile

from catboost import CatBoostClassifier
import numpy as np
import stim
from get import BASE,NN,NNOUT,FR,SI,RL
from predict import features
from source import SIZE,Spans,get
import rule

HERE=Path(__file__).resolve().parent


def alignment(run):
    circuit=stim.Circuit.from_file(str(run/'circuit_ideal.stim'))
    def read(name):
        return np.fromfile(run/name,np.uint8).reshape(50000,-1)
    det,truth=circuit.compile_m2d_converter().convert(
        measurements=read('measurements.b8'),sweep_bits=read('sweep_bits.b8'),
        separate_observables=True,bit_packed=True)
    assert np.array_equal(det,read('detection_events.b8'))
    assert np.array_equal(truth,read('obs_flips_actual.b8'))


def main():
    p=argparse.ArgumentParser()
    src=p.add_mutually_exclusive_group(required=True)
    src.add_argument("--archive",type=Path)
    src.add_argument("--fetch",action="store_true",help="request only needed byte ranges from Zenodo")
    p.add_argument("--run",help="e.g. dataset_3/d3_east/X/r20; default: all 90 test runs")
    p.add_argument("--gpu",action="store_true")
    a=p.parse_args()
    if a.gpu:import cupy as xp
    else:xp=np
    frozen=json.loads((HERE/'frozen.json').read_bytes())
    assert rule.digest(HERE/'d3-frozen.cbm')==frozen['model_sha256']
    assert frozen['rule']=='boost' and frozen['threshold']==.5
    model=CatBoostClassifier();model.load_model(str(HERE/'d3-frozen.cbm'))
    manifest=json.loads((HERE/'manifest.json').read_text())
    keys=[a.run] if a.run else sorted(manifest)
    if a.fetch:
        remote=Spans()
        head=SIZE-(2<<20);remote.spans=[(head,get(head,SIZE))]
        archive=ZipFile(remote)
    else:
        with a.archive.open('rb') as f:
            assert hashlib.file_digest(f,'md5').hexdigest()=='a17f410331ddddcf8b786cd9da2e456d'
        archive=ZipFile(a.archive)
    with np.load(HERE/'decisions.npz') as expected, np.load(HERE/'hard-votes.npz') as original_votes:
        for name in keys:
            assert name in manifest
            with tempfile.TemporaryDirectory() as work:
                rule.H=Path(work)
                prefix=Path(BASE,name)
                names=sorted(set(manifest[name])|{'sweep_bits.b8','measurements.b8'})
                if a.fetch:
                    files=[archive.getinfo((prefix/k).as_posix()) for k in names]
                    lo=min(i.header_offset for i in files)
                    hi=max(i.header_offset+i.compress_size+30+len(i.filename.encode())+len(i.extra)+240 for i in files)
                    remote.spans=remote.spans[:1]+[(lo,get(lo,hi))]
                run=rule.H/'raw'/prefix
                for f in names:
                    data=archive.read((prefix/f).as_posix())
                    if f in manifest[name]:
                        assert hashlib.sha256(data).hexdigest()==manifest[name][f]
                    dest=run/f;dest.parent.mkdir(parents=True,exist_ok=True);dest.write_bytes(data)
                alignment(run)
                hard=(FR,SI,RL,'chromobius_decoder_with_si1000_prior')
                votes=sum(rule.readbit(run/'decoding_results'/d/'obs_flips_predicted.b8')<<i for i,d in enumerate(hard))
                assert np.array_equal(votes,original_votes[name])
                scores,counts=features(run,xp,xp.float64)
                fs=rule.H/'features';fs.mkdir()
                np.savez(fs/(name.replace('/','_')+'.npz'),scores=scores,counts=counts)
                anchors=[]
                for anchor in (NN,NNOUT):
                    obs=rule.load(run,anchor)
                    replacement=obs['neural']^(rule.decide(obs,model)>frozen['threshold'])
                    anchors.extend([obs['neural'],replacement])
                bits=[obs['truth'],*anchors,obs['simplex'],(scores[:,0]<0).astype(np.uint8)]
                packed=sum(v<<k for k,v in enumerate(bits))
                assert np.array_equal(packed,expected[name]),name
                print(name,'50,000 recovered outcomes, syndromes and decisions matched',flush=True)


if __name__=='__main__':main()

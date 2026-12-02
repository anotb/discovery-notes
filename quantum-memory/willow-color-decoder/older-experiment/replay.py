"""Reproduce the 120 run outputs from the original Google archive."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import tempfile
import zipfile
import numpy as np
from transfer import classify, brute_test, FREQ, SI

HERE=Path(__file__).resolve().parent
ROOT='google_superdense_color_code_d3_d5'
NEURAL='neural_network_decoder_even_odd'


def replay(archive, gpu, wanted):
    if gpu:
        import cupy as xp
    else:
        xp=np
    hashes=json.loads((HERE/'inputs.json').read_text())
    manifest=json.loads((HERE/'counts.json').read_text())
    raw=gzip.decompress((HERE/'calls.bin.gz').read_bytes())
    brute_test()
    offset=0
    with zipfile.ZipFile(archive) as z, tempfile.TemporaryDirectory() as temp:
        run=Path(temp)
        for row in manifest:
            name=row['run']
            archived=np.frombuffer(raw,'u1',count=row['shots'],offset=offset)
            offset+=row['shots']
            if wanted and name!=wanted:continue
            files=['metadata.json','circuit_ideal.stim','detection_events.b8','obs_flips_actual.b8',
                   f'decoding_results/{FREQ}/error_model.dem']
            neighbors=[FREQ,SI,NEURAL]+(['neural_network_decoder'] if row['external_neural'] else [])
            files.extend(f'decoding_results/{m}/obs_flips_predicted.b8' for m in neighbors)
            for f in files:
                src=f'{ROOT}/{name}/{f}'
                contents=z.read(src)
                assert hashlib.sha256(contents).hexdigest()==hashes[src]
                dest=run/f;dest.parent.mkdir(parents=True,exist_ok=True)
                dest.write_bytes(contents)
            meta=json.loads((run/'metadata.json').read_text())
            assert meta['shots']==len(archived)
            idx,score=classify(run,xp,xp.float64)
            new=np.zeros(len(archived),'u1');new[idx[score>.50]]=1
            calls=[np.fromfile(run/'obs_flips_actual.b8','u1')]
            calls.extend(np.fromfile(run/'decoding_results'/m/'obs_flips_predicted.b8','u1') for m in neighbors[:3])
            calls.append(new)
            if row['external_neural']:
                calls.append(np.fromfile(run/'decoding_results/neural_network_decoder/obs_flips_predicted.b8','u1'))
            packed=np.zeros_like(new)
            for bit,v in enumerate(calls):
                assert len(v)==len(new) and v.max()<=1
                packed|=v<<bit
            assert np.array_equal(packed,archived),name
            print(name,len(packed),int(new.sum()),flush=True)
    assert not wanted or any(row['run']==wanted for row in manifest)


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('archive',type=Path)
    ap.add_argument('--gpu',action='store_true')
    ap.add_argument('--run',help='One run, for example dataset_0/d5/X/r03')
    args=ap.parse_args();replay(args.archive,args.gpu,args.run)

"""Rebuild the packed decisions from the unmodified Google Quantum AI release."""
import argparse
import hashlib
import io
import json
from pathlib import Path
import tempfile
from zipfile import ZipFile

import numpy as np
from transfer import FREQ, SI, brute_test, classify
from verify import GRID

HERE=Path(__file__).resolve().parent
SIZE=7786791716
URL="https://zenodo.org/api/records/18896801/files/google_reinforcement_learning_qec.zip/content"
SETS={"traditional":"traditional_calibration","tuned":"traditional_calibration_and_rl_fine_tuning"}


class Spans(io.RawIOBase):
    def __init__(self):
        self.spans=[];self.pos=0
    def seek(self,offset,whence=0):
        self.pos={0:0,1:self.pos,2:SIZE}[whence]+offset
        return self.pos
    def tell(self):
        return self.pos
    def seekable(self):
        return True
    def read(self,n=-1):
        if self.pos==SIZE:return b""
        for start,buf in self.spans:
            where=self.pos-start
            if 0<=where<len(buf):
                result=buf[where:] if n<0 else buf[where:where+n]
                self.pos+=len(result)
                return result
        raise ValueError(f"Missing ZIP range at {self.pos}")


def get(a,b):
    import requests
    import time
    for attempt in range(5):
        try:
            with requests.get(URL,params={"rangeid":f"{a}-{b}"},
                              headers={"Range":f"bytes={a}-{b-1}","Accept-Encoding":"identity"},
                              stream=True,timeout=(15,90)) as r:
                r.raise_for_status()
                assert r.status_code==206 and r.headers["Content-Range"]==f"bytes {a}-{b-1}/{SIZE}"
                result=r.content
                assert len(result)==b-a
                return result
        except requests.RequestException:
            if attempt==4:raise
            time.sleep(2**attempt)


def main():
    ap=argparse.ArgumentParser()
    source=ap.add_mutually_exclusive_group(required=True)
    source.add_argument("--archive",type=Path,help="Google's unmodified release ZIP")
    source.add_argument("--folder",type=Path,help="unpacked root containing color_code_distance_5")
    source.add_argument("--fetch",action="store_true",help="retrieve only ZIP ranges needed")
    ap.add_argument("--run",help="one run, for example tuned_X_r026; default: all 48")
    ap.add_argument("--gpu",action="store_true",help="use CuPy instead of NumPy")
    args=ap.parse_args()
    if args.gpu:import cupy as xp
    else:xp=np
    brute_test()
    manifest=json.loads((HERE/"manifest.json").read_text())
    names=[args.run] if args.run else sorted(manifest)
    if args.fetch:
        src=Spans();start=SIZE-(4<<20);src.spans=[(start,get(start,SIZE))]
        z=ZipFile(src)
    elif args.archive:z=ZipFile(args.archive)
    with np.load(HERE/"shots.npz") as expected, tempfile.TemporaryDirectory() as tmp:
        for key in names:
            phase,basis,duration=key.split("_")
            prefix=Path("color_code_distance_5",SETS[phase],basis,duration)
            run=(args.folder if args.folder else Path(tmp))/prefix
            if args.fetch:
                info=[z.getinfo((prefix/p).as_posix()) for p in manifest[key]]
                a=min(i.header_offset for i in info)
                b=max(i.header_offset+i.compress_size+30+len(i.filename.encode())+len(i.extra)+256 for i in info)
                src.spans=src.spans[:1]+[(a,get(a,b))]
            for p,sha in manifest[key].items():
                f=run/p
                if not args.folder:
                    f.parent.mkdir(parents=True,exist_ok=True)
                    f.write_bytes(z.read((prefix/p).as_posix()))
                assert hashlib.sha256(f.read_bytes()).hexdigest()==sha
            idx,score=classify(run,xp,xp.float64,True)
            assert np.array_equal(idx,np.arange(10000))
            pred,si=[np.fromfile(run/"decoding_results"/d/"obs_flips_predicted.b8",np.uint8) for d in (FREQ,SI)]
            truth=np.fromfile(run/"obs_flips_actual.b8",np.uint8)
            code=np.searchsorted(GRID,score,side="left").astype(np.uint8)
            state=truth|(pred<<1)|(si<<2)|(code<<3)
            assert np.array_equal(state,expected[key]),key
            print(key,"10000 raw shots matched",flush=True)


if __name__=="__main__":
    main()

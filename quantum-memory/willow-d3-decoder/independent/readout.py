"""Reconstruct all 4.5 million d3 acquisition-3 outcomes from physical readouts."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import zipfile

import numpy as np
import stim


def verify(read):
    counts=0;hashes={}
    prefix="google_superdense_color_code_d3_d5/dataset_3/"
    for patch in ("d3_east","d3_north","d3_west"):
        for basis in ("X","Z"):
            for r in sorted({*range(3,30,2),20}):
                key=f"{patch}/{basis}/r{r:02d}"
                base=prefix+key+"/"
                circ=stim.Circuit(read(base+"circuit_ideal.stim").decode())
                meas=np.frombuffer(read(base+"measurements.b8"),np.uint8).reshape(50000,(circ.num_measurements+7)//8)
                sweep=np.frombuffer(read(base+"sweep_bits.b8"),np.uint8).reshape(50000,(circ.num_sweep_bits+7)//8)
                det,logical=circ.compile_m2d_converter().convert(measurements=meas,sweep_bits=sweep,
                         separate_observables=True,bit_pack_result=True)
                assert circ.num_observables==1
                assert det.tobytes()==read(base+"detection_events.b8")
                assert logical.tobytes()==read(base+"obs_flips_actual.b8")
                # This separate count is diagnostic of acquisition readout/mapping
                # and is independent of every decoder probability and prediction.
                hashes[key]={"physical_readouts":sha256(meas).hexdigest(),
                             "outcomes":sha256(logical).hexdigest(),"raw_one_fraction":float(logical.mean())}
                counts+=len(logical)
    assert len(hashes)==90 and counts==4500000
    return {"runs":hashes,"reconstructed_shots":counts}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("archive",type=Path);p.add_argument("--out",type=Path)
    a=p.parse_args()
    with zipfile.ZipFile(a.archive) as z:
        data=verify(z.read)
    if a.out:a.out.write_text(json.dumps(data,indent=2)+"\n")
    print("All",data["reconstructed_shots"],"logical outcomes and detection records regenerated.")

"""Rebuild all six million 2025 distance-five logical bits and detector records."""
import argparse
from pathlib import Path
import numpy as np
import stim


def check(path, read):
    circuit=stim.Circuit.from_file(str(path/"circuit_ideal.stim"))
    n=50000
    meas=np.frombuffer(read("measurements.b8"),np.uint8).reshape(n,(circuit.num_measurements+7)//8)
    sweeps=np.frombuffer(read("sweep_bits.b8"),np.uint8).reshape(n,(circuit.num_sweep_bits+7)//8)
    events,truth=circuit.compile_m2d_converter().convert(
        measurements=meas,sweep_bits=sweeps,separate_observables=True,bit_pack_result=True)
    assert circuit.num_observables==1
    assert events.tobytes()==(path/"detection_events.b8").read_bytes()
    assert truth.tobytes()==(path/"obs_flips_actual.b8").read_bytes()


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    args=p.parse_args()
    paths=sorted(args.root.glob("dataset_*/d5/[XZ]/r*"))
    assert len(paths)==120
    for path in paths:
        check(path,lambda f:(path/f).read_bytes())
    print("All 6,000,000 logical flips and associated detector bits match the recorded measurements.")

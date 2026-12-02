"""Reconstruct every archived detection and logical bit from measured qubit readouts."""
import argparse
from pathlib import Path

import numpy as np
import stim


def verify(inputs, measurements):
    count=0
    cal="traditional_calibration_and_rl_fine_tuning"
    for path in sorted((inputs/cal).glob("[XZ]/r*")):
        raw=measurements/cal/path.parent.name/path.name
        circuit=stim.Circuit.from_file(str(path/"circuit_ideal.stim"))
        assert circuit.num_sweep_bits==0 and (raw/"sweep_bits.b8").stat().st_size==0
        data=stim.read_shot_data_file(path=raw/"measurements.b8",format="b8",
                                      num_measurements=circuit.num_measurements)
        syndrome,logical=circuit.compile_m2d_converter().convert(
            measurements=data,separate_observables=True,bit_pack_result=True)
        assert len(data)==10000 and circuit.num_observables==1
        assert syndrome.tobytes()==(path/"detection_events.b8").read_bytes()
        assert logical.tobytes()==(path/"obs_flips_actual.b8").read_bytes()
        count+=len(data)
    assert count==240000
    print("Reconstructed all detector events and observed logical flips for",count,"held-out shots.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("inputs",type=Path)
    p.add_argument("measurements",type=Path,nargs="?")
    args=p.parse_args()
    verify(args.inputs,args.measurements or args.inputs)

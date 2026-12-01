"""Compare an original PennyLane HDF5 Hamiltonian with its frozen coefficient record."""
import argparse
import json
from pathlib import Path
import sys
import h5py

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[3] / "pennylane"))
from source import read_hamiltonian


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("bond")
    p.add_argument("hdf5", type=Path)
    p.add_argument("--extension", action="store_true")
    args = p.parse_args()
    root = HERE / "extension" if args.extension else HERE
    record = json.loads((root / "inputs" / (args.bond + ".json")).read_bytes())
    with h5py.File(args.hdf5) as f:
        coefficients = {w: c.hex() for w, c in read_hamiltonian(f["hamiltonian"], 12)}
        if coefficients != record["native_coefficients"] or f["hf_state"][:].tolist() != record["archive_hf"]:
            raise ValueError("Hamiltonian coefficients or HF occupation differ")
    print(args.bond, len(coefficients), "original coefficients and Hartree–Fock occupation match")


if __name__ == "__main__":
    main()

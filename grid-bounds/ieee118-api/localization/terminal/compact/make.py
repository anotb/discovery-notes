"""Derive the offline multipliers-only proof inputs from the complete rational witnesses."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
import zipfile


HERE = Path(__file__).resolve().parent


def transform(archive):
    asset = json.loads((HERE.parent / "asset.json").read_bytes())
    if sha256(archive.read_bytes()).hexdigest() != asset["sha256"]:
        raise ValueError("The complete witness archive SHA-256 differs")
    leaves = json.loads((HERE.parent / "tree.json").read_bytes())["leaves"]
    result = {}
    with zipfile.ZipFile(archive) as source:
        if sorted(source.namelist()) != sorted(name + ".json" for name in leaves):
            raise ValueError("Witness names do not match the terminal partition")
        for name in sorted(leaves):
            raw = source.read(name + ".json")
            if sha256(raw).hexdigest() != leaves[name]["sha256"]:
                raise ValueError(f"Unexpected witness digest at {name}")
            record = json.loads(raw)
            del record["cholesky_lower"]
            result[name] = record
    return json.dumps(result, sort_keys=True, separators=(",", ":")).encode("ascii")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--output", type=Path, default=HERE / "multipliers.json.gz")
    args = parser.parse_args()
    data = transform(args.archive)
    with args.output.open("wb") as stream:
        with gzip.GzipFile(filename="", fileobj=stream, mode="wb", compresslevel=9, mtime=0) as dest:
            dest.write(data)
    print("Canonical JSON SHA-256", sha256(data).hexdigest())
    print("Gzip SHA-256", sha256(args.output.read_bytes()).hexdigest())
    print("Gzip bytes", args.output.stat().st_size)

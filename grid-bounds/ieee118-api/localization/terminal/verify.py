"""Replay the final 292-leaf IEEE 118 API certificate, using exact rational arithmetic."""
import argparse
from decimal import Decimal
from fractions import Fraction
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import tempfile
import time
from urllib.request import urlopen
from zipfile import ZipFile


HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("leaf_checker", HERE.parent / "subpercent" / "verify.py")
leaf_checker = importlib.util.module_from_spec(spec)
spec.loader.exec_module(leaf_checker)


def digest(path):
    result = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024*1024), b""):
            result.update(block)
    return result.hexdigest()


def checked_archive(path, meta):
    if path.stat().st_size != meta["size_bytes"] or digest(path) != meta["sha256"]:
        raise ValueError("Witness archive size or SHA-256 differs from asset.json")
    return path


def locate_archive(local, meta):
    if local is not None:
        return checked_archive(local, meta)
    nearby = HERE / meta["filename"]
    if nearby.is_file():
        return checked_archive(nearby, meta)
    cache = Path(tempfile.gettempdir()) / "discovery-notes-witnesses"
    cache.mkdir(exist_ok=True)
    stored = cache / (meta["sha256"] + ".zip")
    if stored.is_file():
        return checked_archive(stored, meta)
    with tempfile.NamedTemporaryFile(dir=cache, delete=False) as stream:
        partial = Path(stream.name)
    try:
        with urlopen(meta["url"], timeout=120) as source, partial.open("wb") as stream:
            for block in iter(lambda: source.read(1024*1024), b""):
                stream.write(block)
                if stream.tell() > meta["size_bytes"]:
                    raise ValueError("Downloaded archive exceeds its declared size")
        checked_archive(partial, meta)
        os.replace(partial, stored)
    finally:
        partial.unlink(missing_ok=True)
    return stored


def main():
    if not __debug__:
        raise SystemExit("Run Python with assertions enabled for complete arithmetic and coverage checks.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, help="Use this local copy of the release asset; never download.")
    args = parser.parse_args()
    tree = json.loads((HERE / "tree.json").read_bytes())
    meta = json.loads((HERE / "asset.json").read_bytes())
    record = json.loads((leaf_checker.MODEL / "endpoints.json").read_bytes())
    archive_path = locate_archive(args.archive, meta)
    started = time.monotonic()
    upper = Fraction(record["upper_rational"])
    assert tree["case"] == record["case"] and tree["source_sha256"] == record["input_sha256"]
    assert Fraction(tree["upper_rational"]) == upper < 249616

    # Every global minimizer satisfies the cutoff, because the feasible witness does.
    # Rebuild the three signed reactive bounds before using the narrowed initial box.
    for bus, sign, limit in ((69,-1,-138), (8,1,-284), (113,-1,-162)):
        assert leaf_checker.seed.verify(f"Q{bus}-{sign}", {}, (bus,sign,249616)) >= limit
    _, _, gens, _, _ = leaf_checker.ac.read_case(leaf_checker.MODEL, record)
    original = {}
    for g in gens:
        key = str(int(g[0]))
        original[key] = None if key in original else (int(g[4].floor()), int(g[3].ceil()))
    assert [original[key] for key in ("8","69","113")] == [(-300,300),(-300,300),(-168,200)]
    stack = [
        (f"r{a}{b}", {"8": [-284,12] if a == 0 else [12,300],
                      "69": [-300,-125] if b == 0 else [-125,138], "113": [-168,162]})
        for a in (0,1) for b in (0,1)
    ]
    leaves, splits = tree["leaves"], tree["splits"]
    assert (len(leaves), len(splits)) == (292,288) and not set(leaves).intersection(splits)
    seen, verified = set(), {}
    with ZipFile(archive_path) as archive:
        assert sorted(archive.namelist()) == sorted(label+".json" for label in leaves)
        while stack:
            label, domain = stack.pop()
            assert label not in seen
            seen.add(label)
            if label in splits:
                bus, pivot = splits[label]
                assert original[bus] is not None
                low, high = domain.get(bus, original[bus])
                assert type(pivot) is int and low < pivot < high
                # Both sides keep the dividing point. The leaf checker intersects
                # the reconstructed box with the original, exact MVAr limits.
                stack.extend(((label+".0", {**domain,bus:[low,pivot]}),
                              (label+".1", {**domain,bus:[pivot,high]})))
                continue
            entry = leaves[label]
            assert entry["domain"] == domain
            raw = archive.read(label+".json")
            assert hashlib.sha256(raw).hexdigest() == entry["sha256"]
            verified[label] = leaf_checker.check_leaf(raw, domain, entry["lower_rational"], record)
            if len(verified) % 25 == 0:
                print(f"Verified {len(verified)}/{len(leaves)} leaves", flush=True)
    assert seen == set(splits).union(leaves)
    weakest = min(verified, key=verified.get)
    lower = verified[weakest]
    assert lower == Fraction(tree["lower_rational"]) < upper
    assert lower >= Fraction("247922.212020067")
    outward = Decimal(lower.numerator*10**9//lower.denominator) / Decimal(10**9)
    print(f"{len(verified)} leaves, {len(splits)} splits, three range certificates and full coverage accepted.")
    print(f"Minimum at {weakest}. Global lower bound >= {outward} USD/h.")
    print(f"Width {float(upper-lower):.9f} USD/h, {100*float((upper-lower)/upper):.9f}% of the feasible upper.")
    print(f"Elapsed {time.monotonic()-started:.1f} seconds.")


if __name__ == "__main__":
    main()

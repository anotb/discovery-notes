"""Execute the frozen training-only protocol; never compute a ground eigenstate."""

from fit import construct, HERE, SHARED
import argparse, tempfile
import hashlib
import json
import time
from pathlib import Path
import numpy as np

SOURCE = None
OUT = None
manifest = {}
log = []
clock = time.monotonic()


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def fit(label, bases, save=True):
    arr = construct(SOURCE, bases)
    loss = arr["training_uniform_variance"].item()
    log.append(
        dict(
            label=label,
            count=len(bases),
            training_variance=loss,
            elapsed=time.monotonic() - clock,
        )
    )
    print(
        label,
        len(bases),
        f"{1e6 * loss:.6f}",
        f"{time.monotonic() - clock:.1f}s",
        flush=True,
    )
    if save:
        freeze(label, arr)
    return arr


def freeze(label, arr):
    f = OUT / (label + ".npz")
    np.savez_compressed(f, **arr)
    manifest[label] = {
        "count": len(arr["bases"]),
        "sha256": digest(f),
        "training_uniform_variance": arr["training_uniform_variance"].item(),
    }


def union(a, b):
    return list(dict.fromkeys([*a, *b]))


def ranked(bases, v):
    return [bases[i] for i in sorted(range(len(bases)), key=lambda i: (-v[i], i))]


def backward(seed_tag, seed, orig):
    b = union(seed, orig)
    res = fit(seed_tag + "-union-initial", b, False)
    initial = ranked(b, res["training_group_variances"])
    anchor = set(seed)
    for n in [96, 64, 48, 32, 24, 16]:
        best = ranked(list(res["bases"]), res["training_group_variances"])
        b = seed + [s for s in best if s not in anchor][: n - len(seed)]
        res = fit(seed_tag + f"-back{n}", b, n in [16, 24, 32])
        if n == 24:
            mid = res
    # Predeclared 2x3 one-swap round. No feedback from eigenstates.
    b = list(mid["bases"])
    weak = [
        s
        for s in reversed(ranked(b, mid["training_group_variances"]))
        if s not in anchor
    ][:2]
    add = [s for s in initial if s not in b][:3]
    winner = mid
    for i, a in enumerate(weak):
        for j, c in enumerate(add):
            new = [c if t == a else t for t in b]
            alt = fit(seed_tag + f"-swap{i}-{j}", new, False)
            if alt["training_uniform_variance"] < winner["training_uniform_variance"]:
                winner = alt
    freeze(seed_tag + "-refined24", winner)


def main():
    global SOURCE, OUT
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument(
        "source", type=Path, help="Bravyi RAR or extracted coefficient directory"
    )
    cli.add_argument(
        "--output",
        type=Path,
        help="Optional separate directory for regenerated snapshots",
    )
    args = cli.parse_args()
    SOURCE = args.source
    tmp = tempfile.TemporaryDirectory()
    OUT = args.output or Path(tmp.name)
    if OUT.resolve() in (HERE.resolve(), (HERE / "frozen").resolve()):
        cli.error("Choose a separate output directory.")
    OUT.mkdir(parents=True, exist_ok=True)
    with np.load(SHARED / "hf131.npz") as d:
        original = d["bases"].tolist()
        rank = ranked(original, d["trained"])
    with np.load(SHARED / "hf14.npz") as d:
        fourteen = d["bases"].tolist()
    with np.load(SHARED / "hf11.npz") as d:
        eleven = d["bases"].tolist()
    fit("union11-14", union(eleven, fourteen))
    ordered = union(fourteen, rank)
    for cnt in [16, 24, 32]:
        fit(f"forward14-{cnt}", ordered[:cnt])
    backward("seed14", fourteen, original)
    backward("seed11", eleven, original)
    assert len(manifest) == 12
    winner = min(manifest, key=lambda name: manifest[name]["training_uniform_variance"])
    lock = {
        "plan_sha256": digest(HERE / "plan.md"),
        "primary": winner,
        "panels": manifest,
        "reference_sha256": digest(SHARED / "hf131.npz"),
        "training_log": log,
    }
    f = OUT / "freeze.json"
    f.write_bytes((json.dumps(lock, indent=2) + "\n").encode())
    expected = json.loads((HERE / "freeze.json").read_bytes())
    assert winner == expected["primary"] and set(manifest) == set(expected["panels"])
    for label, previous in expected["panels"].items():
        src = next(
            p
            for p in (HERE / "frozen").glob("*.npz")
            if digest(p) == previous["sha256"]
        )
        with np.load(src) as a, np.load(OUT / (label + ".npz")) as b:
            assert np.array_equal(a["bases"], b["bases"])
            for key in ("scores", "constant", "training_uniform_variance"):
                np.testing.assert_allclose(a[key], b[key], rtol=5e-7, atol=5e-7)
            for key in ("uniform", "bounded", "trained"):
                assert np.array_equal(a[key], b[key])
    print(
        "All training panels, scores and allocations reproduced; selected",
        winner,
        flush=True,
    )


if __name__ == "__main__":
    main()

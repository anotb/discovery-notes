import sys, json, os, hashlib
from pathlib import Path
import h5py
import numpy as np

root = Path(__file__).resolve().parent
sys.path.insert(0, str(root.parent))
from experiment import construction, source, google, chen, cast, fetch, multiply

fetch()
head, states, first, step = construction()
variants = {}
for name, source_table in [
    ("AlphaEvolve", google()),
    ("DPS", source("accurate")),
    ("Chen", chen()),
    ("single", head),
]:
    t = cast(source_table)
    variants[name] = ((t, [t], first, step), False)
variants["four_state"] = ((cast(head), [cast(v) for v in states], first, step), True)


def run(u):
    n = u.shape[1]
    nblock = (n + 63) // 64
    padded = np.zeros((128, 64 * nblock), np.float32)
    padded[:76, :n] = u
    high = u.astype("d")
    ref = high.T @ high
    norms = np.linalg.norm(high, axis=0)
    tol = float(100 * np.finfo(float).eps * norms.max() ** 2)
    x = np.ascontiguousarray(padded.reshape(2, 64, nblock, 64).transpose(0, 2, 1, 3))
    ij = list(np.ndindex(nblock, nblock))
    out = {}
    for name in list(variants) + ["BLAS_tiled", "BLAS"]:
        if name == "BLAS":
            g = u.T @ u
        else:
            a = np.stack([x[h, i].T for i, j in ij for h in range(2)])
            b = np.stack([x[h, j] for i, j in ij for h in range(2)])
            if name == "BLAS_tiled":
                v = a @ b
            else:
                formula, switch = variants[name]
                v = np.concatenate(
                    [
                        multiply(a[i : i + 4], b[i : i + 4], formula, switch)
                        for i in range(0, len(a), 4)
                    ]
                )
            # Preserve the precision of each implementation when summing contraction panels.
            g = (
                (v[::2] + v[1::2])
                .reshape(nblock, nblock, 64, 64)
                .transpose(0, 2, 1, 3)
                .reshape(nblock * 64, nblock * 64)[:n, :n]
            )
        err = g - ref
        out[name] = {
            "max_abs": float(np.max(abs(err))),
            "fro": float(np.linalg.norm(err)),
        }
    return {"reference_max_abs_error_allowance": tol, "scores": out}


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(
        description="Rebuild all twelve orbital-overlap comparisons."
    )
    parser.add_argument(
        "input_directory",
        type=Path,
        help="Directory containing the published Li factor files",
    )
    parser.add_argument(
        "--output", type=Path, help="Optional destination for this machine's results"
    )
    args = parser.parse_args()
    inputs = {
        entry["file"]: entry["sha256"]
        for entry in json.loads((root / "reference.json").read_text())
    }
    found = {f.name: f for f in args.input_directory.rglob("BLISS_THC_Femoco_Li_*.h5")}
    if set(inputs) != set(found):
        raise ValueError("Expected all twelve published Li FeMoco input files.")
    results = []
    for name in sorted(inputs):
        f = found[name]
        digest = hashlib.sha256(f.read_bytes()).hexdigest()
        if digest != inputs[name]:
            raise ValueError(f"Input hash mismatch for {name}")
        with h5py.File(f) as h:
            u = h["X2"][()].astype("f")
            assert int(h["nelec"][()]) == 113 and u.shape[0] == 76
        scores = run(u)
        results.append(dict(file=name, sha256=digest, rank=u.shape[1], **scores))
        print(name, {k: v["max_abs"] for k, v in scores["scores"].items()}, flush=True)
    if args.output:
        args.output.write_text(json.dumps(results, indent=2) + "\n", encoding="utf8")

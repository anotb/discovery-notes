"""Score the locked panels once, and cross-check all fixed-sector matrix entries."""

from fit import HERE, SHARED
import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
import numpy as np
from common import ground, read


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def load(p):
    with np.load(p, allow_pickle=False) as z:
        return {k: z[k] for k in z.files}


def evaluate(arr, psi):
    vv = []
    means = []
    for b, f in zip(arr["bases"], arr["scores"], strict=True):
        state = psi.astype(complex)
        for i, axis in enumerate(b):
            if axis == "Z":
                continue
            g = state.reshape(-1, 2, 1 << i)
            u = g[:, 0, :].copy()
            v = g[:, 1, :].copy()
            if axis == "Y":
                v *= -1j
            g[:, 0, :] = (u + v) / np.sqrt(2)
            g[:, 1, :] = (u - v) / np.sqrt(2)
        prob = abs(state) ** 2
        y = prob @ f
        means.append(y)
        vv.append(float(prob @ ((f - y) ** 2)))
    report = {"estimator_mean": float(np.sum(means) + arr["constant"]), "policies": {}}
    for key in ["uniform", "bounded", "trained"]:
        assert arr[key].sum() == 1_000_000
        variance = float(np.sum(np.asarray(vv) / arr[key]))
        report["policies"][key] = dict(
            variance_ha2=variance, rmse_mha=1e3 * np.sqrt(variance)
        )
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "source",
        type=Path,
        help="Original Bravyi et al. RAR or extracted source directory",
    )
    parser.add_argument(
        "--output", type=Path, help="Optional separately saved replay JSON"
    )
    args = parser.parse_args()
    freeze = HERE / "freeze.json"
    f = json.loads(freeze.read_bytes())
    assert len(f["panels"]) == 12
    assert (
        min(f["panels"], key=lambda k: f["panels"][k]["training_uniform_variance"])
        == f["primary"]
    )
    assert digest(HERE / "plan.md") == f["plan_sha256"]
    p = SHARED / "hf131.npz"
    assert digest(p) == f["reference_sha256"]
    all_panels = {"reference131": p}
    for tag, rec in f["panels"].items():
        p = next(
            p for p in (HERE / "frozen").glob("*.npz") if digest(p) == rec["sha256"]
        )
        all_panels[tag] = p
    terms, n = read("LiH", args.source)
    ids, par, sector, src, psi, truth = ground(terms, n, 2)
    spec = importlib.util.spec_from_file_location(
        "check_table_direct", SHARED / "verify.py"
    )
    verifier = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(verifier)
    result = dict(
        primary=f["primary"],
        frozen_manifest_sha256=digest(freeze),
        state=truth,
        panels={},
    )
    for tag, path in all_panels.items():
        arr = load(path)
        assert len(set(arr["bases"])) == len(arr["bases"])
        ref = evaluate(arr, psi)
        assert abs(ref["estimator_mean"] - truth["energy_by_spin_up"][2]) < 1e-10
        err = verifier.check_table(tag, arr, ref, terms, ids, par, sector, src, psi)
        ref.update(count=len(arr["bases"]), max_full_sector_matrix_error=err)
        result["panels"][tag] = ref
        print(
            tag,
            len(arr["bases"]),
            [round(a["variance_ha2"] * 1e6, 6) for a in ref["policies"].values()],
            flush=True,
        )
    ref = result["panels"]["reference131"]["policies"]
    for tag, item in result["panels"].items():
        for k, v in item["policies"].items():
            v["ratio_to_131"] = v["variance_ha2"] / ref[k]["variance_ha2"]
    expected = json.loads((HERE / "results.json").read_bytes())
    assert (
        result["frozen_manifest_sha256"] == expected["frozen_manifest_sha256"]
        and result["primary"] == expected["primary"]
    )
    assert result["panels"].keys() == expected["panels"].keys()
    for tag, item in result["panels"].items():
        other = expected["panels"][tag]
        assert (
            item["count"] == other["count"]
            and item["max_full_sector_matrix_error"] < 1e-11
        )
        np.testing.assert_allclose(
            item["estimator_mean"], other["estimator_mean"], rtol=0, atol=2e-12
        )
        for k, v in item["policies"].items():
            np.testing.assert_allclose(
                v["variance_ha2"],
                other["policies"][k]["variance_ha2"],
                rtol=1e-9,
                atol=1e-16,
            )
    if args.output:
        args.output.write_bytes((json.dumps(result, indent=2) + "\n").encode())
    print("All twelve panels and the 131-setting reference passed.")


if __name__ == "__main__":
    main()

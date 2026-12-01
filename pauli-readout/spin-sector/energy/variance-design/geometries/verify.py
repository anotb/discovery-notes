"""Replay the LiH transfer test from archived coefficients, scores and integer allocations."""
import argparse
from fractions import Fraction
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import sys

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[variable] = "2"

import numpy as np

HERE = Path(__file__).resolve().parent
HUB = HERE.parents[3]
DESIGN = HERE.parent
sys.path.insert(0, str(DESIGN))
from fit import SHARED
from common import ground
from native_check import check as check_native


def module(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    obj = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(obj)
    return obj


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_block(path):
    data = json.loads(path.read_bytes())
    def masks(w):
        return tuple(sum(1 << i for i, c in enumerate(w) if c in letters) for letters in ("XY", "YZ"))
    return {masks(w): Fraction.from_float(float.fromhex(v)) for w, v in data["block_coefficients"].items()}


def check_batch(root):
    lock = json.loads((root / "freeze.json").read_bytes())
    results = json.loads((root / "results.json").read_bytes())
    require(digest(root / "freeze.json") == results["freeze_sha256"], "freeze hash differs")
    require(digest(root / "plan.md") == lock["plan_sha256"], "prospective plan hash differs")
    old = json.loads((DESIGN / "freeze.json").read_bytes())
    require(digest(DESIGN / "freeze.json") == lock["source_protocol_sha256"], "original protocol differs")
    primary = old["primary"]
    primary_file = DESIGN / "frozen" / (primary + ".npz")
    ref_file = SHARED / "hf131.npz"
    require(digest(primary_file) == old["panels"][primary]["sha256"] and
            digest(ref_file) == old["reference_sha256"], "original frozen table differs")
    for label, p in (("32", primary_file), ("131", ref_file)):
        with np.load(p, allow_pickle=False) as z:
            require(z["bases"].tolist() == lock["axes"][label], "original axes differ")
    catalog = json.loads((HUB / "pennylane/geometry/manifest.json").read_bytes())
    records = {r["bond_angstrom"]: r for r in catalog["records"] if r["molecule"] == "LiH"}
    five = {"0.9", "1.11", "1.5", "1.8", "2.1"}
    expected = five if root == HERE else set(records) - five
    require(set(lock["geometries"]) == set(results["geometries"]) == expected, "unexpected geometry set")
    action = module(HUB / "spin-sector/pennylane/actions.py", "signed_modes")
    support = (HUB / "inputs/LiHJW.txt").read_text().splitlines()
    perm = [0, 2, 4, 6, 8, 10, 1, 3, 5, 7, 9, 11]
    relation = action.signed_permutation(support, perm)
    evaluate = module(DESIGN / "evaluate.py", "design_evaluation").evaluate
    check_table = module(SHARED / "verify.py", "score_operator").check_table
    maximum = 0.0
    for bond, rec in lock["geometries"].items():
        path = root / "inputs" / (bond + ".json")
        data = json.loads(path.read_bytes())
        require(digest(path) == rec["source_sha256"] and data["source"] == records[bond]["url"], "input differs")
        require(set(data["native_coefficients"]) == set(relation) and
                set(data["block_coefficients"]) == set(support), "source support differs")
        for w, (old_word, sign) in relation.items():
            require(float.fromhex(data["native_coefficients"][w]) ==
                    sign * float.fromhex(data["block_coefficients"][old_word]), "wrong coefficient sign")
        ham = read_block(path)
        ids, parity, sector, source, psi, truth = ground(ham, 12, 2)
        variances = {}
        for label, spec in rec["panels"].items():
            f = root / "frozen" / spec["file"]
            require(digest(f) == spec["sha256"], "score table differs")
            with np.load(f, allow_pickle=False) as z:
                a = {k: z[k] for k in z.files}
            require(a["bases"].tolist() == lock["axes"][label], "panel axes differ")
            info = evaluate(a, psi)
            delta = check_table(label, a, info, ham, ids, parity, sector, source, psi)
            maximum = max(maximum, delta)
            require(abs(info["estimator_mean"] - truth["energy_by_spin_up"][2]) < 1e-10, "incorrect energy")
            variances[label] = {}
            for policy, calc in info["policies"].items():
                observed = results["geometries"][bond]["panels"][label]["policies"][policy]["variance_ha2"]
                value = calc["variance_ha2"]
                require(abs(value / observed - 1) < 1e-10, "variance differs")
                variances[label][policy] = value
        declared = results["geometries"][bond]["ratios"]
        require(all(abs(variances["32"][k] / variances["131"][k] - v) < 1e-10
                    for k, v in declared.items()), "relative variance differs")
        print(f"{bond} angstrom  {100*(1-declared['uniform']):.2f}% lower equal-shot variance")
    print(f"Maximum full-sector matrix residual {maximum:.3g} Ha")
    check_native(root)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extension", action="store_true", help="replay the subsequent 37-geometry batch")
    opt = parser.parse_args()
    check_batch(HERE / "extension" if opt.extension else HERE)

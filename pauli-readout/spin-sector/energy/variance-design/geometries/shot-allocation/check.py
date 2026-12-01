"""Recompute all 42 ideal variances, paired comparisons and discrete-allocation bounds."""
import csv
from fractions import Fraction
import gzip
import hashlib
import json
import os
from pathlib import Path
import sys

for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"

import numpy as np

HERE = Path(__file__).resolve().parent
GEOM = HERE.parent
sys.path.insert(0, str(GEOM))
from native_check import action, block_wave, native_ground, probs
sys.path.insert(0, str(GEOM.parents[1] / "variance"))
from common import ground

BUDGET = 1_000_000


def require(condition, message):
    if not condition:
        raise ValueError(message)


def checksum(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def close(a, b):
    return np.allclose(a, b, rtol=1e-10, atol=1e-17)


def verify_integer_optimum(variances, counts):
    require(len(variances) == len(counts) and sum(counts) == BUDGET, "wrong allocation budget")
    require(all(type(k) is int and k >= 1 for k in counts), "invalid integer allocation")
    # Exact over the input binary64 variances. Moving a shot cannot help if
    # the largest gain from adding is at most the smallest loss from removing.
    v = [Fraction.from_float(float(value)) for value in variances]
    add = max(x / (k * (k + 1)) for x, k in zip(v, counts))
    remove = min(x / (k * (k - 1)) for x, k in zip(v, counts) if k > 1)
    require(add <= remove, "a single shot transfer reduces variance")


def rotated_probabilities(basis, wave):
    vector = wave.astype(complex)
    for j, axis in enumerate(basis):
        if axis == "Z":
            continue
        pair = vector.reshape(-1, 2, 1 << j)
        even, odd = pair[:, 0, :].copy(), pair[:, 1, :].copy()
        if axis == "Y":
            odd *= -1j
        pair[:, 0, :] = (even + odd) / np.sqrt(2)
        pair[:, 1, :] = (even - odd) / np.sqrt(2)
    return np.abs(vector) ** 2


def main():
    lock = json.loads((HERE / "freeze.json").read_bytes())
    require(checksum(HERE / "plan.md") == lock["plan"], "plan checksum differs")
    require(lock["floor"] == 1e-6 and lock["shots"] == BUDGET, "allocation rule differs")
    archive = json.loads(gzip.decompress((HERE / "oracle.json.gz").read_bytes()))["bonds"]
    with (HERE / "outcomes.csv").open() as stream:
        csv_rows = list(csv.DictReader(stream))
    by_bond = {r["bond_angstrom"]: r for r in csv_rows}
    catalog = json.loads((GEOM.parents[3] / "pennylane/geometry/manifest.json").read_bytes())["records"]
    expected = {r["bond_angstrom"] for r in catalog if r["molecule"] == "LiH"}
    require(len(csv_rows) == 42 and set(by_bond) == set(lock["bonds"]) == set(archive) == expected,
            "incomplete or duplicated catalog rows")
    ids = np.arange(4096, dtype=np.int32)
    pop = np.array([i.bit_count() for i in range(4096)], dtype=np.int8)
    parity = 1 - 2 * (pop % 2)
    gains, practical, mixed = [], [], []
    max_difference = max_bias = max_rounding = 0.
    for bond, frozen in lock["bonds"].items():
        root = GEOM if frozen["stage"] == "first5" else GEOM / "extension"
        old_lock = json.loads((root / "freeze.json").read_bytes())
        old_results = json.loads((root / "results.json").read_bytes())["geometries"][bond]
        source = root / "inputs" / (bond + ".json")
        require(checksum(source) == old_lock["geometries"][bond]["source_sha256"], "coefficient file differs")
        data = json.loads(source.read_bytes())
        s, native, energy, _ = native_ground(data)
        block_states, coefficients = block_wave(s, native)
        terms = {action(w): Fraction.from_float(float.fromhex(v)) for w, v in data["block_coefficients"].items()}
        _, _, _, _, block, truth = ground(terms, 12, 2)
        require(abs(energy - truth["energy_by_spin_up"][2]) < 1e-10, "ground energies differ")
        cache = {}
        variances = {}
        for label, rules in frozen["tables"].items():
            spec = old_lock["geometries"][bond]["panels"][label]
            scores = root / "frozen" / spec["file"]
            require(checksum(scores) == rules["hash"] == spec["sha256"], "score archive differs")
            saved = archive[bond]["panels"][label]
            with np.load(scores, allow_pickle=False) as arr:
                vari, means = [], []
                for axis, f in zip(arr["bases"], arr["scores"]):
                    if axis not in cache:
                        direct = probs(axis, block_states, coefficients, ids, parity, pop)
                        rotated = rotated_probabilities(axis, block)
                        cache[axis] = (direct, rotated)
                    pa, pb = cache[axis]
                    mu = pa @ f
                    variance = pa @ ((f - mu) ** 2)
                    independent = pb @ ((f - pb @ f) ** 2)
                    max_difference = max(max_difference, abs(variance - independent))
                    require(close(variance, independent), "native and block variances disagree")
                    vari.append(variance)
                    means.append(mu)
                max_bias = max(max_bias, abs(energy - (float(arr["constant"]) + sum(means))))
                V = np.asarray(vari)
                require(close(V, saved["per_setting_variance"]), "per-setting variances differ")
                verify_integer_optimum(saved["per_setting_variance"], saved["optimal_integer_shots"])
                proxy = np.maximum(arr["training_group_variances"], lock["floor"])
                verify_integer_optimum(proxy, rules["allocation"])
                require(int(np.sum(arr["training_group_variances"] < lock["floor"])) == rules["floored"] == 0,
                        "floor binding differs")
                require(np.array_equal(rules["allocation"], arr["trained"]), "training allocation differs")
                vals = {"continuous_oracle": float(np.sqrt(V).sum()**2 / BUDGET),
                        "integer_oracle": float(np.sum(V / saved["optimal_integer_shots"])),
                        "hf_floor": float(np.sum(V / rules["allocation"]))}
                for k in ("uniform", "bounded", "trained"):
                    vals[k] = float(np.sum(V / arr[k]))
                    require(close(vals[k], old_results["panels"][label]["policies"][k]["variance_ha2"]),
                            "previous allocation does not replay")
                require(all(close(v, saved[k]) for k, v in vals.items()), "reported variance differs")
                max_rounding = max(max_rounding, vals["integer_oracle"] / vals["continuous_oracle"] - 1)
                variances[label] = vals
        a, b = variances["32"], variances["131"]
        ratios = {p: a[p] / b[p] for p in a}
        ratios["implementable_floor32_to_oracle131"] = a["hf_floor"] / b["continuous_oracle"]
        ratios["implementable_trained32_to_oracle131"] = a["trained"] / b["continuous_oracle"]
        for k, v in ratios.items():
            require(close(v, archive[bond]["ratios"][k]), "archived ratio differs")
            require(close(100*(1-v), float(by_bond[bond][k + "_reduction_pct"])), "CSV ratio differs")
        gains.append(100*(1-ratios["continuous_oracle"]))
        practical.append(100*(1-ratios["hf_floor"]))
        mixed.append(100*(1-ratios["implementable_floor32_to_oracle131"]))
    require(max_bias < 1e-10, "score-mean discrepancy")
    print(f"Verified {len(gains)} geometries, {2*len(gains)} oracle and {2*len(gains)} proxy integer allocations.")
    for name, values in [("Oracle vs oracle", gains), ("HF vs HF", practical), ("HF 32 vs oracle 131", mixed)]:
        print(f"{name}: {min(values):.2f}% to {max(values):.2f}% lower variance.")
    print(f"Maximum relative integer penalty {max_rounding:.3g}; maximum mean error {max_bias:.3g} Ha; "
          f"maximum per-setting cross-check error {max_difference:.3g} Ha².")


if __name__ == "__main__":
    main()

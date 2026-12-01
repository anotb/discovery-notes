"""Replay the frozen score tables and independently check their sector operator matrices."""

import argparse
from fractions import Fraction
from hashlib import sha256
import importlib.util
import json
from pathlib import Path

from common import HERE, SHOTS, read, ground, walsh, score, freeze_scores
import numpy as np


def exact_scores(label):
    if label in ("rref11", "rref12"):
        spec = importlib.util.spec_from_file_location(
            "energy_certificate", HERE.parent / "verify.py"
        )
        verifier = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(verifier)
        cert = json.loads((HERE.parent / f"scores-{label[-2:]}.json").read_bytes())
        den = int(cert["common_denominator"])
        tables = np.array(
            [[float(Fraction(c, den)) for c in row] for row in verifier.tabulate(cert)]
        )
        return tables, cert["settings"], 0.0
    if label == "independent640":
        cert = json.loads((HERE / "independent640.json").read_bytes())
        coeff = np.zeros((12, 4096))
        den = int(cert["coefficient_denominator"])
        for k, word, num in cert["terms"]:
            assert all(p == "I" or p == b for p, b in zip(word, cert["settings"][k]))
            coeff[k, sum(1 << j for j, v in enumerate(word) if v != "I")] += float(
                Fraction(num, den)
            )
        return np.array([walsh(row) for row in coeff]), cert["settings"], 0.0
    if label in ("literal131", "sector14"):
        filename = {
            "literal131": "LiH-archived-literal.npz",
            "sector14": "LiH-sector-all.npz",
        }[label]
        with np.load(SHOTS / filename, allow_pickle=False) as f:
            arr = {k: f[k] for k in f.files}
        t = []
        for a, b in zip(arr["indptr"][:-1], arr["indptr"][1:]):
            c = np.zeros(4096)
            np.add.at(c, arr["x"][a:b] | arr["z"][a:b], arr["c"][a:b])
            t.append(walsh(c))
        return np.array(t), arr["bases"], arr["constant"]
    return None


def check_table(label, t, ref, terms, ids, par, sector, src, psi):
    control = exact_scores(label)
    if control:
        a, b, c = control
        assert np.array_equal(t["bases"], b) and t["constant"] == c
        np.testing.assert_allclose(t["scores"], a, atol=1e-13, rtol=1e-13)
    fresh = freeze_scores(t["scores"], t["bases"], t["constant"])
    for key in ["uniform", "bounded"]:
        assert np.array_equal(t[key], fresh[key])
    xs = []
    zs = []
    c = []
    ptr = [0]
    max_dropped = 0.0
    group_vars = []
    group_means = []
    for basis, table in zip(t["bases"], t["scores"], strict=True):
        trans = sum(1 << i for i, b in enumerate(basis) if b in "XY")
        zm = sum(1 << i for i, b in enumerate(basis) if b in "YZ")
        # Verify a second way: invert the complete outcome table to a Pauli polynomial.
        fourier = walsh(table) / 4096
        idx = np.flatnonzero(abs(fourier) > 1e-14)
        max_dropped = max(max_dropped, float(abs(fourier[abs(fourier) <= 1e-14]).sum()))
        xs.extend(idx & trans)
        zs.extend(idx & zm)
        c.extend(fourier[idx])
        ptr.append(len(c))
        state = psi.astype(complex)
        for k, axis in enumerate(basis):
            if axis == "Z":
                continue
            aa = state.reshape(-1, 2, 1 << k)
            u = aa[:, 0, :].copy()
            v = aa[:, 1, :].copy()
            if axis == "Y":
                v *= -1j
            aa[:, 0, :] = (u + v) / np.sqrt(2)
            aa[:, 1, :] = (u - v) / np.sqrt(2)
        p = abs(state) ** 2
        mu = p @ table
        group_means.append(mu)
        group_vars.append(p @ ((table - mu) ** 2))
    assert max_dropped < 1e-11
    arr = dict(
        x=np.array(xs),
        z=np.array(zs),
        c=np.array(c),
        indptr=np.array(ptr),
        constant=t["constant"],
        bases=t["bases"],
        uniform=t["uniform"],
        coefficient_only=t["bounded"],
    )
    independent = score(terms, arr, ids, par, sector, src, psi)
    assert independent["full_sector_operator_error"] < 1e-11
    np.testing.assert_allclose(
        sum(group_means) + t["constant"], ref["estimator_mean"], atol=1e-11, rtol=0
    )
    for key, pol in ref["policies"].items():
        assert t[key].sum() == 1_000_000 and min(t[key]) >= 1
        value = float(np.sum(np.array(group_vars) / t[key]))
        np.testing.assert_allclose(value, pol["variance_ha2"], atol=1e-16, rtol=1e-9)
        if key != "trained":
            other = independent["policies"][
                "coefficient_only" if key == "bounded" else "uniform"
            ]["variance_hartree_squared"]
            np.testing.assert_allclose(value, other, atol=1e-16, rtol=1e-9)
    return independent["full_sector_operator_error"]


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    a = p.parse_args()
    terms, n = read("LiH", a.source)
    ids, par, sector, src, psi, _ = ground(terms, n, 2)
    for label, ref in json.loads((HERE / "results.json").read_bytes()).items():
        file = HERE / (label + ".npz")
        assert sha256(file.read_bytes()).hexdigest() == ref["frozen_sha256"]
        with np.load(file, allow_pickle=False) as z:
            t = {k: z[k] for k in z.files}
        err = check_table(label, t, ref, terms, ids, par, sector, src, psi)
        print(
            label,
            "variance at uniform shots",
            ref["policies"]["uniform"]["variance_ha2"],
            "maximum sector operator error",
            err,
        )

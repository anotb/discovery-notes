"""Rebuild the estimators from the published coefficients and replay both Born statistics."""

import argparse
import json
from pathlib import Path

from freeze import HERE, digest, read, rebuild_and_check
from score import ground, score
import numpy as np

LOCK = "4c7b4ad8e21c075d9830e336ae5c04246a59158cee6e347c698bd1b730dfe797"


def near(actual, expected):
    if isinstance(expected, dict):
        assert actual.keys() == expected.keys()
        for key in expected:
            near(actual[key], expected[key])
    else:
        np.testing.assert_allclose(actual, expected, rtol=1e-9, atol=2e-12)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "source",
        type=Path,
        help="Original Bravyi et al. RAR or its extracted directory",
    )
    args = parser.parse_args()
    lockfile = HERE / "freeze.json"
    assert digest(lockfile) == LOCK
    plans = json.loads(lockfile.read_bytes())
    reference = json.loads((HERE / "results.json").read_bytes())
    for mol, e in [("LiH", 2), ("H2O", 5)]:
        terms, n = read(mol, args.source)
        schedules = {
            k: rebuild_and_check(mol, terms, n, k, v)
            for k, v in plans["molecules"][mol].items()
        }
        ids, par, sector, src, psi, state = ground(terms, n, e)
        state["energy_by_spin_up"] = {
            str(k): v for k, v in state["energy_by_spin_up"].items()
        }
        near(state, reference["molecules"][mol]["state"])
        for name, arr in schedules.items():
            actual = score(terms, arr, ids, par, sector, src, psi)
            near(actual, reference["molecules"][mol]["estimators"][name])
            print(
                name,
                *[
                    f"{v['variance_hartree_squared']:.12g}"
                    for v in actual["policies"].values()
                ],
            )
    print(
        "All eight frozen estimators, two allocations each, full-sector matrices and Born checks passed."
    )


if __name__ == "__main__":
    main()

"""Replay the frozen first sub-one-percent global lower bound for IEEE 118 API."""
from fractions import Fraction
import hashlib
import importlib.util
import json
from pathlib import Path
from zipfile import ZipFile

from flint import fmpq as Q, fmpq_mat as Matrix


HERE = Path(__file__).resolve().parent
MODEL = HERE.parent.parent


def module_at(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


seed = module_at("seed_localization", HERE.parent / "verify.py")
ac = module_at("ac_118", MODEL / "verify.py")


def check_leaf(raw, domain, expected, record):
    w = json.loads(raw)
    assert w["domain"] == domain and not w.get("obbt")
    assert not w.get("cross_cuts") and not w.get("rank_cuts")
    base, buses, gens, branches, costs = ac.read_case(MODEL, record)
    for busid, (low, high) in domain.items():
        at_bus = [g for g in gens if g[0] == int(busid)]
        assert len(at_bus) == 1
        g = at_bus[0]
        g[4], g[3] = max(g[4], Q(low)), min(g[3], Q(high))
        assert g[4] <= g[3]

    H, G, B, constant = ac.build_lagrangian(base, buses, gens, branches, costs, w)
    constant = ac.add_generator_current_envelopes(H, G, B, constant, base, buses, gens, costs, w)
    constant = ac.add_branch_current_envelopes(H, constant, base, buses, branches, w)
    matrix, norm_limit, _ = ac.eliminate_zero_current(H, G, B, buses, gens)
    assert matrix == matrix.transpose()

    n, den = matrix.nrows(), w["denominator"]
    factor = Matrix(n, n)
    assert len(w["cholesky_lower"]) == n
    for i, row in enumerate(w["cholesky_lower"]):
        assert len(row) == i + 1
        for j, integer in enumerate(row):
            factor[i, j] = Q(integer, den)
    shift = Q(w["psd_shift_numerator"], den)
    assert shift >= 0
    error = matrix - factor*factor.transpose()
    for i in range(n):
        error[i, i] += shift
    error_norm = max(sum(abs(error[i, j]) for j in range(n)) for i in range(n))
    bound = (constant - (shift + error_norm)*norm_limit)*w["objective_scale"]
    assert bound == Q(expected)
    return Fraction(str(bound))


def main():
    if not __debug__:
        raise SystemExit("Run normal Python to enable all arithmetic and coverage checks.")
    record = json.loads((MODEL / "endpoints.json").read_bytes())
    tree = json.loads((HERE / "tree.json").read_bytes())
    upper = Fraction(record["upper_rational"])
    assert tree["source_sha256"] == record["input_sha256"] and tree["case"] == record["case"]
    assert Fraction(tree["upper_rational"]) == upper < 249616

    # The range proofs hold for every feasible state costing <= 249616 USD/h.
    # Existence of the cheaper feasible upper endpoint therefore includes the optimum.
    for bus, sign, bound in ((69,-1,-138), (8,1,-284), (113,-1,-162)):
        minimum = seed.verify(f"Q{bus}-{sign}", {}, (bus,sign,249616))
        assert minimum >= bound
    _, _, gens, _, _ = ac.read_case(MODEL, record)
    original = {}
    for g in gens:
        busid = str(int(g[0]))
        original[busid] = None if busid in original else (int(g[4].floor()), int(g[3].ceil()))
    assert original["8"] == (-300,300)
    assert original["69"] == (-300,300)
    assert original["113"] == (-168,200)
    stack = [
        (f"r{a}{b}", {
            "8": [-284,12] if a == 0 else [12,300],
            "69": [-300,-125] if b == 0 else [-125,138],
            "113": [-168,162],
        })
        for a in (0,1) for b in (0,1)
    ]
    leaves, splits = tree["leaves"], tree["splits"]
    assert not set(leaves).intersection(splits)
    seen, bounds = set(), []
    with ZipFile(HERE / "witnesses.zip") as archive:
        assert sorted(archive.namelist()) == sorted(k + ".json" for k in leaves)
        while stack:
            label, box = stack.pop()
            assert label not in seen
            seen.add(label)
            if label in splits:
                bus, pivot = splits[label]
                assert original[bus] is not None
                low, high = box.get(bus, original[bus])
                assert type(pivot) is int and low < pivot < high
                # Both children include the boundary. Outside the original physical
                # range, any outward-rounded integer endpoint is clipped in check_leaf.
                stack.extend(((label+".0", {**box, bus:[low,pivot]}),
                              (label+".1", {**box, bus:[pivot,high]})))
                continue
            entry = leaves[label]
            assert entry["domain"] == box
            raw = archive.read(label + ".json")
            assert hashlib.sha256(raw).hexdigest() == entry["sha256"]
            value = check_leaf(raw, box, entry["lower_rational"], record)
            bounds.append(value)
            print(f"{label}: {float(value):.9f} USD/h")
    assert seen == set(leaves).union(splits)
    lower = min(bounds)
    assert lower == Fraction(tree["lower_rational"])
    assert lower < upper and 100*lower > 99*upper
    gap = (upper-lower)/upper
    print(f"{len(bounds)} leaf proofs and complete domain coverage accepted.")
    print(f"Global lower bound >= {lower.numerator*10**9//lower.denominator/10**9:.9f} USD/h.")
    print(f"Relative width {(100*float(gap)):.9f}% of the published feasible upper bound.")


if __name__ == "__main__":
    main()

"""Replay the two-schedule, three-noise-channel BB90 comparison using the pinned upstream checkout."""
from collections import Counter
from fractions import Fraction
from pathlib import Path
import argparse
import json
import sys
import tempfile

# Every individual Pauli alternative has probability (units / 15) times the
# error probability of its physical channel.
GATES = {"DEPOLARIZE2": (0, 1), "DEPOLARIZE1": (1, 5),
         "X_ERROR": (2, 15), "Z_ERROR": (2, 15)}
EXAMPLES = {"135602/064351": "baseline", "214603/063452": "selected"}


def rate_vectors(circuit, model):
    import stim
    from fault_sites import fault_sites

    rates = {}
    for explanation in circuit.explain_detector_error_model_errors():
        label = 0
        for item in explanation.dem_error_terms:
            target = item.dem_target
            if target.is_relative_detector_id():
                label ^= 1 << target.val
            else:
                assert target.is_logical_observable_id()
                label ^= 1 << (model.nrows + target.val)
        vector = [0, 0, 0]
        for location in explanation.circuit_error_locations:
            channel, units = GATES[location.instruction_targets.gate]
            vector[channel] += units
        assert label not in rates
        rates[label] = tuple(vector)

    # Independently propagate each Pauli through the circuit. Keeping just
    # one channel's noise instructions in a pass isolates that channel.
    for channel in range(3):
        filtered = stim.Circuit()
        for op in circuit:
            if op.name not in GATES or GATES[op.name][0] == channel:
                filtered.append(op)
        weights, _, _, _ = fault_sites(filtered)
        assert set(weights) <= set(rates)
        assert all(weights[label] == vector[channel] for label, vector in rates.items())

    labels = [h | (l << model.nrows) for h, l in zip(model.h, model.l)]
    assert set(labels) == set(rates)
    return [rates[label] for label in labels]


def expand(factors):
    result = {(0, 0, 0): 1}
    for gate, idle, spam in factors:
        new = Counter()
        for (g, i, s), value in result.items():
            new[g + 1, i, s] += value * gate
            new[g, i + 1, s] += value * idle
            new[g, i, s + 1] += value * spam
        result = {term: value for term, value in new.items() if value}
    return result


def build(code, basis, folder):
    import bb6_depth7 as bb
    from cdist import problem

    px, pz = [tuple(map(int, side)) for side in code.split("/")]
    circuit = bb.build("bb90", basis, 1, schedule=bb.to_dicts(px, pz))
    path = folder / "circuit.stim"
    circuit.to_file(path)
    model = problem.load_dem_problem(str(path))
    return circuit, model


def symmetries(model):
    import bb6_depth7 as bb
    from run_parallel import sym_of

    translations = bb.translations("bb90")
    # First three shifts of the 15-by-3 torus are (0,1), (0,2), (1,0).
    symmetry, options = sym_of(model, [translations[0], translations[2]])
    assert symmetry["ok"]
    return symmetry, options


def polynomial(code, basis, folder):
    from cdist import lift

    circuit, model = build(code, basis, folder)
    rates = rate_vectors(circuit, model)
    symmetry, options = symmetries(model)
    supports, _ = lift.enumerate_solutions(
        model, 9, k_table=2, cover=True, colmaps=symmetry["colmaps"], **options
    )
    assert supports and min(map(len, supports)) == 9
    patterns = Counter(tuple(sorted(rates[j] for j in support)) for support in supports)
    total = Counter()
    for factors, multiplicity in patterns.items():
        for term, value in expand(factors).items():
            total[term] += value * multiplicity
    return total


def as_poly(data):
    poly = Counter({tuple(map(int, k.split(","))): v for k, v in data.items()})
    assert all(min(k) >= 0 and sum(k) == 9 and isinstance(v, int) and v > 0 for k, v in poly.items())
    return poly


def value(poly, rates):
    g, i, s = rates
    return sum(v * g**a * i**b * s**c for (a, b, c), v in poly.items())


def certificate(data):
    reference, selected = as_poly(data["baseline"]), as_poly(data["selected"])
    assert len(reference) == 52 and len(selected) == 35
    assert selected.keys() <= reference.keys()
    assert all(selected[term] < count for term, count in reference.items())
    ratio, term = max((Fraction(selected[k], v), k) for k, v in reference.items())
    assert (ratio, term) == (Fraction(35044, 59707), (6, 0, 3))
    assert min(g for g, i, s in selected) == 2
    print(f"All 52 active monomial coefficients decrease. Largest individual ratio {ratio} for {term}.")
    print(f"Equal-rate reduction {1 - sum(selected.values()) / sum(reference.values()):.8%}.")
    groups = data["uniform_classes"]
    polynomials = {name: as_poly(group["coefficients"]) for name, group in groups.items()}
    members = {code: name for name, group in groups.items() for code in group["schedules"]}
    assert len(members) == sum(len(group["schedules"]) for group in groups.values()) == 160
    assert len(set(tuple(sorted(p.items())) for p in polynomials.values())) == 13
    assert polynomials[members["135602/064351"]] == reference
    assert polynomials[members["214603/063452"]] == selected
    survivors = {name for name, p in polynomials.items()
                 if not any(other != name and q <= p for other, q in polynomials.items())}
    assert survivors == {"A", "B", "C"}
    for name, p in polynomials.items():
        if name not in survivors:
            assert any(polynomials[alternative] <= p for alternative in survivors)
    for name, rates in {"A": (1, 1, 1), "B": (1, 2, 1), "C": (8, 1, 50)}.items():
        values = {key: value(p, rates) for key, p in polynomials.items()}
        assert [key for key, v in values.items() if v == min(values.values())] == [name]
        assert len(groups[name]["schedules"]) == 8
        print(f"At rates {rates}, class {name} uniquely minimizes the 13 polynomials.")
    return members, polynomials


def has_light_witness(model, cache):
    from cdist import search

    # Equality of packed full detector and logical masks makes witness reuse exact.
    assert model.nrows == 90 and model.nobs == 8
    columns = sorted(h | (l << 90) for h, l in zip(model.h, model.l))
    key = b"".join(column.to_bytes(13, "little") for column in columns)
    if key in cache:
        return cache[key]
    _, options = symmetries(model)
    engine = search.Searcher(model, **options)
    table = search.Table(model, 2)
    engine.add_table(table, exact=True)
    try:
        out = engine.search(8, exclusions=False, cover=True)
    finally:
        table.free()
    if out["best"] is None:
        assert out["status"] == "exhausted"
        cache[key] = False
    else:
        assert any(len(s) <= 8 and search.verify(model, s) for s in out["solutions"])
        cache[key] = True
    return cache[key]


def check_all_uniform(members, folder):
    import bb6_depth7 as bb

    schedules = {"/".join("".join(map(str, side)) for side in pair) for pair in bb.all_valid()}
    assert len(schedules) == 8496 and set(members) <= schedules
    cache = {}
    for number, code in enumerate(sorted(schedules - set(members)), 1):
        assert any(has_light_witness(build(code, basis, folder)[1], cache) for basis in "XZ"), code
        if number % 1000 == 0:
            print(f"Checked {number} lower-distance schedules", flush=True)
    print("Every one of the other 8,336 uniform schedules has a witness of at most eight faults.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("upstream", nargs="?", type=Path, help="path to the pinned tropidist checkout")
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--certificate", action="store_true", help="verify the stored integer polynomials only")
    modes.add_argument("--rates", nargs=3, type=Fraction, metavar=("GATE", "IDLE", "RESET_READOUT"),
                       help="select the best uniform class at three strictly positive relative error rates")
    modes.add_argument("--qualifiers", action="store_true", help="rebuild all 160 distance-nine polynomials")
    modes.add_argument("--all", action="store_true", help="also screen every other legal uniform schedule")
    args = parser.parse_args()
    data = json.loads(Path(__file__).with_name("noise_channels.json").read_text())
    members, polynomials = certificate(data)
    if args.rates:
        if min(args.rates) <= 0:
            parser.error("the uniform-class selection rule requires all three relative rates to be positive")
        scores = {name: value(polynomials[name], args.rates) for name in "ABC"}
        best = min(scores.values())
        for name, score in scores.items():
            if score == best:
                schedules = data["uniform_classes"][name]["schedules"]
                print(f"Optimal class {name} (representative {schedules[0]}), coefficient {best / (2 * 15**9)}.")
        return
    if args.certificate:
        return
    if args.upstream is None:
        parser.error("provide the tropidist checkout or pass --certificate")
    upstream = args.upstream.resolve()
    sys.path[:0] = [str(upstream), str(upstream / "papers")]
    with tempfile.TemporaryDirectory() as temporary:
        folder = Path(temporary)
        cases = members if args.qualifiers or args.all else EXAMPLES
        for number, code in enumerate(sorted(cases), 1):
            rebuilt = sum((polynomial(code, b, folder) for b in "XZ"), Counter())
            assert rebuilt == polynomials[members[code]], code
            if number % 20 == 0:
                print(f"Rebuilt {number} uniform schedules", flush=True)
        print(f"All {len(cases)} reconstructed polynomials agree exactly.")
        if args.all:
            check_all_uniform(members, folder)


if __name__ == "__main__":
    main()

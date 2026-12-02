"""Finite positive thermal mixtures and an exact limiting comparator. Requires python-flint."""
import argparse
import json
from pathlib import Path
from flint import arb, ctx, fmpq


def rat(n, d=1):
    return arb(fmpq(n, d))


def endpoint_heats(weights, modes):
    assert all(isinstance(w, int) and w > 0 for w in weights)
    assert all(w >= v for w, v in zip(weights, weights[1:]))
    n = len(weights)
    work = sum(weights)
    decays = [(-rate/n).exp() for rate, _ in modes]
    inputs = [(-(-rate/n).expm1())*gain/rate for rate, gain in modes]
    states = [arb(0) for _ in modes]
    out = []
    for w in weights:
        power = rat(w*n, work)**2
        states = [d*s + gain*power for d, s, gain in zip(decays, states, inputs)]
        out.append(sum(states))
    return out


def check_finite(weights, fast, slow, gain, comparator, milestones):
    modes = [(fast, fast), (slow, gain)]
    ending = endpoint_heats(weights, modes)[-1]
    # An interior maximum on a stage is impossible for a decreasing staircase.
    controlled = endpoint_heats(comparator, modes)
    comparator_peak = max(v.upper() for v in controlled)
    squared_norm = sum(g*h * (-(-(a+b)).expm1()) / (a+b)
                       for a, g in modes for b, h in modes)
    l_bound, u_bound = rat(1103059, 1000000), rat(1103063, 1000000)
    witness_ratio = ending / comparator_peak
    rms = (2/l_bound.sqrt() - 2/u_bound.sqrt()).sqrt()
    optimal_ratio = l_bound * (ending/u_bound - 2*squared_norm.sqrt()*rms) / comparator_peak
    separation = (ending/u_bound - comparator_peak) / (2*squared_norm.sqrt())
    assert separation > 0
    q_bound = 2/l_bound.sqrt() - 1/u_bound.sqrt() - separation**2/4
    assert q_bound > 0
    family_lower = 1 / q_bound**2
    for value, threshold in zip((witness_ratio, optimal_ratio, family_lower), milestones):
        assert value > arb(threshold)
    return witness_ratio, optimal_ratio, family_lower


def limiting(weights):
    k = rat(36, 25)
    cut = 1-2*arb(2).log()/k
    assert cut > 0
    p0 = 1/(1+k*cut)
    f_squared = (1+k*cut)/k**2
    n, total = len(weights), sum(weights)
    powers = [rat(n*w, total)**2 for w in weights]
    ideal_end = powers[-1] + k*sum(powers)/n
    exact_ideal_oracle = 1/f_squared
    assert ideal_end/exact_ideal_oracle > arb("1.1572")
    # Analytic comparator for a finite fast mode and strictly positive slow rate.
    fast, slow = arb(1000), rat(1, 1000)
    compar_upper = (1 + k*p0/fast)/f_squared
    end = endpoint_heats(weights, [(fast,fast), (slow,k)])[-1]
    finite = end / compar_upper
    assert finite > arb("1.1555")
    return ideal_end / exact_ideal_oracle, finite


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("witness", type=Path,
                        default=Path(__file__).resolve().parents[1]/"upper"/"witness1024.json",
                        nargs="?")
    args = parser.parse_args()
    ctx.prec = 100
    weights = json.loads(args.witness.read_text())["weights"]
    print("limiting witness; finite 1000/.001 witness", limiting(weights))
    large = [1403,1363,1297,1185,1127,1074,1024,978,936,896,860,827,797,769,743,720]
    mild = [1498,1397,1276,1133,1046,1009,975,944,915,890,866,845,826,808,793,779]
    print("witness; exact single optimum; enlarged-family lower")
    print("16 and 1/4", check_finite(weights, arb(16), rat(1,4), arb(2), large,
                                     ("1.1245", "1.1177", "1.103074")))
    print("8 and 1/2", check_finite(weights, arb(8), rat(1,2), arb(2), mild,
                                     ("1.1116", "1.1056", "1.10305")))

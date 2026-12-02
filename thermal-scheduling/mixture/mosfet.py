"""Reproduce fixed-resistance conduction-pulse calculations on the four-mode datasheet model."""
import argparse
import json
from pathlib import Path
from flint import arb, ctx
from finite import endpoint_heats, rat


def check(witness, source=Path(__file__).with_name("mosfet.json")):
    ctx.prec = 100
    data = json.loads(source.read_text())
    profiles = json.loads(witness.read_text())["weights"]
    thermal_resistances = [arb(x) for x in data["resistance_K_per_W"]]
    time_constants = [arb(x) for x in data["time_constants_sec"]]
    lower, upper = rat(1103059,10**6), rat(1103063,10**6)
    rms = (2/lower.sqrt()-2/upper.sqrt()).sqrt()
    results = {}
    for row in data["pulses"]:
        ms, endpoint = row["duration_ms"], row["evaluation_step"]
        assert 0 < endpoint <= len(profiles)
        time = rat(endpoint, len(profiles))
        rates = [rat(ms,1000)/v for v in time_constants]
        modes = [(a, a*r) for a, r in zip(rates, thermal_resistances)]
        candidate = endpoint_heats(profiles, modes)[endpoint-1]
        cap = max(x.upper() for x in endpoint_heats(row["comparator_weights"], modes))
        norm = sum(g*h*(-(-(a+b)*time).expm1())/(a+b)
                   for a,g in modes for b,h in modes).sqrt()
        ratios = candidate/cap, lower*(candidate/upper-2*norm*rms)/cap
        results[ms] = ratios
        print(ms, "ms: witness, exact scalar optimizer:", *ratios)
    assert results[10][0] > arb("1.11217") and results[10][1] > arb("1.10545")
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("witness",type=Path,nargs="?",
                        default=Path(__file__).resolve().parents[1]/"upper"/"witness1024.json")
    check(parser.parse_args().witness)

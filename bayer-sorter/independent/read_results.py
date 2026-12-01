"""Recompute color scores and unit-cell transmission differences from the raw fluxes."""
import argparse
import json
from pathlib import Path
from statistics import mean

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("file", type=Path, nargs="?", default=Path(__file__).with_name("audit1400.json"))
parser.add_argument("--check675", type=Path, default=Path(__file__).with_name("check675.json"))
args = parser.parse_args()
data = json.loads(args.file.read_text(encoding="utf8"))
crosscheck = json.loads(args.check675.read_text(encoding="utf8"))
for name, wavelengths in data["predeclared_wavelengths_nm"].items():
    if any("candidate" not in data["rows"].get(str(w), {}) for w in wavelengths):
        continue
    totals = []
    print(f"\n{name}, {data['actual_terms']} reciprocal lattice vectors")
    print("design         blue %     green %       red %     worst %")
    scores = {}
    for key in ("parent", "candidate"):
        bands = [[], [], []]
        powers = []
        for w in wavelengths:
            quadrants = data["rows"][str(w)][key]["transmission"]
            if w == 675 and key == "candidate":
                print("675 nm raw total T per polarization, before correction:",
                      [round(sum(q), 7) for q in quadrants])
                quadrants = crosscheck["rows"]["1400_parent_at_candidate_depth"]["candidate_via_translation"]
                alt = crosscheck["rows"]["1200_candidate"]["quadrants"]
                assert abs(mean(q[3] for q in quadrants) - mean(q[3] for q in alt)) < 0.0001
            powers.extend(sum(q) for q in quadrants)
            band = 0 if w < 500 else 1 if w < 600 else 2
            quadrants_for_band = ((0,), (1, 2), (3,))[band]
            bands[band].append(mean(sum(q[c] for c in quadrants_for_band) for q in quadrants))
        bands = [100 * mean(values) for values in bands]
        scores[key] = min(bands)
        print(f"{key:10s}" + "".join(f"{x:12.6f}" for x in [*bands, scores[key]]))
        totals.append(powers)
        assert abs(scores[key] / 100 - data["panels"][name][key]["metric"]) < 1e-12
    difference = scores["candidate"] - scores["parent"]
    drift = max(abs(candidate - parent) for parent, candidate in zip(*totals)) * 100
    print(f"Gain {difference:.6f} percentage points")
    print(f"Largest total-transmission discrepancy across wavelengths and polarizations {drift:.6f} percentage points")

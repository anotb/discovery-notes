"""Recompute the blind scores and energy checks with just Python's standard library."""
import argparse
from pathlib import Path
from statistics import mean
import json

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("file",type=Path,nargs="?",default=Path(__file__).with_name("results.json"))
args = parser.parse_args()
data = json.loads(args.file.read_text(encoding="utf8"))
waves = [438,462,538,562,638,662]
scores = {}
print("name       blue %    green %      red %    worst %   max |R+T-1|, pp")
for design in ("parent","candidate"):
    channels=[]
    residuals=[]
    for index,w in enumerate(waves):
        row=data["rows"][str(w)][design]
        channels_for_color=((0,),(1,2),(3,))[index//2]
        channels.append(mean(sum(q[j] for j in channels_for_color) for q in row["quadrants"]))
        residuals.extend(abs(sum(q)+r-1) for q,r in zip(row["quadrants"],row["reflection"]))
    bands=[mean(channels[i:i+2]) for i in (0,2,4)]
    scores[design]=min(bands)
    assert abs(scores[design]-data["panels"][design]["score"]) < 1e-12
    print(f"{design:9s}" + "".join(f"{value*100:11.6f}" for value in [*bands,scores[design],max(residuals)]))
print(f"Worst-color change {100*(scores['candidate']-scores['parent']):+.6f} percentage points.")
drift=max(abs(sum(qp)-sum(qc)) for w in waves for qp,qc in zip(
    data["rows"][str(w)]["parent"]["quadrants"],data["rows"][str(w)]["candidate"]["quadrants"]))
print(f"Largest difference in unit-cell transmitted power {drift*100:.6f} percentage points.")
red_residual=max(abs(sum(q)+R-1) for w in (638,662) for name in scores
                 for q,R in zip(data["rows"][str(w)][name]["quadrants"],data["rows"][str(w)][name]["reflection"]))
print(f"Largest energy-balance residual on the limiting red wavelengths {100*red_residual:.6f} percentage points.")
normalized_red = {}
for design in scores:
    normalized_red[design] = mean(q[3]/(sum(q)+R) for w in (638,662)
        for q,R in zip(data["rows"][str(w)][design]["quadrants"],data["rows"][str(w)][design]["reflection"]))
print(f"Energy-normalized red sensitivity check {100*(normalized_red['candidate']-normalized_red['parent']):+.6f} percentage points.")

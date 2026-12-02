"""Rebuild the same-check time-correlation counts from either published hardware ZIP."""
import argparse
from collections import Counter
from contextlib import ExitStack
import hashlib
import json
import math
from pathlib import Path
import re
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
LAGS = (2, 3, 6, 12, 24)
HOLDOUT = {14, 22, 30, 38, 46}
HISTORICAL = "superdense"
RECENT = "fine_tuning"
FILES = "counts.json"


def aggregate(rows, lag):
    entries = [r["lags"][str(lag)] for r in rows if str(lag) in r["lags"]]
    shots = sum(r["shots"] for r in rows if str(lag) in r["lags"])
    total = {k: sum(v[k] for v in entries) for k in ("n", "s", "q", "x2", "y2", "same")}
    n, s, q = (total[k] for k in ("n", "s", "q"))
    if n == 0:
        return {}
    return dict(
        shots=shots, comparisons=n, score=s, covariance=s/n,
        same_shot_coincidence=total["same"]/n, cross_shot_coincidence=(total["same"]-s)/n,
        correlation=s/math.sqrt(total["x2"]*total["y2"]),
        p_upper=math.exp(-max(s, 0)**2/(2*q)) if q else 1.0,
    )


def primary(rows):
    hist = Counter()
    for r in rows:
        if r.get("midpoint_hist"):
            hist.update({int(k): v for k, v in r["midpoint_hist"].items()})
    signed = sum(k*v for k, v in hist.items())
    squares = sum(k*k*v for k, v in hist.items())
    num = sum(hist.values())
    # A pair score lies in [-36,+36], for 36 coordinates observed twice.
    return signed/(72*num), math.exp(-max(signed, 0)**2/(2*squares)), 2*num


def show(rows):
    for study in (HISTORICAL, RECENT):
        study_rows = [r for r in rows if r["study"] == study]
        if not study_rows:
            continue
        print(study, "archive")
        if study == HISTORICAL:
            print("  pooled acquisitions:", json.dumps(aggregate(study_rows, 6), sort_keys=True))
        for condition in sorted({r["condition"] for r in study_rows}):
            cohort = [r for r in study_rows if r["condition"] == condition]
            if study == RECENT:
                m, p, shots = primary(cohort)
                print(f"  {condition} held-out midpoint: {shots:,} shots; excess={10000*m:.3f}/10000; p <= {p:.4g}")
            print(" ", condition, "all-offset lag 6:", json.dumps(aggregate(cohort, 6), sort_keys=True))


def read_run(study, root, read, members):
    import numpy as np
    import stim

    dem_names = sorted(n for n in members if n.startswith(root+"/decoding_results/") and n.endswith("/error_model.dem"))
    assert len(dem_names) == (4 if study == HISTORICAL else 2)
    names = [root+"/"+name for name in ("metadata.json", "circuit_ideal.stim", "detection_events.b8")] + dem_names
    blobs = {name:read(name) for name in names}
    fingerprint = hashlib.sha256()
    for name, data in sorted(blobs.items()):
        fingerprint.update(name.encode("utf-8")+b"\0"+hashlib.sha256(data).digest())

    metadata = json.loads(blobs[names[0]])
    circuit = stim.Circuit(blobs[names[1]].decode("utf-8"))
    coords = circuit.get_detector_coordinates()
    layers = {}
    for idx, values in coords.items():
        x,y,t,kind = map(int,values)
        assert [x,y,t,kind] == values
        checks = layers.setdefault(t,{})
        assert (x,y,kind) not in checks
        checks[x,y,kind] = idx
    spans = {}
    for name in dem_names:
        model = stim.DetectorErrorModel(blobs[name].decode("utf-8"))
        assert model.num_detectors == circuit.num_detectors
        declared = model.get_detector_coordinates()
        assert all(not declared[i] or declared[i] == v for i,v in coords.items())
        largest = 0
        for instruction in model.flattened():
            if instruction.type != "error":
                continue
            # The components separated by ^ still belong to one independent fault.
            times = [int(coords[t.val][2]) for t in instruction.targets_copy() if t.is_relative_detector_id()]
            if times:
                largest = max(largest, max(times)-min(times))
        spans[name.split("/")[-2]] = largest
    span = max(spans.values())

    interior = sorted(layers)[1:-1]
    keys = sorted(layers[interior[0]])
    assert len(keys) == 18 and all(sorted(layers[t]) == keys for t in interior)
    assert interior == list(range(min(interior), max(interior)+1))
    idx = np.array([[layers[t][k] for k in keys] for t in interior])
    shots = metadata["shots"]
    packed = np.frombuffer(blobs[names[2]], np.uint8).reshape(shots,-1)
    assert shots % 2 == 0 and packed.shape[1] == (circuit.num_detectors+7)//8
    detector = ((packed[:,idx//8] >> (idx%8).astype(np.uint8)) & 1).astype(np.int8)
    difference = detector[1::2]-detector[::2]
    parts = root.split("/")
    record = dict(study=study, condition=parts[1], basis=metadata["basis"],
                  rounds=metadata["rounds"], shots=shots, run=root, spans=spans,
                  sha256=fingerprint.hexdigest(), lags={})
    for lag in LAGS:
        # Removing the first 'span' layers from each block isolates the two colours.
        times = [t for t in interior if t+lag in interior and t%lag >= span]
        if not times:
            continue
        early = [t-interior[0] for t in times]
        late = [t+lag-interior[0] for t in times]
        e, l = difference[:,early], difference[:,late]
        same = int((detector[:,early]*detector[:,late]).sum())
        s = (e*l).sum(axis=(1,2))
        record["lags"][str(lag)] = dict(n=shots*len(keys)*len(times),
            s=int(s.sum()), q=int(s@s), same=same, x2=int((e*e).sum()), y2=int((l*l).sum()))
    if study == RECENT and metadata["rounds"] in HOLDOUT:
        lag = 6
        t = (min(interior)+max(interior)-1-lag)//2 - interior[0]
        assert lag-1 > span
        s = (difference[:,t:t+2]*difference[:,t+lag:t+lag+2]).sum(axis=(1,2))
        record["midpoint_hist"] = {str(int(k)):int(v) for k,v in zip(*np.unique(s, return_counts=True))}
    return record


def from_source(path, study):
    if study == HISTORICAL:
        pattern = r"google_superdense_color_code_d3_d5/dataset_[0-3]/d5/[XZ]/r\d\d/metadata\.json"
    else:
        pattern = r"color_code_distance_5/traditional_calibration(?:_and_rl_fine_tuning)?/[XZ]/r\d\d\d/metadata\.json"
    with ExitStack() as cleanup:
        if path.is_dir():
            members = [p.relative_to(path).as_posix() for p in path.rglob("*") if p.is_file()]
            def read(name):
                return (path/name).read_bytes()
        else:
            archive = cleanup.enter_context(ZipFile(path))
            members = archive.namelist()
            read = archive.read
        roots = sorted(n.rsplit("/",1)[0] for n in members if re.fullmatch(pattern,n) and
                       (study != RECENT or "/r006/" not in n))
        assert len(roots) == (120 if study == HISTORICAL else 44), (study,len(roots))
        return [read_run(study,root,read,members) for root in roots]


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--superdense", type=Path, help="2024 ZIP, or a directory containing its extracted root")
    p.add_argument("--fine-tuning", type=Path, help="2026 v2 ZIP, or a directory containing its extracted root")
    args = p.parse_args()
    frozen = json.loads((HERE/FILES).read_bytes())["runs"]
    for study,path in [(HISTORICAL,args.superdense),(RECENT,args.fine_tuning)]:
        if path:
            rebuilt = from_source(path,study)
            assert rebuilt == [r for r in frozen if r["study"]==study]
            print("Verified original bytes, model support and counts for",len(rebuilt),study,"runs.")
    old = [r for r in frozen if r["study"]==HISTORICAL]
    new = [r for r in frozen if r["study"]==RECENT]
    assert len(old)==120 and len(new)==44
    x = aggregate(old,6)
    assert x["shots"] == 4400000 and x["comparisons"] == 316800000 and x["score"]==24567
    assert x["p_upper"] < 4.4e-13
    show(frozen)


if __name__ == "__main__":
    main()

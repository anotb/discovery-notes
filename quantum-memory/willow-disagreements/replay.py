"""Count the four Willow decoder calls against the recorded observable."""
import argparse
import hashlib
import json
from pathlib import Path
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
PREFIX = "surface_code_distance_3_5_7/traditional_calibration_and_rl_fine_tuning/d7_0+0j"
DECODERS = ("alphaqubit2_decoder", "tesseract_decoder_with_frequency_calibrated_prior",
            "tesseract_decoder_with_si1000_prior", "sparse_blossom_decoder_with_si1000_prior")

def count(read):
    result = {}
    for basis in ("X", "Z"):
        for rounds in range(10, 151, 20):
            run = f"{basis}/r{rounds:03}"
            names = [f"{PREFIX}/{run}/decoding_results/{model}/obs_flips_predicted.b8" for model in DECODERS]
            names.append(f"{PREFIX}/{run}/obs_flips_actual.b8")
            data = [read(n) for n in names]
            assert all(len(a) == 100000 and max(a) <= 1 for a in data)
            table = [[0, 0] for _ in range(16)]
            for a, t, s, b, truth in zip(*data):
                table[(a << 3) | (t << 2) | (s << 1) | b][truth] += 1
            result[run] = {"truth_counts":table,"input_sha256":[hashlib.sha256(a).hexdigest() for a in data]}
    return result

def summarize(runs):
    all_counts = [[sum(run["truth_counts"][i][v] for run in runs.values()) for v in (0, 1)] for i in range(16)]
    baseline = sum(n[1 - (i >> 3)] for i, n in enumerate(all_counts))
    best = sum(min(n) for n in all_counts)
    correct = all_counts[7][0] + all_counts[8][1]
    wrong = all_counts[7][1] + all_counts[8][0]
    assert sum(map(sum, all_counts)) == 1600000 and best == baseline == 90853
    assert (correct, wrong) == (18563, 13393)
    print(f"1,600,000 shots; AlphaQubit 2: {baseline:,} errors; optimum fixed Boolean rule: {best:,}.")
    print(f"When all three alternatives disagree with AlphaQubit 2: {correct:,} right, {wrong:,} wrong.")

if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("zip", type=Path, nargs="?", help="Original Google release, record 18896801")
    args = ap.parse_args()
    saved = json.loads((HERE / "counts.json").read_bytes())
    if args.zip:
        with ZipFile(args.zip) as archive:
            assert count(archive.read) == saved
    summarize(saved)

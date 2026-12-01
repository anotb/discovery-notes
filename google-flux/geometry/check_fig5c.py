"""Recover the 12 local charge occupations directly from the Fig. 5b,c hardware words."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

INPUTS = Path(__file__).resolve().parents[1] / "inputs"
HASHES = {
    "fig5bc_raw_bitstrings_initial_string.pkl": "77415f98bde7a0ec84b10cb5b957327b7999a0ef8524ee2c5888bfda1c4ada34",
    "fig5bc_raw_bitstrings_no_initial_string.pkl": "08c3548a2bfc7e00e716d7cc16150965b9273364ee389398b2307d61757eab4b",
    "fig5b_heatmap_results.pkl": "8eb6a137a1394d99a9299dd13df64eede4da9b99122c23b3c9dcb6bfe5dc5b00",
    "fig5c_results.pkl": "349ecadbc2da4bf38fdaf753e5e7518d7210ac6c14d68019b378aee86c1059a9",
}


def read_frame(path):
    with path.open("rb") as f:
        if hashlib.file_digest(f, "sha256").hexdigest() != HASHES[path.name]:
            raise ValueError(f"File does not match pinned Zenodo member: {path.name}")
        f.seek(0)
        return pd.read_pickle(f)


VERTICES = (0, 2, 4, 10, 12, 14, 20, 22, 24, 30, 32, 34)
LINKS = tuple(range(1, 35, 2))
INCIDENT = {
    vertex: tuple(link for link in LINKS if
                  (link // 5 == vertex // 5 and abs(link - vertex) == 1)
                  or (link % 5 == vertex % 5 and abs(link - vertex) == 5))
    for vertex in VERTICES
}


def extract(raw_path):
    results = []
    data = read_frame(raw_path)
    for _, row in data.iterrows():
        positions = {int(label): i for i, label in enumerate(row.qubit_order)}
        assert set(positions) == set(range(35))
        ancillas = sum(1 << positions[label] for label in range(0, 35, 2))
        stars = [sum(1 << positions[link] for link in INCIDENT[v]) for v in VERTICES]
        raw = np.asarray(row.results)
        block_counts = []
        block_survivors = []
        for chunk in np.split(raw, 30):
            words = chunk[(chunk & ancillas) == 0]
            assert words.size
            counts = [np.count_nonzero(np.bitwise_count(words & mask) & 1) for mask in stars]
            if row.initial_state == "wala+string":
                for vertex in (2, 32):
                    j = VERTICES.index(vertex)
                    counts[j] = words.size - counts[j]
            block_counts.append(counts)
            block_survivors.append(words.size)
        totals = np.sum(block_counts, axis=0)
        mean_probabilities = np.mean(np.array(block_counts) / np.array(block_survivors)[:, None], axis=0)
        results.append(dict(lam=float(row["lambda"]), step=int(row.step),
                            total=int(raw.size), passed=sum(block_survivors),
                            counts={str(v): int(c) for v, c in zip(VERTICES, totals)},
                            compile_mean=dict(zip(map(str, VERTICES), mean_probabilities))))
    return results


def compare(results, plotted, string):
    for _, row in plotted.iterrows():
        if (row.initial_state == "wala+string") != string:
            continue
        series = sorted((r for r in results if r["lam"] == row["lambda"]), key=lambda r: r["step"])
        observations = np.array([[r["compile_mean"][str(v)] for v in VERTICES] for r in series])
        sites = {"A1": [14], "A2": [10], "Avac": [10, 14]}[row.site_label]
        curve = observations[:, [VERTICES.index(v) for v in sites]].mean(axis=1)
        error = np.max(np.abs(curve - np.array(row.results)))
        assert error < 1e-14
        print(f"{row.site_label} lambda={row['lambda']:.2f}, sites={sites}, "
              f"max error={error:.2g}, first={curve[0]:.9f}, last={curve[-1]:.9f}", flush=True)


def compare_heatmap(directory, inputs):
    members = [directory / f"vertex-counts-{arm}.json" for arm in ("initial_string", "no_initial_string")]
    if not all(p.exists() for p in members):
        return
    string, vacuum = [json.loads(p.read_text()) for p in members]
    for _, row in read_frame(inputs / "fig5b_heatmap_results.pkl").iterrows():
        s, v = [next(r for r in arm if r["step"] == row.steps and r["lam"] == row["lambda"])
                for arm in (string, vacuum)]
        curve = np.array([v["compile_mean"][str(j)] - s["compile_mean"][str(j)] for j in VERTICES])
        error = np.max(np.abs(curve - row["A_v differences"]))
        assert error < 1e-14
        print(f"Fig. 5b lambda={row['lambda']:.2f}, max error={error:.2g}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("preparation", choices=["initial_string", "no_initial_string"])
    parser.add_argument("--inputs", type=Path, default=INPUTS)
    parser.add_argument("--output-dir", type=Path, default=Path(__file__).parent)
    args = parser.parse_args()
    stem = f"fig5bc_raw_bitstrings_{args.preparation}"
    recovered = extract(args.inputs / f"{stem}.pkl")
    args.output_dir.mkdir(exist_ok=True, parents=True)
    (args.output_dir / f"vertex-counts-{args.preparation}.json").write_text(
        json.dumps(recovered, indent=2) + "\n", encoding="utf8")
    compare(recovered, read_frame(args.inputs / "fig5c_results.pkl"), args.preparation == "initial_string")
    compare_heatmap(args.output_dir, args.inputs)

"""Replay the proposed Fig. 4 Hadamard-ancilla bit slot on deposited integer words.

Inputs are the Fig4.zip pickle members and fig4_results.pkl from Zenodo 15008487.
Reads pandas 2.x frames using an allowlist. The model predictions use no fits.
"""

import argparse
import gzip
from collections import defaultdict
from itertools import combinations
import hashlib, json, pickle, re
from pathlib import Path
import numpy as np


class FrameReader(pickle.Unpickler):
    allowed = {
        "builtins": {"slice"},
        "pandas.core.frame": {"DataFrame"},
        "pandas.core.internals.managers": {"BlockManager"},
        "pandas._libs.internals": {"_unpickle_block"},
        "pandas.core.indexes.base": {"_new_Index", "Index"},
        "pandas.core.indexes.range": {"RangeIndex"},
        "numpy": {"dtype", "ndarray"},
    }

    def find_class(self, module, name):
        permitted = self.allowed.get(module, set())
        if module in ("numpy.core.numeric", "numpy._core.numeric"):
            permitted = {"_frombuffer"}
        if module in ("numpy.core.multiarray", "numpy._core.multiarray"):
            permitted = {"_reconstruct", "scalar"}
        if name not in permitted:
            raise pickle.UnpicklingError(f"unexpected global {module}.{name}")
        return super().find_class(module, name)


def load(path):
    with path.open("rb") as file:
        return FrameReader(file).load()


def checksum(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def parse_order(slot, reverse=False):
    labels = list(range(35))
    labels.insert(slot, "a")
    return labels[::-1] if reverse else labels


def timestamp_zero(words, probe):
    # Use the deposit's LSB-first convention via unpackbits, distinct from
    # the packed-mask strategy used for the later measurements.
    bits = np.unpackbits(
        words.astype("<u8").view("u1").reshape(-1, 8), axis=1, bitorder="little"
    )[:, :36]
    rows = []
    for reverse in (False, True):
        for slot in range(36):
            labels = parse_order(slot, reverse)
            keep = ~bits[:, [labels.index(x) for x in range(0, 35, 2)]].any(axis=1)
            a = bits[:, labels.index("a")]
            z = bits[:, labels.index(probe)]
            phase = np.array_split(np.arange(len(words)), 2)
            parts = [indices[keep[indices]] for indices in phase]
            if any(len(sub) == 0 for sub in parts):
                continue
            real, imag = [1 - 2 * np.mean(a[sub] ^ z[sub]) for sub in parts]
            accept = float(keep.mean())
            # At time zero local autocorrelation = 1+0i; good parsings
            # should also report high acceptance before any evolution.
            loss = (1 - real) ** 2 + imag**2 + (1 - accept) ** 2
            rows.append(
                dict(
                    slot=slot,
                    reverse=reverse,
                    loss=float(loss),
                    first=float(real),
                    second=float(imag),
                    accept=accept,
                )
            )
    return sorted(rows, key=lambda r: r["loss"])


def encode_stats(total, nplus):
    return [int(total), int(total - 2 * nplus)]


def components(blocks):
    arr = np.array(blocks, dtype=np.int64)
    assert arr.shape == (30, 2) and np.all(arr[:, 0] > 0)
    ratios = arr[:, 1] / arr[:, 0]
    first = arr[:15]
    second = arr[15:]
    return dict(
        first_equal=float(ratios[:15].mean()),
        second_equal=float(ratios[15:].mean()),
        first_pooled=float(first[:, 1].sum() / first[:, 0].sum()),
        both_equal=float(ratios.mean()),
        shots=arr[:, 0].tolist(),
        sums=arr[:, 1].tolist(),
    )


def q23_stats(words):
    # Only bits 25..30 change across the nearby maps. Gather a joint histogram
    # of 23..30 under the portion of the postselection shared by all models.
    cands = np.arange(256)
    common = sum(1 << i for i in (*range(0, 24, 2), 24, 31, 33, 35))
    groups = defaultdict(list)
    for batch in np.array_split(words, 30):
        w = batch[(batch & common) == 0]
        table = np.bincount(((w >> 23) & 255).astype("int64"), minlength=256)
        for a, poss in [(25, list(combinations(range(26, 31), 2))), (30, [(26, 28)])]:
            parity = ((cands >> (a - 23)) ^ cands) & 1
            for i, j in poss:
                keep = (cands & ((1 << (i - 23)) | (1 << (j - 23)))) == 0
                sub = table * keep
                label = f"a{a}-keep{i}-{j}"
                groups[label].append(encode_stats(sub.sum(), sub @ parity))
        # Throw away the heralds entirely but keep exactly the same parity bits.
        for a in (25, 30):
            groups[f"a{a}-raw"].append(
                encode_stats(len(batch), (((batch >> 23) ^ (batch >> a)) & 1).sum())
            )
    return {name: components(stat) for name, stat in groups.items()}


def control_stats(words, labels, q):
    a = labels.index("a")
    z = labels.index(q)
    herald = sum(1 << labels.index(j) for j in range(0, 35, 2))
    blocks = []
    for batch in np.array_split(words, 30):
        kept = batch[(batch & herald) == 0]
        blocks.append(encode_stats(len(kept), (((kept >> z) ^ (kept >> a)) & 1).sum()))
    return {"listed": components(blocks)}


def read(raw, summary_path, filenames):
    ref = load(summary_path)
    reference = {}
    for row in ref.itertuples(index=False):
        for q, v in zip(row.qubit_index, row.ZZ):
            reference[row.he, row.step, int(q)] = float(v)
    result = {"summary_sha256": checksum(summary_path), "files": []}
    parsed = []
    for name in sorted(filenames):
        path = raw / name
        h, q = re.fullmatch(
            r"fig4_raw_data_he_([\d.]+)_qubit_(\d+)\.pkl", path.name
        ).groups()
        h, q = float(h), int(q)
        if q != 23 and (q not in (15, 19, 21, 25) or h not in (0.1, 0.6, 1.4)):
            continue
        if q == 23 and h not in (0.1, 0.4, 0.6, 0.8, 1.4, 0, 0.2):
            continue
        frame = load(path)
        assert set(frame.he) == {h} and set(frame.qubit) == {q}
        f = dict(file=path.name, sha256=checksum(path), probe=q, h=h, steps=[])
        print(path.name, flush=True)
        for row in frame.itertuples(index=False):
            labels = list(row.qubit_order)
            slot = labels.index("a")
            assert labels == parse_order(slot)
            assert row.results.ndim == 1 and row.results.dtype == np.dtype("int64")
            assert row.results.max() < 1 << 36 and row.results.min() >= 0
            if row.steps == 0:
                f.update(slot=slot, slot_scan=timestamp_zero(row.results, q))
            if (h, row.steps, q) not in reference:
                continue
            stats = (
                q23_stats(row.results)
                if q == 23
                else control_stats(row.results, labels, q)
            )
            f["steps"].append(
                dict(
                    step=int(row.steps),
                    reference=reference[h, row.steps, q],
                    stats=stats,
                )
            )
        result["files"].append(f)
    return result


def summarize_checked(d):
    stats = {}
    for file in d["files"]:
        # This control does not consult the processed curve.
        if file["probe"] == 23:
            assert file["slot"] == 30 and file["slot_scan"][0]["slot"] == 25
            assert not file["slot_scan"][0]["reverse"]
        for step in file["steps"]:
            for policy, counts in step["stats"].items():
                full = components(list(zip(counts["shots"], counts["sums"])))
                if file["probe"] == 23 and step["step"] > 0:
                    for avg in (
                        "first_equal",
                        "first_pooled",
                        "second_equal",
                        "both_equal",
                    ):
                        stats.setdefault((policy, avg), []).append(
                            full[avg] - step["reference"]
                        )
    rmse = lambda label, avg: float(np.mean(np.square(stats[label, avg])) ** 0.5)
    assert len(stats["a25-keep27-29", "first_equal"]) == 27
    for avg in ("first_equal", "first_pooled"):
        corrected = rmse("a25-keep27-29", avg)
        nominal = rmse("a30-keep26-28", avg)
        swap = rmse("a25-keep26-28", avg)
        assert corrected < 0.012 and nominal > 0.44 and swap > 0.23
        print(
            f"{avg}: inserted {corrected:.6f}; declared {nominal:.6f}; simple swap {swap:.6f}"
        )
    ranks = sorted(
        (rmse(k, avg), k)
        for k, avg in stats
        if avg == "first_equal" and k.startswith("a25-keep")
    )
    assert ranks[0][1] == "a25-keep27-29" and len(ranks) == 10
    print("Local herald mask runner-up:", ranks[1])
    for file in d["files"]:
        if file["probe"] == 23:
            continue
        best = file["slot_scan"][0]["loss"]
        assert any(
            r["loss"] == best and r["slot"] == file["slot"] and not r["reverse"]
            for r in file["slot_scan"]
        )

    print("Seven Q23 time-zero diagnostics and 27 nonzero-time Q23 points verified.")


def make_compact(d):
    for file in d["files"]:
        for step in file["steps"]:
            for row in step["stats"].values():
                for k in ("first_equal", "first_pooled", "both_equal", "second_equal"):
                    del row[k]
        for candidate in file["slot_scan"]:
            for k in ("first", "second", "loss", "accept"):
                candidate[k] = round(candidate[k], 12)
    return d


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable Python assertions to check the replay.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw-dir", type=Path)
    parser.add_argument("--summary", type=Path)
    args = parser.parse_args()
    if bool(args.raw_dir) != bool(args.summary):
        parser.error("Supply --raw-dir and --summary together.")
    saved = json.loads(
        gzip.decompress(Path(__file__).with_name("counts.json.gz").read_bytes())
    )
    if args.raw_dir:
        rebuilt = make_compact(
            read(args.raw_dir, args.summary, [f["file"] for f in saved["files"]])
        )
        assert rebuilt == saved, (
            "Archived counts, curve, time-zero diagnostics, or source hashes differ"
        )
        print("Reconstructed all saved counts and source fingerprints.")
    summarize_checked(saved)

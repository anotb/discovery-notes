# /// script
# requires-python = ">=3.11"
# dependencies = ["numpy>=2.0", "scipy>=1.14"]
# ///
"""Recalculate preselected Fig. 5 graph events from 1,800 hardware compilation blocks."""
import argparse
import csv
import json
from pathlib import Path

from by_compile import process
from score import graph_events, score_file


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--report", type=Path, help="write all block-level results for the plotting script")
    ap.add_argument("--csv", type=Path, help="write one row per experimental condition")
    args = ap.parse_args()
    folder = Path(__file__).resolve().parent / "data"
    bits, events = graph_events()
    results, table = [], []
    for block_path in sorted(folder.glob("*.batches.npz")):
        rows = process(block_path, bits, events)
        source = block_path.with_suffix("").with_suffix(".hist.json")
        pooled = score_file(source, bits, events, sensitivities=False)
        for row, pool in zip(rows, pooled, strict=True):
            compiled = row["compiled_mean"]
            record = {k:row[k] for k in ("initial_state","he","lambda","dt","step","shots_before","shots_after")}
            for metric in ("connected","original","connected_original_absent","straight","product_connected","excess","A1","A2"):
                entry = compiled[metric]
                record[metric] = entry["mean"]
                record[metric+"_se"] = entry["se_across_compilations"]
            record["unfiltered_pooled_connected"] = pool["unfiltered"]["count"]["connected"]/pool["unfiltered"]["shots"]
            record["heralded_pooled_connected"] = pool["ancillas_zero"]["count"]["connected"]/pool["ancillas_zero"]["shots"]
            table.append(record)
        results.extend(rows)
    assert len(table)==60 and len(results)==60
    assert sum(r["shots_before"] for r in table)==254184510
    assert sum(r["shots_after"] for r in table)==658268
    endpoints = {r["initial_state"]:r for r in table if r["step"]==9 and r["lambda"]==.5}
    for condition, expected in [("wala+string",.2051023),("wala+no_string",.0736249)]:
        row = endpoints[condition]
        assert abs(row["connected"]-expected) < 1e-6
        print(f"{condition}: {row['shots_after']:,} accepted, any {row['connected']:.4%}, original {row['original']:.4%}")
    if args.report:
        args.report.write_text(json.dumps({"rows":results},separators=(",",":"))+"\n", encoding="utf-8")
    if args.csv:
        with args.csv.open("w",newline="",encoding="utf-8") as fp:
            writer=csv.DictWriter(fp,fieldnames=list(table[0]))
            writer.writeheader()
            writer.writerows(table)


if __name__=="__main__":
    main()

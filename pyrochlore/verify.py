"""Verify the full 28-term pyrochlore energy certificate."""

import argparse
import json
from itertools import product
from pathlib import Path
from crown_matrix import canonical, certify, GRID, DELTA
from vector_terms import vector_gram, VECTOR_DEN

HERE = Path(__file__).resolve().parent


def main():

    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mask", help="Verify just one six-character 0/1 sector.")
    ap.add_argument(
        "--integer-gram",
        action="store_true",
        help="Use signed-int64 dot products. This can be much slower than the exact binary64 path.",
    )
    ap.add_argument(
        "--output", type=Path, help="Optionally save the sector receipts as JSON."
    )
    args = ap.parse_args()
    c = json.loads((HERE / "candidate.json").read_text())
    scale = c["parameter_denominator"]
    masks = sorted(set(canonical(m) for m in product([0, 1], repeat=6)))
    assert len(masks) == 13
    if args.mask:
        masks = [tuple(map(int, args.mask))]
    records = []
    for mask in masks:
        B, d = vector_gram(
            mask, c["parameter_numerators"], scale, c["target_numerator"]
        )
        rec = certify(B, VECTOR_DEN * scale, args.integer_gram)
        rec["mask"] = "".join(map(str, mask))
        records.append(rec)
        print(rec, flush=True)
    if not args.mask:
        multiplicity = {
            m: sum(canonical(x) == m for x in product([0, 1], repeat=6)) for m in masks
        }
        assert (
            sum(multiplicity[m] * r["dimension"] for m, r in zip(masks, records))
            == 48620
        )
        if args.output:
            args.output.write_text(
                json.dumps(
                    {
                        "grid": GRID,
                        "shift_grid": DELTA,
                        "target": [c["target_numerator"], scale],
                        "sectors": records,
                    },
                    indent=2,
                )
                + "\n"
            )


if __name__ == "__main__":
    main()

"""Deduce six distinct roots of the periodic finite-circuit curve from outward integer bounds."""

import argparse
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
SHARED = HERE.parent / "graph-certified"


def derive(files):
    table = {}
    for file in files:
        raw = json.loads(file.read_bytes())
        for row in raw if isinstance(raw, list) else [raw]:
            assert row["decimal_scale"] == 10**12
            assert (
                row["input_sha256"]
                == "0527cb5090dd5420a6169f0fc7b34394f0aac0c7aac686534ba9847ad7538541"
            )
            key = row["star_coupling"], row["steps"]
            lo, hi = row["lower_outward"], row["upper_outward"]
            assert 0 <= lo <= hi <= 10**12
            if key in table:
                a, b = table[key]
                lo, hi = max(lo, a), min(hi, b)
                assert lo <= hi
            table[key] = lo, hi
    for j, sign in ((0, 1), (2, -1), (4, 1), (5, -1), (8, 1), (14, -1)):
        l4, h4 = table[j, 4]
        l8, h8 = table[j, 8]
        lo, hi = l8 - h4, h8 - l4
        assert (lo > 0) if sign > 0 else (hi < 0)
        print(f"J={j:2d}  F(J) in [{lo}, {hi}] / 10^12")
    print("F(5*pi) = F(0), giving six sign-changing intervals within one 5*pi period.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    parser = argparse.ArgumentParser()
    parser.add_argument("extra", type=Path, nargs="*", help="step 4/8 records at J=14")
    args = parser.parse_args()
    old = [
        "js2-step4-cap64.json",
        "js2-cap256.json",
        "js4-step4-cap64.json",
        "js4-cap256.json",
        "js5-step4-cap128.json",
        "js5-step8-cap192.json",
    ]
    files = [SHARED / item for item in old]
    files += [HERE / "js0-cap96.json", HERE / "js8-cap192.json"]
    files += args.extra or [HERE / "js14-t4-cap128.json", HERE / "js14-t8-cap192.json"]
    derive(files)

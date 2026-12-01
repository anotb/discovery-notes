# /// script
# requires-python = ">=3.12,<3.13"
# dependencies = ["numpy==2.5.5", "scipy==1.18.1", "python-flint==0.9.0", "numba==0.68.1", "llvmlite==0.50.0"]
# ///
"""Verify the signed-star words and the exact phase acquired after a 5π coupling shift."""

from copy import deepcopy
from functools import reduce
from hashlib import sha256
import json
from operator import xor
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
SHARED = HERE.parent / "graph-certified"
if not (SHARED / "control.py").is_file():
    SHARED = (
        HERE.parents[1] / "submissions/hub/string-breaking/resonances/graph-certified"
    )
sys.path.insert(0, str(SHARED))
from control import check_gate_order
from compare import BASE, parse_rotations, set_star_coupling


def check():
    raw = (BASE / "inputs/lgt49-t4-cap33.json").read_bytes()
    assert (
        sha256(raw).hexdigest()
        == "0527cb5090dd5420a6169f0fc7b34394f0aac0c7aac686534ba9847ad7538541"
    )
    cfg = json.loads(raw)
    for j in (0, 8, 14, 15):
        varied = deepcopy(cfg)
        set_star_coupling(varied, j)
        for a, b in zip(cfg["trotter_step"], varied["trotter_step"]):
            if a[0] in ("zz", "z1"):
                assert a[:-1] == b[:-1] and a[-1] * j == 2 * b[-1]
            else:
                assert a == b
        check_gate_order(varied, j)
    # Each signed non-singleton Z word gains i times that signed Pauli.
    star = [
        (sum(1 << q for q in qubits), v)
        for qubits, v in parse_rotations(cfg)["Z"]
        if len(qubits) > 1
    ]
    assert len(star) == 30
    assert sum(v < 0 for _, v in star) == 2
    assert reduce(xor, (mask for mask, _ in star)) == 0
    assert len(star) % 4 == 2
    print("Signed star product is I; the full interior Z layer at J+5*pi differs by -I.")


if __name__ == "__main__":
    assert __debug__
    check()

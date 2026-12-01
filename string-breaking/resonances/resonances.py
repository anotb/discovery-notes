"""Hold the circuit fixed and change the star coupling from the first to the second resonance."""
import argparse
import json
from hashlib import sha256
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "connectivity/matched-links"))
from compare import PUBLIC, run


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cap", type=int, default=64)
    ap.add_argument("--order", default="column")
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()
    raw = (PUBLIC/"inputs/lgt49-t4-cap33.json").read_bytes()
    case = json.loads(raw)
    assert case["params"]["J_s"] == 2 and case["params"]["h_E"] == 4
    count = 0
    for gate in case["trotter_step"]:
        if gate[0] in {"zz", "z1"}:
            assert abs(gate[-1]) == 2
            gate[-1] *= 2
            count += 1
    assert count == 30
    case["params"]["J_s"] = 4
    result = run(case, args.cap, 8, args.order)
    result.update(source_sha256=sha256(raw).hexdigest(), params=case["params"],
                  variation="Double all 30 signed star angles. Same compiled partition and time step.")
    args.output.write_text(json.dumps(result, indent=2)+"\n", encoding="utf-8")


if __name__ == "__main__":
    main()

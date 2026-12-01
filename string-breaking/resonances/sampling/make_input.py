"""Build a raw-gate-only second-resonance input from the QArena reconstruction."""

import json
from hashlib import sha256
from pathlib import Path

HERE = Path(__file__).resolve().parent
MODEL = HERE.parents[1]
SOURCE = MODEL / "inputs" / "lgt49-t4-cap33.json"
DESTINATION = HERE / "js4-raw-circuit.json"
SOURCE_HASH = "0527cb5090dd5420a6169f0fc7b34394f0aac0c7aac686534ba9847ad7538541"


def second_resonance(source):
    assert source["params"] == {"J_p": 1, "J_s": 2, "h_E": 4, "h_M": 1, "dt": "1/10"}
    output = {
        key: source[key]
        for key in (
            "qubits",
            "lattice_sites",
            "static_charges",
            "qubit_links",
            "string_links",
            "string_qubits",
            "partition_pairs",
            "two_qubit_gates_per_step",
            "source_paper",
            "source_license",
            "license",
            "notice",
        )
    }
    output["instance"] = "derived-js4-gate-list"
    output["source_instance"] = source["instance"]
    output["source_sha256"] = SOURCE_HASH
    output["params"] = dict(source["params"], J_s=4)
    output["trotter_step"] = []
    changed = 0
    for gate in source["trotter_step"]:
        if gate[0] in {"zz", "z1"}:
            assert abs(gate[-1]) == 2
            output["trotter_step"].append([*gate[:-1], 2 * gate[-1]])
            changed += 1
        else:
            output["trotter_step"].append(gate.copy())
    assert changed == 30
    return output


def main():
    raw = SOURCE.read_bytes()
    assert sha256(raw).hexdigest() == SOURCE_HASH
    output = second_resonance(json.loads(raw))
    DESTINATION.write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")
    print(
        f"Wrote {DESTINATION.name}; the only gate changes are 30 doubled signed star angles."
    )


if __name__ == "__main__":
    main()

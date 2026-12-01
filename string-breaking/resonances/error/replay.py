# /// script
# requires-python = ">=3.13,<3.14"
# dependencies = ["numpy==2.5.2", "scipy==1.18.1"]
# ///
"""State-angle bound for the eight-step endpoint-connectivity observable."""

import os

for var in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[var] = "1"
import argparse, copy, hashlib, json, math, sys, time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "connectivity")]
from transfer import edges_of, automaton, probability
import simulate as sim
from adjoint.replay import apply, mixed, canonical_norm


def compute(coupling, cap, order):
    raw = (ROOT / "inputs/lgt49-t4-cap33.json").read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    assert digest == "0527cb5090dd5420a6169f0fc7b34394f0aac0c7aac686534ba9847ad7538541"
    c = json.loads(raw)
    stars = [g for g in c["trotter_step"] if g[0] in ("zz", "z1")]
    assert len(stars) == 30 and all(abs(g[-1]) == 2 for g in stars)
    for g in stars:
        g[-1] = coupling * (1 if g[-1] > 0 else -1)
    wire = sim.wire_order(c["qubit_links"], order)
    named = [c["qubit_links"][q] for q in wire]
    index = {q: i for i, q in enumerate(wire)}
    ops = {
        k: sorted(
            [(tuple(sorted(index[q] for q in qubits)), 0.1 * t) for qubits, t in terms],
            key=lambda g: (len(g[0]) > 1, g[0]),
        )
        for k, terms in sim.parse_rotations(c).items()
    }
    state = sim.State([q in c["string_qubits"] for q in wire], cap, 1e-13)
    angles = []
    ts = time.monotonic()
    rows = []
    bdd = automaton(edges_of(named), *map(tuple, c["static_charges"]))
    for i, k in enumerate("X" + "ZX" * 7):
        old = copy.deepcopy(state)
        apply(state, k, ops[k])
        overlap = mixed(state, old, k, ops[k])
        normalization = math.sqrt(canonical_norm(state) * canonical_norm(old))
        # Account for cancellation when the two rays coincide to machine precision.
        # This is a numerical safeguard, not a directed-rounding proof.
        cosine = max(0.0, min(1.0, abs(overlap) / normalization - 4e-12))
        angles.append(math.acos(cosine))
        if k == "X":
            norm = canonical_norm(state)
            observed = probability(state.a, bdd) / norm
            total_angle = sum(angles) + 1e-8
            event_angle = math.asin(math.sqrt(observed))
            low = math.sin(max(0, event_angle - total_angle)) ** 2
            high = math.sin(min(math.pi / 2, event_angle + total_angle)) ** 2
            rows.append(
                dict(
                    step=i // 2 + 1,
                    probability=observed,
                    interval=[low, high],
                    angle=total_angle,
                )
            )
    out = dict(
        star_coupling=coupling,
        steps=8,
        bond=cap,
        order=order,
        input_sha256=digest,
        measured_probability=observed,
        state_norm_sq=norm,
        total_projective_angle=total_angle,
        interval=[low, high],
        layer_angles=angles,
        rows=rows,
        seconds=round(time.monotonic() - ts, 2),
    )
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    out = compute(4, 128, "order-none")
    published = json.loads((ROOT / "connectivity/frontier-results.json").read_text())
    assert published["input_sha256"] == out["input_sha256"]
    reference = published["runs"]["opt256-bounds"]
    assert (
        reference["settings"]["cap"] == 256 and not reference["settings"]["no_matter"]
    )
    for ref, new in zip(reference["results"], out["rows"], strict=True):
        assert ref["step"] == new["step"]
        new["first_resonance_probability"] = ref["any_path"]
        new["first_resonance_interval"] = ref["any_path_interval"]
        new["min_gap"] = new["interval"][0] - ref["any_path_interval"][1]
        if new["step"] > 1:
            assert new["min_gap"] > 0
    print(json.dumps(out, indent=2), flush=True)
    if args.output:
        args.output.write_text(json.dumps(out, indent=2) + "\n")

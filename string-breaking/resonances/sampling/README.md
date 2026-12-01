# Snapshot check at the second resonance

The second-resonance input changes `J_s` from 2 to 4 by doubling the 30 signed star gate angles. It holds `h_E=4`, `h_M=1`, `J_p=1`, `dt=0.1`, both gate partitions, and the initial staircase fixed. The derived input stores the raw gate list and records the source hash. The eight-step runs repeat that step on the original 49-link graph. [Input generator](make_input.py) · [Derived gate list](js4-raw-circuit.json)

## Corner connectivity

Each row uses 12,000 independent snapshots in plaquette/tree coordinates, decoded to the physical links. The intervals have 95% simultaneous coverage for the event estimates in each archived row and describe sampling uncertainty at the stated bond cap.

| Step | Bond 96 | Bond 192 | Bond-192 sampling interval |
|---|---:|---:|---:|
| 4 | 55.94% | 55.68% | 54.46%–56.90% |
| 6 | 68.74% | 68.88% | 67.73%–70.01% |
| 8 | 71.50% | 70.59% | 69.46%–71.71% |

At step 8 and bond 192, 9 snapshots contained the original staircase, 8,462 connected the corners without the staircase, and 3,529 were disconnected. A shortest path was present in 8,145 snapshots, and 326 connected only by a longer detour. The mean shortest-path count was 0.6796 with a standard error of 0.0043. Exact contraction of the finite-bond staircase projector gave 0.0008981. [Bond-192 snapshots](tree-192.json) · [Bond-96 snapshots](tree-96.json)

The bond-192 eight-step state has a separate trace-distance allowance of 0.2854 in absolute event probability. Combining that bound with the sampling interval places the second-resonance connectivity above 40.9% at the interval's coverage, subject to ordinary floating-point rounding. The bound is deliberately conservative. The first-resonance optimized bond-192 deterministic run has an eight-step upper bound of 10.4%, using its unnormalized event weight and its sum of discarded gate norms. [First-resonance frontier results](../../connectivity/frontier-results.json)

## Replay

From the root of the string-breaking package, run the raw gate controls, the 12,000-shot eight-step bond-96 sample, and the no-matter sample on one BLAS thread. Add `--full` to regenerate the two full sampled archives. The bond-192 rows took about 3.3 minutes to generate on the archived host.

```text
uv run --python 3.13 resonances/sampling/replay.py
```

The controls recover all physical stars and plaquettes directly from the raw CNOT action and verify the static-charge signs and vertex parity. A separate Pauli expansion computes three exact physical-link occupation witnesses through two steps. The first step agrees between couplings. At step 2, the occupation of `v(0,0)` is 0.05626355 at `J_s=2` and 0.04349505 at `J_s=4`. The column-ordered MPS agrees with the exact witnesses to within 0.0000023. [Witnesses](raw-control.json)

The no-matter control kept both corners connected in all 2,048 step-eight snapshots. Plaquette flips preserve vertex parity, and the only vertices of odd occupied degree are the two corners. Their connected component must contain both corners by the handshaking lemma. Within this sector the star angle changes add only a global phase. The sampled shortest-path probability agrees with the complete sector calculation within the sampling interval. [Parity sample](no-matter-96.json) · [Complete no-matter sector](../../no-matter/README.md)

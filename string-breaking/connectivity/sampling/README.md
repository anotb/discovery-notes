# Physical-link snapshots and shuffled-link control

Each simulated snapshot measures the 49 physical link qubits in `Z`. A link is occupied when `Z = −1`. Breadth-first search detects connectivity between the corners. A separate count along the directed right/up links gives the number of occupied shortest paths. The count's expectation is the sum of the individual shortest-path probabilities. A snapshot can contain multiple paths.

The four-step bond-384 batch had 24,000 independent snapshots. It found the original staircase in 6.13%, a connection without the staircase in 19.69%, and disconnected corners in 74.19%. A shortest path was present in 25.08%, and 0.73% connected only by a longer detour. The mean shortest-path count was 0.2522 per snapshot with a standard error of 0.0028. The 25.81% connection rate had a 25.06%–26.58% sampling interval and a separate absolute bond-truncation allowance of 0.603 percentage points. [Physical-link archive](physical-384.json) · [Plaquette/tree archive](tree-192.json)

An independent 12,000-snapshot batch at bond dimension 64 had a 26.24% connection rate. Ten repeats independently shuffled each link column while preserving its empirical occupancy rate. The connection rate averaged 3.13% across the shuffles, with a range of 2.89%–3.44% conditional on the shared link marginals. [Shuffle counts](control-link-shuffle.json)

## Replay

From the root of the string-breaking package, run the default check and shuffle comparison on one BLAS thread.

```text
uv run --python 3.13 connectivity/sampling/replay.py
```

The check compares all 128 small-grid configurations with an exhaustive path enumerator and the conditional MPS sampler with a dense complex state. It also checks the no-matter snapshots against the complete fixed-charge sector and compares the archived high-cap values with the separate frontier contraction. The default replay then regenerates the bond-64 shuffle control. Add `--full` to regenerate both high-cap batches at steps two and four using independent seeds, orders, and bases. The bond-384 replay took about 7.5 minutes on one BLAS thread on the machine that generated the archive.

The JSON intervals use Bonferroni-adjusted Clopper–Pearson intervals with 95% joint coverage for the events in each row. They cover sampling error for the finite-bond state. The separate state-norm diagnostics bound bond truncation in exact arithmetic. The high-cap comparison also checks sensitivity to the coordinate basis and wire order. [Deterministic frontier method](../frontier-method.md) · [No-matter sector](../../no-matter/README.md)

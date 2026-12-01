# The same measurement in the noiseless circuit

On the 17 measured links, exact state-vector evolution gives the probability of each of the 131,072 possible electric-field readouts. At the last time point of the strongest-coupling string run, 1.17% of ideal readouts contain every link in the prepared arch. Another 18.18% connect the same endpoints through a different route. The other 80.66% have no connecting path. The matched vacuum circuit gives a 0.98% chance of finding a path between the same two interior vertices.

These are exact circuit probabilities up to floating-point error. The hardware frequencies in the accompanying analysis incorporate preparation, gate, readout and selection effects. A path describes the geometry of one electric-basis measurement.

| Coupling λ | Prepared arch at t=2.7 | Alternative route only | No route |
|---|---:|---:|---:|
| 0 | 46.59% | 53.41% | 0.00% |
| 0.25 | 21.18% | 35.12% | 43.70% |
| 0.50 | 1.17% | 18.18% | 80.66% |

The three rows start from the same weight-adjustable loop ansatz (WALA) with an applied string. At time zero, 96.08% of ideal readouts contain the original arch and 3.92% connect the endpoints some other way. The initial state already contains a superposition of closed loops.

## Circuit definitions

The primary results use the gate sequence in Google's ReCirq teaching notebook. We use its variational angle (0.17868203 radians) and apply the five internal X gates for the string preparation. In the state vector the two exterior links are fixed bits. An occupied exterior link reverses the sign of the corresponding vertex term at each attachment site. The 18 Trotter ancillas ideally disentangle and return to zero. The 30 randomized compiling instances implement the same ideal unitary. [ReCirq notebook at the pinned revision](https://github.com/quantumlib/ReCirq/blob/e9f8b5aea594e4f32889696a7907bbde7bb6bf71/docs/lattice_gauge/lattice_gauge.ipynb)

There are two published specifications of a step. ReCirq applies the commuting vertex and plaquette rotations first, followed by separate Z and X field rotations. The Methods and Supplementary Eq. S8 write a joint single-link X/Z rotation followed by the commuting vertex and plaquette operations. They differ at the experimental step size, dt=0.3. The CSV includes both. The `paper` variant also uses the finite-grid energy for the 4 × 3 vertices (angle 0.17832413 radians). The notebook calls its finite-grid optimization with 5 × 4. At λ=0.50 and t=2.7, the Methods variant predicts 21.86% connected, compared with 19.34% for ReCirq. Verifying both against a published local measurement identifies which calculation the authors plotted. [Final paper and supplement](https://arxiv.org/pdf/2409.17142v2) · [ReCirq rotation code](https://github.com/quantumlib/ReCirq/blob/e9f8b5aea594e4f32889696a7907bbde7bb6bf71/recirq/lattice_gauge/lattice_gauge_experiment.py#L354)

## Independent checks

- The 17-link simulation and Google's explicit gate circuit, including the two exterior qubits, have two-step state-vector fidelities of 0.999999999999995 (vacuum) and 0.999999999999997 (string), at λ=0.50.
- Five published theory traces in Supplementary Fig. S8a supply 50 numeric checks. These are vector-graphic vertices from the authors' PDF, read at steps 0 through 9. Across the five traces, the ReCirq root-mean-square differences are 0.000008–0.000032 in charge occupation. The Methods variant gives 0.0038–0.0120. These comparisons test the authors' ideal predictions. The raw-data comparison appears in the [geometry note](../geometry/README.md).
- At λ=0, vertex parity is conserved. The initialized endpoints stay connected with probability one at every simulated time, even as plaquette flips redistribute weight between routes.

## Replay

The [table](probabilities.csv) has both preparations, all three couplings and ten times for each circuit specification. The simulator requires NumPy 2 and SciPy. The PDF check also uses PyMuPDF, and the optional wavefunction check uses cirq-core. Commands below assume this directory's parent is the working directory.

```sh
python ideal/simulate.py
curl -L https://arxiv.org/pdf/2409.17142v2 -o cochran-v2.pdf
python ideal/check_s8.py cochran-v2.pdf
git clone https://github.com/quantumlib/ReCirq.git
git -C ReCirq checkout e9f8b5aea594e4f32889696a7907bbde7bb6bf71
python ideal/check_gates.py ReCirq
```

The PDF check pins the source by its SHA-256. The code reconstructs the graph and the WALA amplitudes from the published conventions. The measured data and original theory curves are by Cochran et al. [Data release](https://doi.org/10.5281/zenodo.15008487)

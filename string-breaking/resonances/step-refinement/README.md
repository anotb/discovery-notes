# Corner connectivity after halving the Trotter step

At time 0.8, the difference in corner-connectivity probability between star couplings 4 and 2 was **70.38 percentage points at step size 0.1** and **69.52 points at step size 0.05**. Between times 0.4 and 0.8, connectivity still increased at coupling 4 and decreased at couplings 2 and 5. The original nine-link staircase became less likely in all six trajectories. [Numerical contrasts](results/summary.json)

| Star coupling | Physical time | Connected, dt=0.1 | Connected, dt=0.05 | Original staircase, dt=0.1 | Original staircase, dt=0.05 |
|---:|---:|---:|---:|---:|---:|
| 2 | 0.4 | 0.25645 | 0.25420 | 0.061881 | 0.061512 |
| 2 | 0.8 | 0.004163 | 0.003889 | 0.00000958 | 0.00000884 |
| 4 | 0.4 | 0.56263 | 0.57702 | 0.14549 | 0.14692 |
| 4 | 0.8 | 0.70800 | 0.69913 | 0.000894 | 0.000745 |
| 5 | 0.4 | 0.84109 | 0.85405 | 0.22798 | 0.22669 |
| 5 | 0.8 | 0.76282 | 0.77980 | 0.000226 | 0.000168 |

The table uses the common highest bond dimension, 128. For coupling 4 and the finer step, the probability that the corners connect while the original staircase is incomplete rose from **0.4301 to 0.6984**. At time 0.8, halving the step reduced the original staircase probability by approximately 8%, 17% and 25% at couplings 2, 4 and 5. These compare the two simulated schedules. The exact probabilities and the continuous-time limit remain open.

## Experiment and checks

The input is QArena's noiseless reconstruction on 49 link qubits. Connectivity requires at least one occupied path between the two static charges. Staircase occupation requires all nine original links to be occupied, with the other 40 unrestricted. At each coupling we compare 4 and 8 steps of duration 0.1 with 8 and 16 steps of duration 0.05. The program sets the 30 signed star coefficients to the selected coupling and scales every rotation angle by the step duration. The initial state, remaining Hamiltonian coefficients, CNOT pairings and partition order are identical in the two runs. [Original paper, Eq. 3 and Fig. 3](https://arxiv.org/abs/2604.07435v1) · [QArena circuit specification](https://qarena.ai/b/tnc) · [Bundled original CC0 instance](kernel/inputs/lgt49-t4-cap33.json)

Each of the six cases ran at MPS bond dimensions 32, 64, 96 and 128. The largest absolute connectivity change from dimension 96 to 128 was 0.000301 across the twelve time-and-coupling comparisons. This measures numerical sensitivity to bond dimension. Hardware noise, finite-shot sampling and interval-certified state errors are outside this calculation. [All 24 runs, norms, timings and source hashes](results/sweeps.json)

The coarse-step checks use six archived corner-connectivity values at dimension 32 and two previously computed staircase probabilities at dimension 96. The held-out control uses a 4-by-2 lattice with ten links. Breadth-first search checks all 1,024 edge configurations against the decision diagram. Dense statevector evolution in the original six-part partition order then checks both observables against the full-rank MPS at each of the twelve test points. The maximum observed absolute discrepancy was below 1.8×10⁻¹⁴. [Control values](results/controls.json) · [Prior connectivity sweep](https://github.com/anotb/discovery-notes/blob/5e9667e138468afccdbd04d1eb0eebd84ec527b6/string-breaking/resonances/crossover/fullperiod-a.json) · [Prior staircase sweep](https://github.com/anotb/discovery-notes/blob/56f43bd586326d96c3c7ee8fe9d5d553e20948ab/string-breaking/late/results/sweeps.json)

## Reproduce

Run this command from this directory.

```sh
uv run --python 3.13 replay.py
```

The folder contains the input, wire ordering, simulator, connectivity transfer code and archives, and can be copied on its own. The default checks the complete archive, runs the dense controls, and freshly computes the six dimension-32 cases and the dimension-96 coarse staircase control. Use `--caps 128` to repeat the table, or `--full` to repeat all 24 runs. Add `--report my-run.json` to retain a fresh report. The launcher uses two CPU workers with one BLAS thread each. The archived dimension-128 runs took 65–67 seconds per coarse case and 141–142 seconds per finer case on a Ryzen 9 9950X3D. [Isolated default replay report](results/replay.json)

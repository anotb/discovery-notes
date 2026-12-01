# Finite-shot cost of the LiH energy certificates

The eleven-setting certificate reconstructs the neutral lithium hydride energy exactly in expectation. At **one million ideal shots**, its supplied rational scores give a variance of **18.803 × 10⁻⁶ Ha²** with equal shots per setting. Refitting the outcome scores on a classical Hartree–Fock reference brings that to **1.203 × 10⁻⁶ Ha²** on the same exact ground state. With the identical training procedure, 14 settings reach **1.012 × 10⁻⁶ Ha²** and 131 reach **0.745 × 10⁻⁶ Ha²**. In these measurements the smallest setting count trades fewer configurations for higher shot noise. [Energy certificates](../) · [Original Hamiltonian](https://arxiv.org/abs/1701.08213)

## Same training across all four schedules

Each entry is energy variance in **10⁻⁶ Hartree²** at one million shots. The four readout schedules are distinct sets of product bases and are not nested. All four fitted score functions use the same feature construction and training target. Their expectation reconstructs the Hamiltonian throughout the two-up/two-down sector.

| Local readout settings | Equal shots | Shots from outcome ranges | Shots from training variances |
| ---: | ---: | ---: | ---: |
| 131 | 0.745407 | 0.837364 | 0.772791 |
| 14 | 1.012351 | 1.062880 | 1.014026 |
| 12 | 1.698746 | 1.983920 | 1.787163 |
| 11 | 1.202864 | 1.457465 | 1.267954 |

With equal shots the eleven-setting estimate has 61.4% higher variance than the matched 131-setting estimate. It also has lower variance than the twelve-setting estimate under every allocation tested. These comparisons apply to the specified basis sets and scores. They do not estimate the time or cost of changing a hardware configuration.

## Same settings, different outcome scores

| Settings | Scoring rule | Equal shots | Shots from outcome ranges |
| ---: | --- | ---: | ---: |
| 131 | Original terms, shared across compatible settings | 7.762984 | 6.257590 |
| 14 | Signed-equivalent representatives, shared across settings | 3.194827 | 3.408347 |
| 12 | Supplied rational score from row reduction | 12.009975 | 8.044575 |
| 12 | Independent rational score with 640 Pauli coefficients | 62.060762 | 67.919580 |
| 12 | Minimum-norm fit on a uniformly mixed spin sector | 4.009140 | 4.102536 |
| 11 | Supplied rational score from row reduction | 18.802654 | 14.479523 |

The sparse 640-coefficient and supplied twelve-setting recipes both recover the same energy but differ more than fivefold in variance with equal shots. Both use exactly the same twelve axes. The range allocation here uses the half range of the **entire outcome score** for each setting; the related all-terms experiment uses a sum-of-coefficient-magnitudes bound. [640-coefficient witness](independent640.json) · [All-terms experiment](../../shots/) · [Full-precision measurements](results.json)

## Training and evaluation

For each setting, a score feature multiplies a parity of transverse X/Y outcome bits by an indicator for a pattern of spectator Z bits. We include the transverse flip blocks present in the Hamiltonian. We enforce its matrix elements on all allowed transitions and remove the known sector trace mean as a deterministic constant. The sector-only fit minimizes the summed second moments of the setting scores in the uniformly mixed 225-dimensional target sector. The matched fits minimize the same objective using a density matrix comprising 90% of a classical restricted Hartree–Fock state and 10% of that uniformly mixed state. The mixed component provides weight on every sector-supported outcome. The fitting and allocation code never uses the exact ground eigenvector.

The uniformly allocated policies split the integer budget as equally as possible. The bounded policies use each setting’s half outcome range as a standard-deviation bound. The training allocations use standard deviations on the training mixture. Both allocations minimize their corresponding integer objective with at least one shot per setting. Recorded score tables and shot counts identify each estimator.

For evaluation we diagonalize the neutral Hamiltonian, rotate the ground state into each measurement basis, enumerate every outcome, and sum each setting’s variance divided by its shot count. A second check expands the full tabulated scores in Pauli parities, verifies the aggregate estimator matrix throughout the selected sector, and recomputes energy variances from operator action. Bias outside the selected spin sector, noise in state preparation or readout, and hardware switching costs are outside this comparison.

## Replay

From the `pauli-readout` package root, give the checker the original RAR archive or its extracted directory. The frozen-table replay needs NumPy and SciPy; the optional refit uses the existing Hartree–Fock routine in the LiH variance package, which also imports Clarabel. The archive reader checks the published coefficient file’s SHA-256. [Source archive](https://arxiv.org/src/1701.08213v1/anc/TaperingPaperHamiltonians.rar)

```sh
python -m pip install numpy scipy
python -B spin-sector/energy/variance/verify.py /path/to/TaperingPaperHamiltonians.rar
```

To refit the sector-only twelve-setting control, run the first command below. For the Hartree–Fock fits, run the second command for each of 11, 12, 14 and 131 axes. The refit checks its score table and allocations against the archived arrays. On our machine the largest fit used two numerical threads and 426 MiB of memory.

```sh
python -B spin-sector/energy/variance/fit.py /path/to/TaperingPaperHamiltonians.rar
python -m pip install clarabel
python -B spin-sector/energy/variance/fit.py /path/to/TaperingPaperHamiltonians.rar --hf --axes 14
```

# 32 local measurements beat the 131-setting LiH reference at fixed shots

We later tested the same two sets of measurement axes at every one of PennyLane’s 42 archived LiH bond lengths, after re-encoding the Hamiltonians in spin-block order. Under the same training rule for both schedules, the 32 bases gave **43.52% to 56.76% lower equal-shot variance** across the full catalog. The coefficients used to score each outcome were refitted for each geometry. [Five prespecified tests](geometries/) · [Remaining 37 and full data table](geometries/extension/)

At **one million shots**, a schedule selected using a classical training state estimates the neutral lithium hydride ground energy with **14.16% lower variance using 32 settings instead of 131**. Under equal shot allocation, variance falls from **7.454071 × 10⁻⁷ to 6.398439 × 10⁻⁷ Hartree²**, and root-mean-square error from **0.86337 to 0.79990 mHartree**. The 32 distinct settings comprise 19 from the original schedule and 13 others. Each uses only single-qubit Pauli readout.

The comparison uses exact Born probabilities and the same one-million-shot budget, scoring model and training density for both schedules. It quantifies a reduction in configuration count and statistical variance against this particular reference. Hardware timings, gate errors and readout errors were not measured. [Reference data and method](../variance/) · [Original 12-mode LiH Hamiltonian](https://arxiv.org/abs/1701.08213)

| Allocation | 131-setting variance | 32-setting variance | Reduction |
| --- | ---: | ---: | ---: |
| Equal integer shots per setting | 0.745407 | 0.639844 | 14.16% |
| Shots allocated using outcome ranges | 0.837364 | 0.675119 | 19.38% |
| Shots allocated using training-state variances | 0.772791 | 0.645941 | 16.41% |

All table entries are variances in **10⁻⁶ Hartree²**. The second policy uses the half-range of the entire outcome score as a bound on its standard deviation. The third uses the setting's standard deviation under the training mixture. Both use integer allocations with at least one shot per setting.

## Selection before ground-state evaluation

We wrote a prospective plan for twelve compact panels. The fitting state was a mixture of 90% restricted Hartree–Fock and 10% uniformly mixed two-up/two-down states. We fitted outcome scores to satisfy the Hamiltonian matrix constraints on that sector. Training variances determined which bases to keep and which of the twelve panels to select. Earlier results for the existing 11-, 14- and 131-setting controls were known. The plan and freeze were recorded in the local experiment; they have no external time stamp. [Plan](plan.md)

The selected design began with the union of the original 131 bases and the published 14-setting sector cover. It retained the 14 seed bases, removed the weakest remaining bases in batches, and refitted the scores after each batch. Of the preregistered panels, its 32-basis stage had the smallest equal-shot training variance. **Every reported panel's bases, score table, and allocations were frozen before the new exact-ground-state evaluations.** The manifest SHA-256 is `1beb811e46dc467a5727508c92cd11a96ac0222867843bb3a082be76c9ae9962`. [Training scores and frozen hashes](freeze.json) · [Full-precision ground-state results](results.json)

| Candidate construction | Settings | Equal shots | Outcome-range allocation | Training allocation |
| --- | ---: | ---: | ---: | ---: |
| Matched reference | 131 | 0.745407 | 0.837364 | 0.772791 |
| Union of the 11- and 14-setting covers | 24 | 0.940335 | 1.000391 | 0.970327 |
| Add to 14 by original training rank | 16 | 0.981031 | 1.017713 | 0.974453 |
| Add to 14 by original training rank | 24 | 1.046573 | 0.972440 | 0.954462 |
| Add to 14 by original training rank | 32 | 1.027156 | 0.927970 | 0.921066 |
| Remove in batches, retain 14 seed bases **(selected)** | **32** | **0.639844** | **0.675119** | **0.645941** |
| Remove in batches, retain 14 seed bases | 24 | 0.787186 | 0.775248 | 0.757821 |
| Remove in batches, retain 14 seed bases | 16 | 0.958231 | 1.000785 | 0.949032 |
| One exchange round, 14 seed bases | 24 | 0.787186 | 0.775248 | 0.757821 |
| Remove in batches, retain 11 seed bases | 32 | 0.676121 | 0.713206 | 0.686100 |
| Remove in batches, retain 11 seed bases | 24 | 0.753405 | 0.800940 | 0.773413 |
| Remove in batches, retain 11 seed bases | 16 | 0.843378 | 0.917174 | 0.875721 |
| One exchange round, 11 seed bases | 24 | 0.753405 | 0.800940 | 0.773413 |

With equal shots, both 32-setting backward-removal panels beat the reference. None of the 16- or 24-setting panels did. Several 24-setting comparisons improve under a different allocation; the primary criterion was equal shots. Neither exchange round improved its parent's training variance, so the two pairs of duplicate panels share files.

## Use the frozen estimator

For unbiased energy estimation, the prepared state must be supported in the original-order 12-mode sector with two occupied orbitals in positions 0–5 and two in positions 6–11. Mixed states and coherences inside that sector are allowed. Only the headline variance prediction assumes the exact neutral ground state. No knowledge of the statevector is needed to use the estimator.

Measure each of the [32 listed settings](settings.json). For the primary comparison use 31,250 shots per setting. In a basis string, character *j* specifies the X, Y or Z measurement on mode *j*, starting at zero on the left. Set bit *j* of the outcome integer when its measured eigenvalue is −1. For each setting, average the tabulated scores over shots. Sum all 32 setting means and add **−5.3443352538405176 Ha** once. The CLI requires only NumPy and the frozen table.

Run from the `pauli-readout` package root.

```sh
python spin-sector/energy/variance-design/estimate.py --settings
python spin-sector/energy/variance-design/estimate.py --score 0 42
python spin-sector/energy/variance-design/estimate.py --counts counts.csv
```

Setting 0 is `XXXZZXXZXZZX`; outcome 42 contributes **−0.03610124064406794 Ha** to that setting's sample mean. The CSV header is `setting,outcome,count`. Supply nonnegative counts and at least one measured shot for each of the 32 settings. The CLI reports the energy and actual shot counts. With at least two shots per setting it also gives the standard error estimated from independent within-setting samples. [Frozen scores](frozen/seed14-back32.npz) · [Estimator code](estimate.py)

## Verify and retrain

The evaluation enumerates all 4,096 measurement outcomes for each basis. An independent check converts each complete outcome table back to Pauli coefficients and checks the full 225 × 225 Hamiltonian matrix on the target sector. The largest discrepancy over all new panels is below 4.5 × 10⁻¹⁴ Ha. The checker also reproduces every reported variance. Provide the original RAR or an extracted archive directory. The source reader checks the coefficient-file hash. [Original Bravyi et al. archive](https://arxiv.org/src/1701.08213v1/anc/TaperingPaperHamiltonians.rar)

```sh
python -m pip install numpy scipy
python -B spin-sector/energy/variance-design/evaluate.py /path/to/TaperingPaperHamiltonians.rar
```

To repeat selection, run the separate training command. It rebuilds the Hartree–Fock reference, scores the predeclared candidates, and checks its choices against the frozen tables. It does not diagonalize the molecular ground-state Hamiltonian. It imports the existing reference fitting module, which also requires Clarabel. The original search used two numerical threads and 464 MiB of peak process memory.

```sh
python -m pip install clarabel
python -B spin-sector/energy/variance-design/train.py /path/to/TaperingPaperHamiltonians.rar
```

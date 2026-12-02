# Does saving individual shots change the fitted error per cycle?

On the 2026 Willow acquisition, the extra decoding step saved 181 logical decisions in 240,000 shots. Its effect on the fitted error per cycle is unresolved. In the older colour-code experiment, the same rule lowered both the number of wrong decisions and the fitted error per cycle of the frequency-calibrated Simplex decoder.

| Acquisition | Frequency-calibrated decoder | With the extra decoding step | Change in percentage points, paired 95% interval |
| --- | ---: | ---: | ---: |
| 2026 Tesseract, all 240,000 RL shots | 0.81853% per cycle | 0.81667% | −0.00186 [−0.00692, +0.00322] |
| 2025 Simplex, 5.2 million shots at the durations plotted in Fig. 2c | 1.19545% per cycle | 1.18832% | −0.00714 [−0.00922, −0.00509] |

The primary comparisons counted wrong decisions at every recorded duration. We added the slope comparisons after seeing the primary results. The intervals resample pairs of decoder outcomes within each original acquisition, basis and duration. They describe shot noise on those runs. Repeating the full experiment on another day could introduce other sources of variation.

## The 2026 fit

At each of the twelve durations from 6 to 50 rounds, average the X- and Z-basis logical fidelities, where fidelity is one minus twice the observed error fraction. Fit log fidelity to an intercept plus a linear slope in the number of rounds. The inverse-variance weight is proportional to squared fidelity divided by one minus squared fidelity. For slope $k$, the error per cycle equals $(1-e^k)/2$.

This reproduces the paper’s **0.819(14)%**. Measured against the fitted lines embedded in the publisher’s Fig. 3b PDF, both the RL and traditional-calibration fits agree within 0.0011 typographic points. The paper does not supply fitting source code. Pooled-binomial and separately propagated X/Z variance weights give differences too small to distinguish at the resolution of the published PDF. The calculation here uses the pooled-binomial form. The interval uses 50,000 paired bootstrap replicates. Omitting the six-round point gives a change of +0.00155 percentage points. [Google Quantum AI, Fig. 3b](https://www.nature.com/articles/s41586-026-10759-2) · [Original data](https://doi.org/10.5281/zenodo.18896801)

ZKSF previously reported that Z-QEC Gold achieved **0.748% per cycle**, against **0.815%** for frequency-calibrated Tesseract, on its RL validation subset. Its table spans 48,000 shots across both calibrations. Google did not include AlphaQubit 2 predictions for these colour-code data. [ZKSF’s colour-code comparison](https://zksf.org/quantum-error-correction/ranking/)

## The 2025 fit

Fig. 2c plots the thirteen odd durations from 5 to 29. Its free-amplitude exponential fit uses ordinary least squares on the measured error probabilities. Every plotted distance-five marker reproduces from the released causal neural decoder on dataset 3. The fitted line reconstructed from their X/Z average agrees with the vector figure to 0.0007 typographic points. For error per cycle, the authors fit each code instance and basis separately and average the rates, as described in Supplementary Information section C. We followed this procedure for each of the four acquisitions and both bases. The interval uses 20,000 paired bootstrap replicates. The extra decoding step saved 8,146 decisions on this grid, from 883,393 errors to 875,247. Each of the four acquisition-average fitted rates improved.

The paper’s causal **AlphaQubit** is available on dataset 3. It yields **1.09731% per cycle** there, against **1.14500%** for the combined rule on the same shots. It also made fewer wrong calls, 203,628 to 210,438. The archive includes a separate neural decoder trained on even/odd splits. Its average over all four acquisitions is 1.19439% per cycle. The older raw archive also contains rounds 3 and 20. For all four X-basis three-round runs, the released calibrated Simplex calls disagree with archived labels on more than half the shots. Those runs enter the all-shot count. Both extra durations are outside the paper’s plotted fit. [Google Quantum AI, Fig. 2c](https://www.nature.com/articles/s41586-025-09061-4) · [Methods and decoder comparison](https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-025-09061-4/MediaObjects/41586_2025_9061_MOESM1_ESM.pdf) · [Original data](https://doi.org/10.5281/zenodo.14238944)

Run `python fit.py path/to/heldout.json` and `python older.py path/to/results.json` with NumPy. The optional `figure_check.py` reads the publishers’ PDFs with PyMuPDF and SciPy. The 2025 PDF check reads the aggregate causal-neural counts and source-member hashes in `causal-2025.json`.

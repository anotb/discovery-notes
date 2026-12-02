# A second Willow colour-code experiment

The same decision rule reduced errors from **1,103,626 to 1,092,682** on six million distance-five logical calls in an earlier Willow experiment. On 90,030 shots it changed the decision of Google's frequency-calibrated Simplex decoder, correcting 50,487 errors and introducing 39,543. That is **10,944 fewer wrong calls**, a drop of 0.1824 percentage points, or 0.99% of the baseline errors.

Google Quantum AI released this dataset in December 2024 for its 2025 Nature paper. We took the threshold selected on traditional calibration in the separate reinforcement-learning study and applied it using the two Simplex decoders available here. Both acquisitions use the exact projected likelihood of the measured basis. All four datasets, both bases and every published distance-five duration enter the primary comparison. We fixed the transfer rule locally before reading logical outcomes. We documented a change to terminal detector indexing after inspecting the older circuits and before scoring. [Google Quantum AI data](https://doi.org/10.5281/zenodo.14238944) · [Original paper](https://doi.org/10.1038/s41586-025-09061-4) · [Transfer protocol](protocol.md) · [Geometry note](geometry-note.md)

| Acquisition (1.5 million shots each) | Calibrated Simplex errors | With the decision rule | Fewer errors | Released even/odd neural errors |
| --- | ---: | ---: | ---: | ---: |
| 0 | 267,053 | 263,829 | 3,224 | 266,779 |
| 1 | 284,555 | 281,907 | 2,648 | 253,025 |
| 2 | 283,318 | 280,898 | 2,420 | 249,787 |
| 3 | 268,700 | 266,048 | 2,652 | 254,762 |
| All | 1,103,626 | 1,092,682 | 10,944 | 1,024,353 |

The rule improved 117 of 120 basis-by-duration-by-acquisition groups. It saved 4,581 calls in X and 6,363 in Z. Treating individual shots as independent, the paired two-sided exact test gives p below 10⁻²⁹⁰. The four acquisitions all improve, though there are too few acquisition-level replicates to infer a comparable level of certainty across devices or operating conditions. The SI1000 Simplex decoder made 1,267,642 errors. Google's neural decoder trained on alternating even and odd shots did better overall. Their separately trained neural decoder, released only for dataset 3, made 230,366 errors there.

The four shortest X-basis runs deserve a closer look. At three rounds the archived frequency-calibrated Simplex calls were wrong on over 63% of shots in each acquisition. We kept them in the primary result. Removing just those four runs after spotting the anomaly leaves **9,507 fewer errors on 5.8 million shots**, with counts of 973,081 and 963,574. An independent reconstruction from the physical measurement records and sweep bits reproduced the released logical bits and every detector bit across all six million shots. The cause of the three-round behavior remains unresolved. These comparisons count errors per shot across the published durations.

## Replay

Run `python check.py` for a standard-library check of all six million calls and the sensitivity analysis. [Every run](counts.json) · [Input SHA-256 hashes](inputs.json)

For a raw reconstruction, download `google_superdense_color_code_d3_d5.zip` from Zenodo (published MD5 `a17f410331ddddcf8b786cd9da2e456d`). Install NumPy and Stim, then run `python replay.py /path/to/google_superdense_color_code_d3_d5.zip`. The optional `--gpu` flag uses CuPy. `--run dataset_0/d5/X/r03` replays one condition. The script checks each original input and compares the recomputed calls to the packed record. The [independent reverse-time decoder](independent/legacy.py) uses ordinary nonnegative probabilities and a different fault grouping and bit order. On the extracted archive, run `python independent/legacy.py /path/to/google_superdense_color_code_d3_d5 --gpu`; use `python independent/legacy_readout.py /path/to/google_superdense_color_code_d3_d5` to regenerate detector and logical bits.

The compressed file `calls.bin.gz` contains one byte per shot in the run order of `counts.json`. Bits 0–5 are the released logical flip, the two Simplex predictions (frequency-calibrated and SI1000), the released even/odd neural call, our decision to reverse calibrated Simplex, and the separate neural prediction supplied only for dataset 3. The original logical outcomes and decoder predictions are by Google Quantum AI, licensed [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). We selected the distance-five records, repacked their columns and added the decision-rule output.

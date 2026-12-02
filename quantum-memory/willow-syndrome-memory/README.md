# Six rounds between colour-code checks

Can a quantum error model reproduce how often the same check fires twice? In 4.4 million shots from Google's superdense colour-code experiment, a check fired six rounds apart **183.83 times per 10,000 comparisons**. Swapping the second observation between adjacent shots gave 183.05. The excess was small, about 0.42% of the cross-shot coincidence rate, and appeared in all four acquisitions. A 95% confidence interval for the excess runs from 0.40 to 1.15 coincidences per 10,000. Each of the four detector error models released with the experiment predicts zero excess for these checks at any fixed setting of its fault probabilities. [Superdense colour-code experiment](https://doi.org/10.1038/s41586-025-09061-4) · [Original detector records](https://doi.org/10.5281/zenodo.14238944)

The experiment that led us here gave a less decisive answer. We first looked near the middle of Google's later Willow circuits to see whether reinforcement learning reduced six-round correlations. On 200,000 held-out shots, the estimated excess was 0.14 per 10,000 under traditional calibration and 1.94 after fine-tuning. The sign of the difference between calibrations reversed from the development sample. We then pooled more times within each circuit and wrote down how to test that analysis on the earlier, separate hardware release before reading its detector records. [Analysis sequence and fixed tests](protocol.md) · [Willow fine-tuning paper](https://doi.org/10.1038/s41586-026-10759-2) · [Willow records, version 2](https://doi.org/10.5281/zenodo.18896801)

![Coincidence excess across time lags in the two experiments, alongside the original midpoint estimate](same-check-coincidences.png)

Points show the difference between within-shot and crossed-shot coincidence frequencies. Bars show approximate 95% intervals from variation between shot pairs within each run. The hypothesis tests below use a finite-sample bound that allows all comparisons from a pair of shots to move together.

## What the released models predict

A syndrome check fires when a measured parity changes unexpectedly. In a detector error model, an independent fault flips a specified set of detector bits. Two sets of detectors are independent whenever they depend on disjoint sets of faults. Altering fault probabilities preserves that structural independence. A mechanism can flip several checks across several rounds, so we checked the complete list of affected detectors for every mechanism, including the components on both sides of a Stim decomposition separator.

For a separation of six rounds, we divide the interior of each circuit into alternating blocks of six. From each block we omit as many layers as the largest difference between detector time coordinates within a released mechanism. This conservative rule omitted four layers in the older archive and one in the later Willow release. The older archive labels terminal readout at R+3 after R rounds, leaving a gap in the coordinates. Those three coordinate steps do not represent three more rounds on the hardware. Every retained check in an even block then has disjoint fault support from every retained check in an odd block. We count matched pairs of the same check, six rounds apart, across those blocks. Preparations, readout layers, check type, basis and duration are accounted for by the selection or by matching within a run.

Take adjacent shots A and B. For one check pair with early and late bits x and y, the score is (xA − xB)(yA − yB). This counts same-shot coincidences minus crossed ones. Under the model, swapping the complete odd-block records of the two shots changes the sign of every term. Pair scores therefore have independent random signs conditional on their magnitudes, assuming independent shot pairs and a common sampling law within each pair. For a positive sum S and sum of squared pair scores Q, the one-sided randomization probability is at most exp(−S²/(2Q)). This accounts for the large number of overlapping check comparisons per shot. Shot-to-shot changes in the experimental environment are a possible source of a signal.

## Results on the independent archive

| Separation | Hardware shots | Check comparisons | Excess per 10,000 | One-sided p upper bound, five-lag correction |
| --- | ---: | ---: | ---: | ---: |
| 6 rounds, primary | 4,400,000 | 316,800,000 | +0.775 | 2.19 × 10⁻¹² |
| 12 rounds | 3,200,000 | 324,000,000 | +0.369 | 0.00727 |
| 24 rounds | 400,000 | 7,200,000 | −0.239 | 1 |

At six rounds the difference was 24,567 coincidences, with an unadjusted one-sided probability bound of 4.37 × 10⁻¹³. The four acquisition estimates ranged from +0.588 to +0.881 per 10,000. Two- and three-round tests had no eligible offsets under the four-layer exclusion. As a sensitivity check, numbering terminal readout at R reduces every model’s maximum span to one physical round. The resulting six-round comparison uses 4.8 million shots and gives +0.749 excess coincidences per 10,000. The four-layer analysis in the table was specified before reading the archive. On the later Willow runs, the exploratory six-round estimates using all eligible offsets were +1.045 and +0.935 per 10,000 for traditional calibration and fine-tuning.

The independent midpoint audit reconstructed all 200,000 held-out detector records from physical measurements and checked the fault locations in the original noisy circuits. In each of the four basis-by-calibration groups, the magnitude of the mean midpoint excess was below 6.9 per 10,000 with simultaneous 95% confidence, assuming independent shot pairs with a common law within each pair. Individual check-specific correlations can cancel when averaged. [Independent audit, confidence construction and raw replay](independent/)

We separately checked whether repeated firings marked logical failures on Willow. We matched shots by run, early and late check counts, and the number of detector firings elsewhere in the shot grouped in bins of eight. The held-out difference in calibrated Tesseract's final error probability between shots with and without a repeat was +0.41 percentage points under traditional calibration and +0.20 after fine-tuning (two-sided p = 0.28 and 0.58). These data leave the origin of the excess and its usefulness for decoding open. [Logical-outcome counts](logical.json)

Google and collaborators have previously measured detector correlations in surface-code experiments, including the long-lived response to injected leakage. The supplement to the superdense colour-code paper measures how individual check probabilities vary with location and round. Our result concerns joint firings of specified checks on those recordings and the independence imposed by the published model files. [McEwen et al., leakage experiment](https://doi.org/10.1038/s41467-021-21982-y) · [Surface-code correlation measurements](https://doi.org/10.1038/s41586-022-05434-1) · [Superdense colour-code supplement, Appendix D.3](https://arxiv.org/html/2412.14256v1)

## Replay

Run `python replay.py` for the compact check. To rebuild the counts and verify the input fingerprints, install NumPy and Stim, then point the same script at one or both original ZIPs. The hardware archives and detector models are from Google Quantum AI and collaborators under CC BY 4.0.

```sh
python replay.py --superdense google_superdense_color_code_d3_d5.zip
python replay.py --fine-tuning google_reinforcement_learning_qec.zip
```

The replay also accepts directories containing the extracted archive roots. The logical-outcome comparison uses NumPy, SciPy and Stim and runs with `python logical.py PATH_TO_EXTRACTED_WILLOW_ARCHIVE`. The figure can be regenerated with Matplotlib using `python plot.py`. [Per-run counts and input fingerprints](counts.json) · [Finite-sample magnitude interval](magnitude.md)

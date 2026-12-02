# A second opinion for Willow's colour-code decoder

On 240,000 distance-five colour-code shots from Google's Willow processor, a rule fixed on a separate calibration reduced the number of wrong logical calls from **44,781 to 44,600**. It rescued 1,546 shots and introduced 1,365 errors. The gain was 0.0754 percentage points, or 0.40% of the errors made by the stronger of the two released decoders. The hardware, measurements and both reference predictions come from Volodymyr Sivak and colleagues at Google Quantum AI. [Nature paper](https://doi.org/10.1038/s41586-026-10759-2) · [Experimental data](https://doi.org/10.5281/zenodo.18896801)

Google supplied two answers for each shot, both from Tesseract. One used a frequency-calibrated noise model, the other the SI1000 prior. We kept the calibrated answer unless the two disagreed **and** a separate calculation gave the alternative more than 75% probability. The cutoff came from 240,000 traditionally calibrated shots. We froze it before scoring the 240,000 shots acquired after reinforcement-learning fine-tuning. Each run uses Google’s supplied prior for that calibration. The held-out split applies to our rule selection and logical outcomes. Every shot contributes to the error rate. [Tesseract, by Aghababaie Beni, Higgott and Shutty](https://arxiv.org/abs/2503.10988) · [Protocol](protocol.md) · [Frozen rule](frozen-rule.json)

| Decision rule | Wrong calls on the held-out shots |
| --- | ---: |
| Tesseract, SI1000 prior | 48,580 |
| Tesseract, frequency-calibrated prior | 44,781 |
| Tesseract with the frozen disagreement rule | **44,600** |
| Nine-check calculation alone | 56,106 |

The two Tesseract answers disagreed on 26,753 shots. We changed 2,911. Among those changes, 53.11% were rescues (exact 95% interval 51.28â€“54.94%; two-sided paired binomial test, p = 0.00085, treating shots as independent). Dropping the confidence cutoff would have added 502 errors relative to calibrated Tesseract. Across the 24 runs, 20 improved and four regressed. Omitting any one run leaves a gain of 158 to 197 calls. These are errors per shot on the released device acquisitions. The experiment did not measure decoding latency or compare with AlphaQubit.

![Net corrections in the twelve X and twelve Z runs. X gained 64 calls and Z gained 117. Four runs had small net losses.](heldout.png)

## Transfer to six million shots from an earlier experiment

We kept the 75% cutoff and applied the same calculation to a separate Willow experiment published in 2025. This archive provides Simplex predictions with the same two kinds of prior. Across **six million shots**, the rule cut errors from **1,103,626 to 1,092,682**. It helped in all four acquisitions and 117 of 120 individual runs. The even/odd neural decoder released with the older study made 1,024,353 errors overall. The transfer plan was recorded locally before opening outcomes. [Older experiment, six million decisions and raw replay](older-experiment/) · [Original Nature paper](https://www.nature.com/articles/s41586-025-09061-4)

## What changed in the papers’ per-cycle metric?

The authors also report a logical error per correction cycle, estimated from the decay of the stored bit as the number of cycles increases. We reproduced their plotted calibrated Tesseract fit to the precision of the published figure. Pool X and Z first, then fit log fidelity against all 12 durations with a free intercept and inverse-variance weights. The fitted error was **0.81853% per cycle** for calibrated Tesseract and **0.81667%** with our rule. This was a secondary analysis after we knew the per-shot result. A paired bootstrap within each run places the difference between **−0.00692 and +0.00323 percentage points** at 95%. These data resolve the gain in total correct decisions more clearly than a change in the decay rate. [Fit and paired bootstrap](decay/fit.py) · [Counts by run](decay/heldout.json) · [Paper, Fig. 3b](https://www.nature.com/articles/s41586-026-10759-2)

In the older experiment, the Simplex improvement also shows up in the fitted per-cycle rate. On the 5.2 million shots at the durations plotted in Fig. 2c, the fitted rate fell from **1.19545% to 1.18832%**, a difference of −0.00714 percentage points (paired 95% interval −0.00922 to −0.00509). Google’s published causal AlphaQubit achieved 1.09731% on its separate comparison cohort, ahead of our 1.14500% on those same shots. [Both fits and comparisons](decay/fit-notes.md)

Other groups have reported lower fitted rates on subsets of these shots. ZKSF reports 0.748% on its validation subset, against 0.815% for calibrated Tesseract on that subset. [ZKSF comparison, “The colour code”](https://zksf.org/quantum-error-correction/ranking/)

## Where the probability comes from

At the beginning and end of a shot the experiment measures nine checks of the stored basis. The intermediate rounds have another nine. We keep the full history of the first nine and use the same frequency-calibrated detector error model that Google supplied. After dropping the other check outcomes, every retained elementary fault touches at most two consecutive rounds. That leaves just nine bits to carry across each round boundary, or 512 possible states. A forward pass adds the probabilities of the compatible fault histories in each logical class. Maximum-likelihood sums and colour-code projections are established techniques; the experiment here tests this particular projection as a second opinion on measured shots. [Related circuit-level decoding work](https://doi.org/10.1103/ydb8-vd3x)

For a fault assigned to its first retained round, let $(a,b,\ell)$ be its detector mask in that round, detector mask in the next round, and logical flip. Each original DEM error is a single Bernoulli variable, including the parts joined with `^`. XOR convolution over independent faults gives two transition matrices, one for total probability and one signed by logical parity. At boundary mask $s$ and measured syndrome $y_t$, the forward pass uses row $s\oplus y_t$. The ratio of the two final sums is the model's conditional mean of $(-1)^L$. The marginalization is exact in the projected independent-fault model; the program evaluates it in double precision. Repeating in single precision changed zero primary decisions across the 480,000 shots. [Forward calculation](transfer.py)

## Replay

With NumPy and SciPy, run `python verify.py` to reconstruct the threshold choice, count each change and reproduce the paired comparison. The packed file contains one byte per shot with the recorded logical outcome, both Google predictions and the interval containing our posterior score. [Shot-level decisions](shots.npz)

Install `stim` and `requests` as well to recompute the posterior from original measurements. The first command downloads the ZIP ranges for one run. Omit `--run` to replay all 48. An existing archive or unpacked folder also works. Add `--gpu` for a CuPy installation matching your CUDA driver. Limiting BLAS threads can help the CPU version.

```sh
python raw_replay.py --fetch --run tuned_Z_r014
python raw_replay.py --archive google_reinforcement_learning_qec.zip
```

The archive replay checks every consumed file against its SHA-256 digest, computes the likelihoods, and compares each reconstructed byte with the packed result. Google's decisions and measured outcomes are used under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The posterior scores and disagreement analysis were added here. [Source record](https://doi.org/10.5281/zenodo.18896801) · [Input manifest](manifest.json)

A separate implementation assigned each fault to its last affected round and summed nonnegative probabilities backward in time. All 240,000 held-out posterior scores agreed with the forward calculation to within 2 × 10⁻⁹. The raw-readout check also rebuilt every held-out detector record and logical label from Google’s measurement bits. [Backward calculation](independent/backward.py) · [Raw readout](independent/raw_readout.py) · [Independent counts](independent/all-heldout.json)

A separate analysis of these recordings found a slight excess of [repeat firings six rounds apart](../willow-syndrome-memory/). The single-check repeat statistic did not reliably identify individual logical failures.

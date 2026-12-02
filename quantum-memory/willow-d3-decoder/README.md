# How much can a second decoder recover on Google's colour-code experiment?

We trained a decoder on two acquisitions from Google Quantum AI's distance-three colour-code experiment, chose its decision rule on the third, and tested it on all **4.5 million shots** from the fourth. It corrected 84,022 errors made by Google's even/odd neural decoder and introduced 71,750, for **12,272 fewer wrong logical bits**. A simple correction learned from the training runs accounts for much of that gain. On the experiment's 3.9-million-shot odd-duration comparison, the new rule recovered enough calls to beat every per-run lookup of the same five hard decoder bits, even with the answers in hand. [Lacroix and colleagues' experiment](https://doi.org/10.1038/s41586-025-09061-4) · [Google's data](https://doi.org/10.5281/zenodo.14238944)

The even/odd neural decoder was trained on even shots and evaluated on odd shots, and vice versa. Google also released a separate neural decoder trained on acquisitions 0–2 and applied to acquisition 3. We tested the same rule with each as its starting answer. The primary comparison used the even/odd decoder. The protocol and fitted model were published before we opened the test labels. [Protocol at registration](https://github.com/anotb/discovery-notes/blob/2d2eeaf9aa614f0f31a94277289c056eb831bc7f/quantum-memory/willow-d3-decoder/protocol.md) · [Frozen model and cutoff](https://github.com/anotb/discovery-notes/tree/9743d47255f95162a6323f89e14421711f8329e6/quantum-memory/willow-d3-decoder)

On the durations used in Fig. 2, adding our calculation to the paper’s AlphaQubit decoder reduced the fitted logical error per cycle from **1.69670% to 1.67727%**. That saved **4,699 decisions in 3.9 million shots**. The paired 95% interval for the reduction was **0.01498 to 0.02390 percentage points**, conditional on these runs. We specified the durations before testing and added the per-cycle fit after seeing the shot counts. The unmodified decoder reproduces all 39 plotted distance-three points. [Figure and per-cycle replay](decay/) · [Google’s Fig. 2](https://www.nature.com/articles/s41586-025-09061-4)

| Wrong logical bits on acquisition 3 | Even/odd neural | Neural trained on acquisitions 0–2 |
| --- | ---: | ---: |
| Released neural predictions | 949,634 | 943,203 |
| Frozen rule | 937,362 | 933,276 |
| Neural predictions with one training-selected group inversion | 930,086 | **923,153** |
| Frozen rule with the same group inversion | **927,030** | 923,352 |
| Hard-vote table fitted on acquisitions 0–1 | 930,668 | 925,674 |

The last three rows came out of the audit after the primary evaluation. On the east patch in the X basis at 20 cycles, the released even/odd network was wrong on 64,757 of the 100,000 training shots. This was the only one of 90 groups above 50%. Inverting all outputs for that group improves both the reference and our rule. With that correction the rule saves **3,056** further calls for the primary network (79,414 rescues, 76,358 regressions; paired p < 10⁻¹³ under independent shots). With the separately trained network it costs **199** calls (80,277 rescues, 80,476 regressions; p = 0.62). The cause of the group's unusual predictions is unresolved.

The fitted rule had learned something specific to that condition. On the same 50,000 east-patch X shots, changing only the round-count input from 20 to 19 changed 21,179 primary decisions. The outlier’s gain depends on the recorded condition as well as the measurements. [Duration check](independent/duration.py) · [Counts](independent/duration.json)

![Net logical errors corrected in each of the 90 runs; the east X run at 20 cycles has 4,608 net rescues.](by-run.png)

Across the unadjusted primary comparison, 80 of 90 runs improved, nine regressed and one tied. Removing the east X run at 20 cycles leaves 7,664 net rescues with the even/odd network and 4,864 with the other network. The three X-basis runs at three cycles contribute 92 and 16 of the respective full-cohort gains. The figure shows errors per shot. Each acquisition used the same three patches of one processor.

## What can the four hard votes explain?

Each shot has four other released calls from Simplex and Chromobius with different noise priors. Relative to a neural answer, the four bits give 16 disagreement patterns. Within each run we allowed a lookup table to see the held-out answers and choose the better bit for each pattern. Summing the smaller of the two outcome counts gives the fewest errors *any flip-equivariant table using those four relative bits and the run identity* can make on these records. This is a finite hindsight comparison. The deployable training-only table appears above.

| Prespecified 5, 7, …, 29 cycle subset, both bases and all patches (3.9M shots) | Even/odd neural | Neural trained on acquisitions 0–2 |
| --- | ---: | ---: |
| Released neural predictions | 836,121 | 831,540 |
| Hard-vote lookup trained on acquisitions 0–1 | 836,408 | 833,359 |
| Lowest possible errors for the relative-vote lookup in hindsight | 832,957 | 828,927 |
| Lowest possible errors for a lookup using all five absolute bits in hindsight | 831,466 | 827,527 |
| Frozen rule | **828,787** | **826,841** |

On this subset the rule makes 2,679 and 686 fewer errors than the best unrestricted five-bit tables, which may use the absolute values of all four conventional votes and the named neural output. It must use information beyond those five bits and run identity. Our rule also sees modeled probabilities and syndrome patterns; this test does not distinguish their contributions. On the full cohort the unrestricted five-bit floors are 924,935 and 918,819. With access to **both** neural outputs at once, a six-bit lookup can reach 821,653 on the odd-duration subset or 912,264 overall in hindsight. [Shot-level comparison](comparisons.py)

## Recovering probabilities from six checks

The interior of each round has six measured checks. In each of Google's three supplied detector error models, every fault in every one of the 360 runs touches at most two consecutive occupied layers of checks. The outstanding syndrome at a round boundary therefore fits into six bits. We sum over the 64 possible states at each round, tracking both the total probability and the probability weighted by logical parity. That gives the exact full-syndrome logical likelihood under each supplied independent-fault model, evaluated in double precision. The calibrated model on its own made 960,517 errors; calibrated Simplex made 979,638.

The rule also uses a fourth model with an ordinary and a persistent higher-noise state, the four published Simplex/Chromobius calls, and counts of detector events and repeated detections at several time lags. A 300-tree CatBoost classifier decides whether to reverse the neural answer. It was fit on 2,719,577 candidate shots in acquisitions 0 and 1. We selected a single 0.50 threshold on acquisition 2 and used it on all three patches, bases and durations. The model sees each reference decoder's output and uses it during inference. Source calibration-specific priors are supplied inputs. [Probability model](predict.py) · [Feature and threshold fitting](rule.py) · [Training and validation record](frozen.json)

## Replay

Run `python verify.py` and `python comparisons.py` with NumPy and SciPy to check the decisions, all 90 paired results, both training-only baselines and the hindsight floors. The two compressed shot files contain the released outcomes and reference decisions and the two additional predictions, in the original shot order. [Decision bits](decisions.npz) · [Four hard votes](hard-votes.npz)

To start from the original measurements, install CatBoost, Stim and requests as well. The first command fetches only one run. The second checks the archive's published MD5, reconstructs the syndromes and logical outcomes from the physical measurement and sweep bits, and replays all 4.5 million predictions against the packed results. Use `--gpu` with CuPy to run the likelihood calculation on CUDA. A modest BLAS thread count helps for CPU replay.

```sh
python raw_replay.py --fetch --run dataset_3/d3_east/X/r20
python raw_replay.py --archive google_superdense_color_code_d3_d5.zip
python comparisons.py --archive google_superdense_color_code_d3_d5.zip
```

The third command rebuilds the lookup and polarity training counts directly from nine million source shots. Original measurements, priors and reference predictions are from Google Quantum AI's CC BY 4.0 release. We added the probability calculations, fitted model, predictions and paired analysis. [Source archive](https://doi.org/10.5281/zenodo.14238944) · [Input hashes](manifest.json)

A second implementation worked backward through the circuit and matched every held-out decision. All 18 million posterior scores agreed within 4.4 × 10⁻¹⁰. Rebuilding the syndromes and target labels from the physical readouts also matched every shot. Resampling contiguous 5,000-shot blocks within each run gave 2,337 to 3,780 net rescues after the training-selected polarity correction for the even/odd network. The corresponding interval for the separately trained network spans zero. [Backward calculation](independent/replay.py) · [Raw readout](independent/readout.py) · [Block sensitivity](independent/block-check.json)

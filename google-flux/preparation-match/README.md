# Comparing measured paths at matched parity and occupied-link count

At the final time in Cochran et al.'s Fig. 5b,c (λ = 0.5, step 9, t = 2.7), we asked whether a path between the two preparation endpoints occurred equally often in the initial-string and vacuum samples when comparing similar measured configurations. With all shots included, the matched connected fractions were **20.3541%** and **19.7234%**, a difference of **0.6306 percentage points**. Connectivity is common in the vacuum background. The endpoint observable records an occupied path on the measured graph and cannot identify the history of a particular string. [Experiment](https://doi.org/10.1038/s41586-025-08999-9) · [Source shots](https://doi.org/10.5281/zenodo.15008487)

| Endpoint comparison | Initial string | Vacuum | Difference (percentage points) |
| --- | ---: | ---: | ---: |
| All shots, before matching | 4,645,247 / 19,979,940 (23.250%) | 3,220,358 / 19,979,940 (16.118%) | 7.132 |
| All shots, matched | 20.354% | 19.723% | 0.631 |
| All ancillas zero, before matching | 2,545 / 12,416 (20.498%) | 597 / 8,263 (7.225%) | 13.273 |
| All ancillas zero, matched and weighted equally by compilation | 12.388% | 10.890% | 1.498 |

Each class fixes the measured degree parity of all 12 vertices and the total number of occupied links. If a class occurs with frequencies a and b in the two preparations, its common weight is proportional to ab/(a+b). Both matched percentages use this same mixture of within-class fractions. All 11,134 physically possible classes appeared in both unfiltered preparations. Their overlap index, twice the sum of ab/(a+b), was 0.943 on a scale with maximum 1. [Analysis plan](direct-match-plan.md) · [Full results](direct-match.json)

Postselection leaves 1,840 shared classes, containing 7,986 of the 12,416 retained initial-string shots and 6,691 of the 8,263 retained vacuum shots. Requiring at least ten retained shots per arm leaves 26 classes and a compilation-weighted difference of 0.548 percentage points. At twenty shots per arm, the five remaining classes all have zero endpoint connectivity. The selected comparison therefore depends on rare classes. The analysis concerns measured patterns in these hardware runs. Conditioning on these measurements cannot equalize unobserved physical states or correct for preparation and readout errors.

Across the 30 randomized compilations per arm, the unfiltered difference spans **0.552 to 0.709 percentage points** under the reported sensitivity calculation. It uses a t multiplier with 29 degrees of freedom and sums the two arm-specific standard errors, since compilation pairing is undocumented. This calculation measures compilation variation and leaves systematic hardware uncertainty open. [Uncertainty calculation and leave-one-compilation-out check](direct-raw-uncertainty.json)

## Reproduce

Run from this directory with Python 3.11 or newer, NumPy and SciPy. The verifier recomputes both result files, all five support thresholds for each of the three weighting variants, connected-shot denominators, and the 30 equal block sizes per arm. It imports the shared graph definition from [score.py](../score.py).

```sh
python -B verify.py
```

`initial_string.npz` and `no_initial_string.npz` contain unfiltered integer `counts[compilation, word]` and 31 half-open `row_boundaries` for the 30 blocks of 665,998 shots each. Bit j of a word is physical gauge qubit 2j+1. To rebuild from the two original Zenodo files, supply their local directory. Missing inputs download as two byte ranges, 1.30 GB combined. The parser verifies both raw hashes and CRCs and reads literal numeric buffers without executing pickle instructions. [Source and derived hashes, file offsets and boundaries](manifest.json) · [Source documentation](../data/README.md)

```sh
python -B rebuild_raw.py --raw-dir raw --output rebuilt
```

The compact measured histograms derive from Tyler Cochran's v1 dataset and use its Creative Commons Attribution 4.0 license. We extracted one time and coupling and grouped measured link words by circuit compilation. [Dataset and attribution](https://doi.org/10.5281/zenodo.15008487) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

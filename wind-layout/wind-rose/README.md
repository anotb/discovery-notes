# How much would the wind rose have to change?

The frozen Case 4 layout gains **1,851.069 MWh/year** over DEBO on the published wind rose. A change to the wind frequencies can erase that gain. The smallest fraction of probability mass that must change bins is **1.14430%** if only direction frequencies change, or **0.33647%** if direction and speed may change together. These are worst-case thresholds for this pair of layouts and this wake model. They do not give the probability that local weather would reverse the result. [Layout comparison](../README.md) · [Published wind rose](https://github.com/jaredthomas68/thomas2022-8-opt-algs-wflop/blob/41d7290b8cc9bf3d90b25d844312f4790037806d/src/input-files/wind/iea37-windrose-cs4.yaml)

| Allowed change | Smallest change permitting a tie |
|---|---:|
| Reassign frequency among 360 directions, keeping the published speed mix within each destination direction | 1.144295% of probability mass |
| Reassign frequency among any of the 7,200 direction/speed combinations | 0.336473% of probability mass |
| Move selected observations by at most one degree, preserving their speeds and moving the same fraction of every speed bin at each source direction | 14.763330% of observations moved one degree |
| Reassign direction frequencies, keep destination speed mixes, and charge for angular distance around the circle | 0.121006° of **mean** angular transport |

The first two rows use total variation, half the sum of the absolute frequency changes. Moving 1% of the probability from one bin to another costs 1%. For the direction-only tie, the witness moves frequency from 110°, 290°, 109° and 291° into the 248° bin. Its probability rises from 0.39047% to 1.53477%. In the unrestricted joint case, the receiving cell (74°, 16.8 m/s) reaches about **191 times** its original frequency. An explicit change of 1.144918% direction-only or 0.336661% jointly puts the candidate **1.000 MWh/year below** DEBO. [Witnesses and tolerances](results.json)

The one-degree test uses a single movement decision per source direction and carries that direction’s original speed distribution with the moved observations. The circular-distance test permits movement over several degrees and uses the destination direction’s speed mix. Its mean cost averages the angular distance over the entire distribution, including untouched probability. A uniform angular offset is a different experiment.

To avoid concentrating the change into one cell, we also tested a cap on how much *each bin* can change relative to its own baseline frequency. A tie first becomes possible at **±7.7391% per direction bin** or **±6.3213% per joint bin**. These adversaries reweight bins above and below a weighted median of the layout power differences. They do not require a 191-fold increase in any bin.

## Verification

For each turbine layout we call the published `WindFrame`, `GaussianWake` and `DirPower` functions at each of 360 directions and 20 speeds. Their weighted sums reproduce 2,913,220.604170285 MWh/year for DEBO and 2,915,071.673115304 MWh/year for the frozen layout. The original joint weights sum to 0.9999999999817569 because of rounding. We divide them by that sum before computing probability distances. The gain is unchanged to the displayed precision. [Per-bin powers, MW, and original joint weights](case4-bins.npz) · [Published calculator](https://github.com/jaredthomas68/thomas2022-8-opt-algs-wflop/blob/41d7290b8cc9bf3d90b25d844312f4790037806d/src/physics-models/provided_model.py)

For total variation, the minimizing redistribution removes available mass from the highest-gain bins first and adds it to a lowest-gain bin. An independent linear program returns the same threshold. A lower-bound certificate checks that any smaller transfer falls short. For the adjacent-step and circular-distance cases, the replay checks feasibility, the signed gain, and a matching dual lower bound. All reported ties and negative-gain witnesses reproduce their target within 0.000001 MWh/year. No weather measurements or uncertainty estimates are used.

From this directory, check the saved witnesses using Python and NumPy. To recompute the thresholds, run the SciPy solver. Its output includes each complete 360 × 20 adversarial probability table, including explicit one-MWh losses. The last two commands also rebuild the per-bin powers from the hash-pinned upstream calculator and rerun the analysis with those powers.

```sh
python check_witnesses.py
uv run --script robustness.py
uv run --script make_bins.py
uv run --script robustness.py --bins replay-bins.npz --output-dir fully-rebuilt
```

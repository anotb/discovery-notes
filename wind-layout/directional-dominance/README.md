# Higher modeled generation at every tabulated wind direction

This 81-turbine layout improves on the published DEBO design at **all 360 directions** in IEA Wind Task 37 Case Study 4. Its annual gain on the source wind rose is **34.7162 MWh**, or about **0.00119%** of the farm total. The result matters for its directional consistency. The [larger-gain design](../README.md) improves annual energy by 1,851.07 MWh but has losses in 135 individual direction bins. [Published comparison and DEBO reference](https://doi.org/10.5194/wes-8-865-2023)

| Number of equally spaced sectors | Sectors with a gain | Smallest contribution gain under the original wind rose | Smallest gain annualized at that sector's wind distribution |
|---:|---:|---:|---:|
| 12 | 12 | 0.84540 MWh | 19.85468 MWh/year |
| 36 | 36 | 0.22588 MWh | 16.00185 MWh/year |
| 360 | 360 | 0.01550 MWh | 11.00608 MWh/year |

The first sector starts at 0° and includes integer meteorological bearings up to, but excluding, the next sector boundary. Each direction retains the original 20 wind-speed probabilities conditional on that direction. Dividing the contribution by the original probability of its sector gives the annualized figure. The **0.01550 MWh** in the last row is about **15.5 kWh**, the smallest increase contributed by one bin to the original year's total. The two minima in a row may occur in different sectors. [Complete per-bearing results](direct.json)

The gain under a reweighted wind rose is a weighted sum of the 360 conditional gains. As all terms are positive, it remains positive for any nonnegative distribution of frequency across those 360 directions whose probabilities sum to one. This statement assumes the benchmark wake model, turbine power curve and conditional speed distributions.

## What happens between the tabulated directions?

We optimized coordinates against the original grid and added weak directions from a 0.1° grid, modeling intermediate wind-speed probabilities by linear interpolation of the two adjacent tabulated distributions. This layout gained at all 3,600 tenths of a degree used in that search. A finer test at 36,000 hundredths of a degree found **two losses**. At 157.96° the conditional change was **−0.2563 MWh/year** and at 157.97° it was **−0.6510 MWh/year**. Both are replayable directly with the authors' evaluator. These counterexamples rule out continuous-direction dominance for this layout under this interpolation. [Stress-test results](offgrid.json)

## Geometry and replay

The farm has 30, 10, 15, 13 and 13 centers in parcels IIIa, IIIb, IVa, IVb and IVc respectively, matching DEBO's allocation. Its minimum pair distance is **409.1972 m** against a minimum of 396 m; the smallest distance to a parcel edge is **0.0150 m**. This is a numerical benchmark layout with effectively boundary-touching centers. The narrow modeled gain has not been demonstrated in field production.

```sh
uv run --script check.py
uv run --script stress.py
```

The first script fetches digest-pinned upstream files through the parent packet, checks the candidate hash and both layouts' spatial constraints, recalculates both layouts' power by direction, and checks the 360 signs and two between-grid losses. The second script replays all 36,000 interpolated bearings with a separately compiled Gaussian wake calculation. [Candidate coordinates in meters](coordinates.json) · [Original evaluator](https://github.com/jaredthomas68/thomas2022-8-opt-algs-wflop/blob/41d7290b8cc9bf3d90b25d844312f4790037806d/src/physics-models/provided_model.py)

A second calculation enclosed each direction’s gain with 120-bit interval arithmetic. The weakest was at 273°, equivalent to 1.2564 kW of conditional mean power. [All 360 sign certificates and exact geometry checks](independent/)

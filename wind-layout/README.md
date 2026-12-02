# A higher-yield layout for the IEA offshore wind benchmark

We also bounded how much any layout could produce. The site's shape and turbine spacing force at least **50,966 MWh of annual wake loss** under the reference model, even if the turbines can move anywhere in the five permitted parcels. [Geometry, energy bound and independent replay](global-bound/)

![The published DEBO turbine positions and the new positions, with the annual energy gain under the reference model and eight one-at-a-time changes.](layout-comparison.png)

On IEA Wind Task 37 Case Study 4, the published evaluator predicts **1,851.07 MWh more electricity per year** for this 81-turbine layout than for the DEBO design, the best of eight algorithms in Thomas et al. The gain is **0.06354%** of the DEBO layout's modeled annual generation. This is a comparison to a specific archived design. The case is inspired by Borssele III and IV, and neither measured farm production nor worldwide record status follows from the calculation. [Primary study](https://doi.org/10.5194/wes-8-865-2023) · [Archived DEBO geometry](https://github.com/jaredthomas68/thomas2022-8-opt-algs-wflop/blob/41d7290b8cc9bf3d90b25d844312f4790037806d/results/optimization-results/debo.yaml)

We replayed the layouts against 120 m wind measurements from two Borssele buoys. The benchmark winner lost 3,604 modeled MWh per 8,760 hours over the longer record and gained 1,955 over the shorter one. On the dates sampled by both buoys it gained at both sites. A different layout, designed to beat DEBO at every wind direction under the benchmark speed distributions, kept small gains of 29 and 26 MWh on the two full records. [Buoy results, coverage and independent replay](observed-winds/)

| Quantity | Published DEBO | New layout |
|---|---:|---:|
| Annual energy, MWh | 2,913,220.604 | 2,915,071.673 |
| Closest turbine centers, m | 407.547 | 396.015 |
| Closest turbine center to parcel edge, m | 0.000011 | 0.015 |
| Turbines in IIIa / IIIb / IVa / IVb / IVc | 30 / 10 / 15 / 13 / 13 | 30 / 10 / 15 / 12 / 14 |

Each turbine center belongs to a permitted polygon and each pair is separated by at least 396 m, twice the reference rotor diameter. The **1.5 cm margin** above the spacing threshold is meaningful only as a numerical feasibility check. Both layouts put turbine centers effectively on parcel boundaries. A construction design would need setbacks, installation tolerances, geotechnical, cable and other site-specific constraints. [Boundary data](https://github.com/jaredthomas68/thomas2022-8-opt-algs-wflop/blob/41d7290b8cc9bf3d90b25d844312f4790037806d/src/input-files/farms/iea37-boundary-cs4.yaml)

We also moved both layouts inward under the same geometry-only rule, without using energy scores to select the adjustments. Requiring at least 5, 10 or 25 m clearance to parcel edges **and** adding the same amount to minimum turbine spacing left gains of **1,726, 1,633 and 1,421 MWh/year**, respectively, versus the correspondingly adjusted DEBO layouts. Under the 25 m scenario, individual turbines moved up to 86 m in the parent and 96 m in the challenger. These are six separate test layouts with added reserves; neither adjusted design was optimized for the new constraints. [Siting coordinates and scores](siting-control.json)

## How the layout changed

We started with the published DEBO coordinates. Small simultaneous turbine adjustments improved modeled generation by 40.7 MWh/year. We then opened boundary slots by sliding neighboring turbines along their perimeter, moved one turbine from another parcel into each promising slot, and locally reoptimized the coordinated positions. A 120-direction approximation screened moves. The full 360 directions and 20 speed bins selected finalists. The first successful relocation initially lost energy before refinement. Three rounds produced the frozen layout, with a net transfer of one turbine from IVb to IVc. This uses established wake-model and constrained-optimization techniques. [Trial results and full per-direction evaluator receipts](receipts.json)

After freezing the result, we tested eight variations of the same wake model. Across fixed wind-direction rotations of ±0.5° and ±2°, speed scaling of ±3%, and wake-expansion changes of ±10%, the modeled improvement ranged from **756 to 3,177 MWh/year**. These comparisons test sensitivity to individual assumptions. They do not establish a field confidence interval or resolve wind-model error at the scale of the reported gain. [Sensitivity results](sensitivity.json)

## Verification and search

From this directory, run the first command to validate the frozen result. The second reruns the search in a temporary work directory with up to three Numba threads.

```sh
uv run --script verify.py
uv run --script search/reproduce.py
```

To reproduce the additional setbacks and check their power with the original evaluator, run `uv run --script siting.py`. A clean search run on the original Windows host reproduced the frozen coordinate file byte for byte (SHA-256 `2e32180de5c90f8bff6d9c89487ac1d86b27d2ec7a7364f6825908ec2dba15c7`).

The verifier downloads five source files at commit `41d7290b8cc9bf3d90b25d844312f4790037806d` and checks each SHA-256 before use. It recalculates the parent and candidate from their coordinates using the authors' unmodified Python implementation. The checker separately verifies the turbine count, polygon containment, pairwise distance, and every AEP value in the candidate YAML. Search replay may vary slightly with the optimizer and platform. The frozen coordinates and official evaluation determine the result. [Original evaluator](https://github.com/jaredthomas68/thomas2022-8-opt-algs-wflop/blob/41d7290b8cc9bf3d90b25d844312f4790037806d/src/physics-models/provided_model.py) · [IEA-format candidate](layout.yaml) · [Coordinate pairs in meters](coordinates.json)

A different test lets the wind frequencies change adversarially. Moving 1.1443% of direction probability between bins can erase the nominal gain, with each direction’s wind-speed distribution held fixed. The smallest shift across all direction-and-speed bins is 0.3365%. These are model thresholds. [Wind distributions, losing examples and proof](wind-rose/)

A second layout gained 34.716 MWh/year and improved every one of the 360 published wind directions with their speed distributions held fixed. It lost at two intermediate bearings. [All-direction comparison, exact sign checks and counterexamples](directional-dominance/) · [Independent interval proof](directional-dominance/independent/)

A third layout improves on DEBO at **every real bearing** under the specified continuous-angle model. Between the published bearings, the wind-speed distribution may be any mixture of the two neighboring distributions. The verified gain exceeds 7.18 MWh/year even at the least favorable angle, equivalent to about 0.82 kW of mean farm power. Under the original wind rose this layout gains 34.425 MWh/year. [Continuous-angle proof, coordinates and counterexample tests](continuous-directions/)

We also kept the published DEBO coordinates untouched and imposed tighter siting constraints on the challenger alone. A layout with at least 1.09999 m of clearance beyond both constraints gained 1,340.5 MWh/year. At 5.03749 m of clearance the gain was 4.68 MWh/year. The best 5.1 m layout we tested fell below DEBO. [Four layouts, raw margins and evaluator outputs](setback-vs-original/)

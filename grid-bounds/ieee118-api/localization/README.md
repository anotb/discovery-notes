# A four-region certificate for the IEEE 118-bus API case

The global lower bound improves to **$246,556.932727727/h** after restricting the reactive output of three generators and checking all four parts of the remaining search space. The published feasible upper bound is **$249,615.004919327/h**. The remaining width is about $3,058.07/h, or **1.2251%** of the upper bound. This removes 88.12% of the uncertainty bracketed by the October 2026 catalogue.

## Replay

Run the following command from this directory. The verifier uses the tagged instance in the parent directory, seven local integer witnesses, and the shared AC verification routines. Python 3.10+ and python-flint are required. No optimization solver or network connection is needed once python-flint is installed.

```sh
uv run --with python-flint==0.9.0 python verify.py
```

## How the seven witnesses fit together

One already-verified feasible dispatch costs less than $249,616/h. A globally minimizing dispatch must therefore have cost at most that cutoff. The first three certificates optimize a signed reactive generator output in MVAr over the grid equations **and** this cost cap. The cost-cap multiplier is nonnegative. Bounding the Lagrangian over the voltage and generator limits proves the following ranges for any minimizing dispatch.

| Generator bus | Verified bound, rounded outwards | Integer bound used for partition |
| --- | ---: | ---: |
| 8 | Q ≥ −283.141236 MVAr | Q ≥ −284 MVAr |
| 69 | Q ≤ 137.258230 MVAr | Q ≤ 138 MVAr |
| 113 | Q ≤ 161.037883 MVAr | Q ≤ 162 MVAr |

The remaining four witnesses bound the generation cost. Each uses one interval for bus 8 and one for bus 69. All four preserve the physical lower limit of −168 MVAr at bus 113 and impose the proven upper limit of 162 MVAr. The adjacent intervals include their endpoints, so no dispatch at a partition boundary is lost.

| Q at bus 8 (MVAr) | Q at bus 69 (MVAr) | Regional lower bound, USD/h, rounded down |
| --- | --- | ---: |
| [−284, 12] | [−300, −125] | 246,658.203822100 |
| [−284, 12] | [−125, 138] | 247,101.427872533 |
| [12, 300] | [−300, −125] | **246,556.932727727** |
| [12, 300] | [−125, 138] | 246,976.636672793 |

The least of the four regional lower bounds applies globally. All cost certificates respect the original case's generator costs, bus shunts, tap ratios, both line-end thermal limits and all 186 branch-angle limits. The ranges are a proof device and imply no change to the grid's permissible dispatch policy.

The underlying network, original feasible witness, previous certified bounds and licenses are documented with the single-witness result. [Model and attribution](../README.md) · [Original catalogue](https://doi.org/10.5281/zenodo.23592205) · [Exact regional claims](claims.json)

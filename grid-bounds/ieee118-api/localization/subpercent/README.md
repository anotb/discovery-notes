# A sub-1% interval for the congested IEEE 118-bus benchmark

The global minimum generation cost on PGLib-OPF v23.07's 118-bus Active Power Increase case is between **$247,179.777443693 and $249,615.004919327 per hour**. The endpoints are **$2,435.23/h apart**, or **0.9755934%** of the feasible upper endpoint. The October 2026 certified interval was $25,751.18/h wide. This result removes **90.54%** of that uncertainty. The feasible upper dispatch is the one already certified by Daugherty, Ward and Ryan. The precise optimum remains open. [October certificates](https://doi.org/10.5281/zenodo.23592205) · [Original benchmark input](https://github.com/power-grid-lib/pglib-opf/blob/v23.07/api/pglib_opf_case118_ieee__api.m)

This is a frozen copy of the first checkpoint in this search to fall below 1%. It contains nine successive splits and 13 final region witnesses. Its immediate predecessor had a global lower bound of $247,114.746072743/h, which left a relative width above 1%. The tree was frozen at 06:16:31 UTC on December 1, 2026. [Exact tree, regions and endpoint fractions](tree.json)

An independent interval-arithmetic replay reconstructs the network, revisits all three initial reactive-power restrictions and checks every branch of the partition. It gives the slightly tighter endpoints **$247,179.779095/h** and **$249,615.004913/h**. [Independent proof and replay](independent/)

## Replay

From this directory, run the following command with Python 3.10+ and python-flint. The checker uses the bundled network and verification code in the parent package. It reads the compressed witnesses directly, without rerunning an optimizer.

```sh
uv run --with python-flint==0.9.0 python verify.py
```

The checker verifies the three original reactive-output range certificates. It then reconstructs the four starting regions and every later split from the generator limits. Both children include their shared boundary. Each terminal witness uses precisely the resulting bounds. The checker verifies its SHA-256 digest and its rational lower cost, takes the least of all 13 costs, and checks the 1% inequality using exact endpoint fractions. [Compressed region witnesses](witnesses.zip) · [Initial ranges and four-region proof](../README.md) · [Feasible upper replay and attribution](../../README.md)

Each accepted split used a fresh semidefinite optimization in each child, followed by exact certificate verification. The extra information comes from applying the generator-current inequalities on tighter reactive-power ranges. Changes in the reported bound measure proof strength, with no claimed reduction in grid operating cost.

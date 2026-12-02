# A charging protocol that stays near the coolest choice across thermal models

On the 224-protocol menu of Attia and colleagues, the sequence **5.2C, 4.8C, 4.8C, 156/35 C** is the unique minimax choice for predicted peak temperature rise. Under any positive mixture of exponential cooling responses its peak is **less than 8.79% above** the best protocol for that particular response. A concrete two-mode response puts the excess above 8.7579%. All other protocols exceed 12.81% for at least one single-mode response. This is a result about a thermal model over the first 80% of charge. Lifetime and cell temperatures require separate measurements. [Protocol paper](https://doi.org/10.1038/s41586-020-1994-5) · [Authors’ menu generator](https://github.com/chueh-ermon/battery-fast-charging-optimization/blob/0068fd0136bcd65884f5cd94b2b967c1ba73a668/policies.py)

The original generator explicitly excludes the constant 4.8C protocol. When this protocol is admitted and the comparator is recomputed on all 225 choices, **constant 4.8C** is the unique minimax protocol. Its excess falls between 14.909% and 14.99%. Each nonconstant alternative has excess at least 17.36% in the fast-cooling limit. The percentage goes up on the expanded menu because its best achievable peak changes with the thermal response.

## What the thermal kernel represents

Start every comparison at ambient temperature. Use constant-resistance heating proportional to the square of the nominal C-rate and the same linear thermal model for every protocol. Time is in units of 600 s. For a single mode with physical cooling time $\tau$, write $\lambda=600/\tau$ and

$$
H(t,\lambda)=\int_0^t I(s)^2 e^{-\lambda(t-s)}\,ds.
$$

For a nonzero finite nonnegative measure $\mu$, the temperature readout is proportional to $\int H(t,\lambda)\,d\mu(\lambda)$. This includes networks $C\dot T+GT=bI^2$ with symmetric positive definite heat capacity $C$, symmetric positive semidefinite conductance $G$, and readout $b^\top T$. In the eigenbasis of $C^{-1/2}GC^{-1/2}$ the impulse-response coefficients are the squared components of $C^{-1/2}b$. A distributed source therefore gives a guarantee on temperature averaged with the same source weights. A core or surface temperature measured with different weights can have a different response.

For a single mode the temperature on a constant-current stage is monotone and its maximum is at an endpoint. A sum of modes need not have that property for an arbitrary charging schedule. Both proposed winners have nonincreasing currents. For these schedules the maximum over the entire 600 s is still at an endpoint. To see this, write $p_i=I_i^2$ and let $t_i$ be the end of stage $i$. At entry to stage $j$, the single-mode derivative, multiplied by $e^{\lambda t_{j-1}}$, is

$$
p_1-\sum_{i<j}(p_i-p_{i+1})e^{\lambda t_i}.
$$

It starts positive at $\lambda=0$ and is nonincreasing in $\lambda$. Within the stage, the derivative of each mode acquires a factor $e^{-\lambda u}$ after time $u$. Fast negative terms fade faster than slow positive terms. More precisely, if $\lambda_*$ separates their signs, multiplying the total derivative by $e^{\lambda_* u}$ makes it nondecreasing. The temperature can have an interior minimum, but no interior maximum above the endpoints.

## Bounding an infinite family of kernels

For each rival $r$ and endpoint $j$ of the proposed winner $w$, we store four nonnegative comparison weights $v_k$ summing to one. The checker verifies

$$
H_{w,j}(\lambda)\le R\sum_{k=1}^{4} v_k H_{r,k}(\lambda)
\qquad\text{for all }\lambda\ge0 .
$$

The weights may depend on $r$ and $j$ but are fixed across all modes. Integrating the inequality against any allowed $\mu$ bounds the winning protocol's endpoint by $R$ times the rival's largest endpoint, hence also by $R$ times its true peak. The frozen weights can be verified without rerunning any optimization. [224-protocol weights](official-dual.json) · [225-protocol weights](restored-dual.json)

Each $H$ and each positively weighted sum of endpoints is a Laplace transform of a positive measure supported on delays between zero and one. Its log is convex, and its second derivative is a variance bounded by $1/4$. Over a parameter interval of width $h$ the chord joining the endpoint log values exceeds the function by at most $h^2/32$. We apply this bound to the denominator and use convexity of the numerator. Rational interval endpoints, outward-rounded Arb exponentials and integer comparisons then prove the inequalities on 583 intervals for the published menu and 875 for the expanded menu. For $\lambda>120$ every stage attenuates earlier heat by less than $10^{-7}$, giving the remaining tail bound. [Continuum check](multiple_modes.py)

The converse uses explicit two-mode kernels and monotone comparison schedules. For the published menu the rates $\lambda$ are 0.16910 and 9.37024, with relative weights 0.19741 and 1. This corresponds to cooling times of about 3,548 s and 64 s. The comparator begins 7C, 5.2C, 4.4C. For the expanded menu the rates are $10^{-7}$ and 5.66241, with relative weights 0.15851 and 1, and the comparator begins 7C, 4.8C, 4.4C. The near-adiabatic mode in that example is permitted by the model. Each losing design can already be separated from the winning upper bound using a single-mode witness. [Single-mode verification](thermal.py)

## Nominal schedule and measured-life checks

Each nominal stage transfers 20% of capacity. The fourth rate follows from the first three and the ten-minute duration. At each represented nominal rate $I$ a stage spends fraction $1.2/I$ of the ten minutes. Sorting by current and comparing the integrated upper quantiles gives an exact convex-order check independent of the hinge-function calculation. All 224 schedules give 91 time-weighted distributions. Three orders of the same four rates share the least distribution. Restoring the 4.8C point mass gives a smaller value for every strictly convex rate penalty by Jensen's inequality. The archived CSV rounds the fourth rate to three decimal places; interpreting the rounded strings as exact changes the calculated charge time by up to 0.04145 s. The mathematical results use the paper's time constraint, not a measured laboratory current trace. [Source CSV](https://github.com/chueh-ermon/battery-fast-charging-optimization/blob/0068fd0136bcd65884f5cd94b2b967c1ba73a668/data/policies_all.csv)

In the nine deliberately selected validation protocols, the constant-resistance integrated heating order agrees with 34 protocol-mean lifetime comparisons, disagrees with one and ties one. All five measured lifetimes per protocol are included. None of the three minimum-dose permutations appears in the nine; their ordered thermal and lifetime predictions have no direct validation there. The separate two-stage Severson table has 124 distinct cells. Counts are computed within calendar batch because the rest times differ, and repeated protocols contribute their mean. In the April batch the 0.15-minute matching window selects 21 protocol pairs, giving 16.5 concordant pairs to integrated heating and 9 to slower nominal charging, with tied values counting half. The comparisons share protocols; they do not represent 21 independent experiments. Attia trained its early-outcome predictor partly on the Severson dataset. [Validation outcomes](https://github.com/chueh-ermon/battery-fast-charging-optimization/blob/0068fd0136bcd65884f5cd94b2b967c1ba73a668/figures/SI/validation_plots/final_results.csv) · [Severson et al., Methods and Supplementary Table 9](https://doi.org/10.1038/s41560-019-0356-8)

## Replay

Run from this directory with standard Python and python-flint.

```sh
python -m pip install python-flint
python verify.py
python thermal.py
python multiple_modes.py
```

To check the source data, pass a folder containing the linked `policies_all.csv` and `final_results.csv` to `verify.py`. Place the Severson table in that folder as `external.csv` to run the optional batch check.

# The global dispatch cost of the congested IEEE 57-bus benchmark

**The minimum generation cost rounds to $36,242 per hour** for the IEEE 57-bus case under Active Power Increase, or API, in PGLib-OPF v23.07. The library already printed that value. A new, exact lower-bound certificate establishes that the global optimum rounds to it, even allowing every feasible dispatch in the AC model. [Benchmark case](https://github.com/power-grid-lib/pglib-opf/blob/v23.07/api/pglib_opf_case57_ieee__api.m) · [Published baseline](https://github.com/power-grid-lib/pglib-opf/blob/v23.07/BASELINE.md)

| Certified quantity | USD per hour |
| --- | ---: |
| Previous lower bound, rounded down | 36,228.854000817 |
| Lower bound from the rational factor and its residual | **36,242.403275363** |
| Stronger lower bound from independent complex interval verification | **36,242.407780720** |
| Published feasible upper bound, rounded up | **36,242.473530496** |

The strongest interval is **less than $0.065750/h wide**, about 207 times narrower than the October 2026 interval. The rational-factor certificate alone puts the endpoints within $0.07026/h. The upper endpoint comes from Bryan W. Daugherty, Gregory Ward and Shawn Ryan. Their exact feasibility checker and angle-lift proof both passed when replayed against the same network. The improvement measures our knowledge of the minimum cost. [Rational-factor endpoints](endpoints.json) · [Independent lower verification](independent/) · [October certificates](https://doi.org/10.5281/zenodo.23592205)

## Check the interval

From this directory, use Python 3.10+ and python-flint. This command uses the fixed integer witness and rational arithmetic to verify the lower endpoint locally. It requires no optimizer or network access once python-flint is installed.

```sh
uv run --with python-flint==0.9.0 python verify_lower.py
uv run --with python-flint==0.9.0 python independent/verify.py
```

For the upper endpoint, install Rust and Cargo and run the command below. It downloads the 66 MB upstream archive, checks its SHA-256, rebuilds the authors' checker from its locked dependencies, and runs the feasible-box and angle-lift checks. Windows also requires a working C++ linker. To use a previously downloaded archive, pass `--archive path/to/archive.zip`.

```sh
python replay_upper.py
```

The upper replay checks all 80 branches. The rational-factor replay eliminates 15 zero-current buses and checks an 84-by-84 real symmetric form. The independent checker uses a complex interval LDL factorization and a supporting diagonal bound. Its directory contains instructions for verifying the stronger endpoint. The bundled network is byte-identical to the tagged IEEE input. [Integer lower witness](lower-certificate.json) · [Rational-factor checker](verify_lower.py) · [Independent checker](independent/) · [Upper replay](replay_upper.py)

## Why the lower bound holds

At 15 buses the net power injection from generators and loads is identically zero. The minimum allowed voltage magnitude is strictly positive, so the corresponding current-balance equation must also hold. We use the network admittance matrix to eliminate those bus voltages exactly. We keep their voltage limits, loads and shunts in the original inequalities as applicable. Both ends of every transformer or line retain their apparent-power limits. The remaining model includes tap ratios, line charging, angle limits, generator limits, costs and the 100 MVA base.

The witness combines power-balance equations, weighted voltage and angle limits, and supporting planes for the thermal limits. The checker minimizes the resulting Lagrangian over each generator's dispatch range. The remaining quadratic form in voltage has a rational near-factorization. Its exact residual bounds how much its smallest eigenvalue could fall below zero. The voltage limits bound the corresponding error in cost. All rounding that enters the proof weakens the lower bound. The floating-point semidefinite solver was used to find multipliers and does not participate in verification.

## Prior work and scope

Zero-injection strengthening and Kron reduction are established techniques. A 2016 presentation already described the lifted zero-injection equations and listed 15 such buses on the IEEE 57-bus topology. The contribution here is the stronger, reproducible certificate on this version of the congested case. [Madani and collaborators, zero-injection bus equalities](https://www.ferc.gov/sites/default/files/2020-08/T-2A-3-Lavaei.pdf#page=106)

Oustry's 2022 results include a 57-bus API case from **v21.07**. Although the case names match, its demand and generator limits differ. Active demands changed at 35 buses between v21.07 and v23.07, and total load changed from 1,442.35 MW to 1,440.46 MW. For the **v23.07** file used here, the comparison is with the October 2026 exact interval. These endpoints establish the five-digit printed cost. They leave the cost within that interval unresolved. [Oustry's paper](https://doi.org/10.5802/ojmo.17) · [Earlier network](https://github.com/power-grid-lib/pglib-opf/blob/v21.07/api/pglib_opf_case57_ieee__api.m) · [October results discussion](https://github.com/power-grid-lib/pglib-opf/issues/49)

The unmodified case file is from the IEEE PES Task Force on Benchmarks for Validation of Emerging Power System Algorithms. It is distributed under CC BY 4.0. The external upper-bound material is retrieved from its authors and retains their original license. [PGLib attribution and license](https://github.com/power-grid-lib/pglib-opf/tree/v23.07) · [Upper-bound authors and archive](https://doi.org/10.5281/zenodo.23592205)

The authors posted the October catalogue in the PGLib repository. Their open thread provides a public place to discuss follow-on certificates for the same cases. [PGLib issue 49](https://github.com/power-grid-lib/pglib-opf/issues/49)

# A tighter global cost bound for the congested IEEE 118-bus grid

The minimum generation cost on PGLib-OPF v23.07's **118-bus Active Power Increase case** lies between **$247,922.213584 and $249,615.004913 per hour**. The October 2026 rigorous interval was about $25,751/h wide. The 292-region certificate narrows it to **$1,692.79/h**, removing **93.43%** of that uncertainty. The exact global minimum remains unresolved. [292-region certificate](localization/terminal/) · [Offline independent replay](localization/terminal/independent/) · [October catalogue](https://doi.org/10.5281/zenodo.23592205)

## One certificate for the whole grid

| Certificate or relaxation | Global lower bound, USD/h, rounded down |
| --- | ---: |
| October catalogue | 223,863.825761754 |
| Eliminate zero-current buses and add current limits at fixed-power buses | 231,101.773190003 |
| Add current envelopes for variable generator injections | 242,594.558144383 |
| Add current limits at both ends of branches and refine the numerical multipliers | 245,862.328613208 |
| Add neighboring-bus voltage and current envelopes | 245,867.155227957 |
| Independently verify a tighter diagonal bound on the same witness | **245,867.270584** |

The rows compare the certificates actually obtained at each stage. The differences include numerical optimization quality. The largest improvement came from constraining the **current implied by the variable power injected at generator buses**. [Final rational witness](certificate.json) · [Exact rational endpoints](endpoints.json) · [Independent verification](independent/)

## Four operating regions

A further calculation bounds reactive generation at three buses and partitions the remaining possibilities into four overlapping closed regions. The worst of the four certificates raises the global lower bound to **$246,556.932727/h**. Combined with the same feasible upper bound, this leaves **$3,058.08/h** of uncertainty, about **1.225%** of the upper endpoint. The partition and all seven certificates can be checked offline. [Domain coverage, certificates and replay](localization/)

Subdividing the weakest regions and solving for new multipliers in each child brought the gap below 1%. All **13** regions in the frozen partition prove a lower bound of at least **$247,179.777443/h**. The same feasible upper leaves **$2,435.23/h** of uncertainty, **0.9756%** of the upper endpoint and **90.54%** narrower than the October interval. [Frozen tree, 13 witnesses and offline checker](localization/subpercent/)

## Replay

From this directory, run the rational checker with Python 3.10+ and python-flint. The checker uses the network file and integer witness included here, together with the shared AC-model routines in the parent directory. It needs no optimizer, network connection or GPU once the dependency is available.

```sh
uv run --with python-flint==0.9.0 python verify.py
```

The independently written checker reconstructs the Hermitian matrix in complex coordinates and verifies both endpoints with directed interval arithmetic. Its README gives the offline command and the certificate sources. [Independent replay instructions](independent/README.md)

To run the October authors' original upper checker as well, install Rust, Cargo and a suitable linker, then use the command below. It retrieves a SHA-256-pinned archive from Zenodo, rebuilds the checker with locked dependencies, confirms the exact feasible upper endpoint and replays the unwrapped-angle check. An already downloaded archive can be supplied with `--archive PATH`.

```sh
python replay_upper.py
```

## Why the inequalities hold

Write `v = |V|²`, and let `p + iq` be a bus's net complex power injection in per unit. The full admittance matrix, including transformers, shunts and line charging, gives the bus current. The physical balance equation implies `|I|² = (p² + q²)/v`.

1. At ten zero-injection buses, positive voltage magnitude implies zero current. Exact linear elimination removes these voltage coordinates while preserving their limits in the constraints.
2. With power fixed, the secant of the reciprocal on the permitted voltage interval gives a linear upper bound on `|I|²`. With variable power, `(p²+q²)/v` is jointly convex for positive `v`. A plane that dominates it on every corner of a box of allowable `p`, `q` and `v` therefore dominates it everywhere in that box. The verifier computes the necessary plane intercept from the rational corner values. Where there are several generators at a bus, their dispatch limits are aggregated and the fixed demand is deducted.
3. At either end of a branch, `|I|² ≤ Smax²/v`. A reciprocal secant again gives a valid linear upper bound. Each end's current uses its own tap-side and charging coefficients.
4. For neighbors of a bus with fixed nonzero injection, `D = (YV)i conj(Vj) / conj(Si)` satisfies `D |Vi|² = Vi conj(Vj)`. Bounds on voltages and branch angles give bounds on the real and imaginary components and their sums or differences. The four McCormick product inequalities give additional valid linear cuts for each scalar projection.

The verifier combines these inequalities with the ordinary AC constraints using nonnegative weights, accounts for voltage and angle bounds, and minimizes over the generators' actual real and reactive dispatch limits. A rational factorization with a bounded residual certifies the remaining voltage quadratic form. The independent implementation uses a complex interval LDL factorization and a different residual correction. [Rational checker](verify.py) · [Complex interval checker](independent/)

## Comparison and attribution

The reference interval is the published, machine-checkable October 2026 catalogue. Oustry's 2022 paper also studied congested 118-bus networks, using v21.07. Between v21.07 and v23.07, active demand changed at 89 buses, total demand changed from 6,880.64 to 6,874.82 MW, and 37 generator rows changed. The numeric bounds for that earlier case therefore cannot be carried over directly. The result here compares certified intervals for the same pinned file. [Earlier study](https://doi.org/10.5802/ojmo.17) · [v21.07 network](https://github.com/power-grid-lib/pglib-opf/blob/v21.07/api/pglib_opf_case118_ieee__api.m) · [v23.07 network](https://github.com/power-grid-lib/pglib-opf/blob/v23.07/api/pglib_opf_case118_ieee__api.m)

The unmodified network file is from the IEEE PES Task Force on Benchmarks for Validation of Emerging Power System Algorithms and is licensed under CC BY 4.0. The feasible-box coordinates are credited to Bryan W. Daugherty, Gregory Ward and Shawn Ryan and retain the CC BY-NC 4.0 license of the original work. The independent directory gives extraction details and attribution. [PGLib license](https://github.com/power-grid-lib/pglib-opf/tree/v23.07) · [Upper-bound source](https://doi.org/10.5281/zenodo.23592205) · [Independent data attribution](independent/README.md)

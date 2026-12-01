# Global cost bounds for AC power dispatch

On the congested IEEE 118-bus case, current constraints and 13 operating regions reduce the certified range of possible minimum costs from roughly $25,751/h to **$2,435.23/h**, closing **90.54%** of the October 2026 gap. On IEEE RTS 24, the remaining uncertainty is **$6.91/h**, which fixes the v23.07 global optimum to the nearest $10. Each result includes a check of a feasible dispatch and a lower bound. [IEEE 118-bus checkpoint](ieee118-api/localization/subpercent/) · [IEEE RTS 24-bus result](rts24-api/)

## Small-angle cases

The global optima round to the published five significant digits on two PGLib-OPF v23.07 small-angle-difference cases. The new lower bounds below are checked with rational arithmetic and outward-rounded tangent bounds. The upper bounds are published feasible-point certificates from Daugherty, Ward and Ryan. Both upper certificates, including the unwrapped branch angles, were replayed on the same network files. Units throughout are US dollars per hour. [PGLib baseline](https://github.com/power-grid-lib/pglib-opf/blob/v23.07/BASELINE.md) · [Upper certificates and previous rigorous lower bounds](https://doi.org/10.5281/zenodo.23592205)

| Case | Catalogue lower, rounded down | New lower, rounded down | Published upper, rounded up | Rounded minimum |
| --- | ---: | ---: | ---: | ---: |
| IEEE 57 SAD | 38,644.968292060 | 38,663.212024900 | 38,663.316484223 | 38,663 |
| EPRI 39 SAD | 148,310.143885921 | 148,336.779329608 | 148,340.943167461 | 148,340 |

For the IEEE case, the interval is less than $0.104460/h wide and stays inside the nearest-dollar rounding bin. For the EPRI case, the interval is less than $4.163838/h wide and stays inside the nearest-ten-dollar bin. These intervals are about 176 and 7.4 times narrower than their counterparts in the October 2026 rigorous catalogue. [IEEE 57 exact values](ieee57-sad/endpoints.json) · [EPRI 39 exact values](epri39-sad/endpoints.json)

A separate checker reconstructs the EPRI 39 problem in complex coordinates. It verifies a slightly tighter interval, **148,336.7793631 to 148,340.943166**, using an interval factorization for the lower bound and an interval solve of the physical power-flow equations for the upper bound. [Independent verification](independent/)

## Verify

Both lower checks use a fixed witness of integer multipliers and factor entries. They require Python 3.10+ and python-flint. With that dependency installed, they run offline and require no optimizer.

```sh
uv run --with python-flint==0.9.0 python verify_lower.py ieee57-sad
uv run --with python-flint==0.9.0 python verify_lower.py epri39-sad
uv run --with python-flint==0.9.0 python independent/verify.py
```

The upper replay downloads a digest-pinned Zenodo archive on first use, builds the authors' Rust checker and runs it on the named case. It also checks that the physically feasible voltage box admits real, unwrapped bus angles satisfying all branch limits. Each command accepts an existing archive via `--archive PATH`. Cargo and a suitable C++ linker are needed.

```sh
python replay_upper.py ieee57-sad
python replay_upper.py epri39-sad
```

## What changes the bound

For IEEE 57 SAD, the checker eliminates the 15 buses with identically zero net power injections. Strictly positive voltage magnitudes imply that their currents must also vanish. This makes their current-balance equations linear in the complex voltages and permits exact elimination of those coordinates.

The same technique at the ten zero-injection buses on EPRI 39 SAD gave a lower bound of only 148,310.142926643, below the rounding threshold of 148,335. The stronger certificate uses fixed-power buses as well. Write `v = |V|²`, `l = Vmin²`, `u = Vmax²`, and let `S` be the fixed net complex power injected into the network. Then `|(YV)i|² = |S|²/v`. The reciprocal is convex on the strictly positive interval. Its secant therefore gives the valid inequality

```text
|(YV)i|² + |S|² v / (l u) ≤ |S|² (l + u) / (l u).
```

This inequality constrains the squared **bus injection current**, which includes the effects of branches and bus shunts in the admittance matrix. The original apparent-power limits are applied independently at both ends of each branch. The proof also incorporates voltage and generator limits, tap ratios, line charging, angle limits and the objective on the file's 100 MVA base.

The lower checker forms a Lagrangian from the stored multipliers, minimizes the generator terms over their individual limits, and bounds the voltage quadratic form after eliminating the zero-current buses. A rational factor and its exact row-sum residual bound the form from below. The angle tangent is enclosed by Arb and rounded outwards before entering the rational calculations. The feasible-point checker is independent of the solver that produced these multipliers.

## Prior results

Oustry's 2022 Table 2 reported global optimality to a numerical tolerance of 0.01% on both small-angle cases. The bus, generator, branch and generator-cost arrays for these SAD cases agree numerically between the 2022 study's v21.07 files and v23.07. Its logs already cross the same rounding thresholds numerically and report lower bounds of **148,340.03551483192** for EPRI 39 and **38,662.67291815674** for IEEE 57. Its EPRI 39 numerical lower bound is higher than the rational bound here. The contribution here is a replayable lower certificate paired with an independently checked feasible upper endpoint for each case. [Oustry's study](https://doi.org/10.5802/ojmo.17) · [EPRI 39 numerical log](https://github.com/aoustry/SDP-MILP4OPF/blob/3d3a2c1ca40f6ca15cc5c73d05fe4e47c2de1772/output_S/pglib_opf_case39_epri__sad_global_status.txt) · [IEEE 57 numerical log](https://github.com/aoustry/SDP-MILP4OPF/blob/3d3a2c1ca40f6ca15cc5c73d05fe4e47c2de1772/output_S/pglib_opf_case57_ieee__sad_global_status.txt)

Zero-injection strengthening is established in the power-systems literature. The unmodified network files come from the IEEE PES Task Force on Benchmarks for Validation of Emerging Power System Algorithms and are distributed under CC BY 4.0. The independent verifier's extracted feasible-box coordinates retain their original CC BY-NC 4.0 license. [Data attribution](ATTRIBUTION.md) · [Prior zero-injection formulation](https://www.ferc.gov/sites/default/files/2020-08/T-2A-3-Lavaei.pdf#page=106) · [PGLib release](https://github.com/power-grid-lib/pglib-opf/tree/v23.07) · [Catalogue discussion](https://github.com/power-grid-lib/pglib-opf/issues/49)

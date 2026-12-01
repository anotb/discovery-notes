# Independent complex-voltage lower bound

This verifier establishes **36,242.407780720989 dollars per hour** as a global lower bound for the fixed PGLib v23.07 IEEE-57 Active Power Increase instance. The externally certified feasible upper endpoint is below **36,242.473530496**. Together these enclose the optimum in an interval narrower than **$0.065750 per hour**, proving its nearest whole dollar is **$36,242 per hour**. The interval crosses the rounding boundary for the nearest tenth of a dollar.

Run the following command from this directory. Once `python-flint` is installed, the check works offline. It uses the [pinned MATPOWER input](../pglib_opf_case57_ieee__api.m), [shared Lagrange multipliers](../lower-certificate.json), [42 rational diagonal coefficients](diagonal.json) and [external endpoint record](../endpoints.json).

```text
uv run --with python-flint python verify.py
```

The expected lower fraction is `36242407780720989/1000000000000`. The implementation reconstructs the complex Hermitian matrix from the network and multipliers. It neither calls the other lower-bound verifier nor uses its Cholesky factor. The Rust feasible-box and exact angle-lift checks for the upper bound can be replayed with the [separate external verifier](../replay_upper.py).

## Physical model

All 80 AC branch models have real tap ratios and zero phase shift. Fifteen taps differ from their nominal ratio. From-side admittances use the squared inverse tap on the diagonal and the inverse tap on the mutual term. The checker includes split line charging and the conductance and susceptance of every bus shunt. For the thermal bound at each end, a two-dimensional support vector multiplies the real and reactive power flow. The ceiling of its Euclidean length, at the multiplier's rational scale, is a valid upper bound on the magnitude factor. No assumption that a thermal constraint binds is required. The angle wedge uses the enclosed exact value of tan(30°) under the specified ±30° phase-angle limits.

The 15 eliminated buses are 4, 7, 11, 21, 22, 24, 26, 34, 36, 37, 39, 40, 45, 46 and 48. Each has zero demand and zero generation. The strict voltage lower bound is 0.94 per unit; hence zero complex power injection forces zero current. This gives the linear equations used to eliminate their voltages. The admittance matrix in this step includes the bus shunts. The other 42 complex bus voltages form the reduced variables.

## Lower-bound argument

The sign of every inequality multiplier is nonnegative. The free nodal balance multipliers add terms vanishing on physical feasible points. Minimizing the resulting affine cost over each generator's native active and reactive power boxes gives an exact rational constant C. Adding the remaining voltage quadratic yields a Lagrangian value bounded above by the feasible operating cost.

Write H for the reduced Hermitian quadratic in dollars per hour and d for the supplied diagonal. The checker builds the reduction at 512-bit precision with rigorously outward-rounded complex balls and proves **H − diag(d) is positive definite** by interval Hermitian LDL elimination. Every pivot enclosure must be strictly positive. It follows that a valid lower bound on the voltage term is the sum of `min(dᵢ Vminᵢ², dᵢ Vmaxᵢ²)` over the retained buses. This quantity and C are rational and their sum is reported exactly. The choice of d used numerical optimization, while its replay and the bound use certified inequalities.

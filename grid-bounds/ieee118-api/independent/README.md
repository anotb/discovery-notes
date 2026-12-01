# Independent interval check for the IEEE 118-bus API case

The minimum generation cost for this PGLib v23.07 benchmark is between **$245,867.270584 and $249,615.004913 per hour**, with both endpoints rounded outwards. The remaining width is $3,747.734329/h, or 1.5014% of the upper endpoint. The October 22, 2026 catalogue interval was $223,863.825761754… to $249,615.004919326… per hour. The new bounds remove 85.45% of that interval. [Machine-readable interval check](report.json) · [Daugherty, Ward and Ryan’s catalogue](https://doi.org/10.5281/zenodo.23592205)

The replay reads the official 118-bus active-power-increase case with 54 generators and 186 in-service branches. It reconstructs the complex bus admittance matrix, including shunts, transformer taps and line charging. It uses outward-rounded, 384-bit Arb arithmetic. It needs neither an optimizer nor the lower-bound producer’s real Cholesky factor. [Frozen case](../pglib_opf_case118_ieee__api.m) · [Official PGLib v23.07 source](https://github.com/power-grid-lib/pglib-opf/blob/v23.07/api/pglib_opf_case118_ieee__api.m)

## Lower endpoint

The proof shares the multiplier values with the accompanying lower certificate. The verifier independently assembles a complex Hermitian voltage form and minimizes each generator’s quadratic cost plus linear dual terms over its native MW and MVAr box.

* At a bus, with squared voltage $w$ and net injections $P,Q$ in per unit, the squared current equals $(P^2+Q^2)/w$. For each proposed affine envelope, the code computes the largest intercept needed at the eight corners of the injection and voltage box. Convexity of quadratic-over-linear on $w>0$ extends the inequality throughout the box. It checks 123 positively weighted variable-injection planes.
* At each branch terminal, $|I|^2\le(S_{\max}/\mathrm{baseMVA})^2/w$. The chord of $1/w$ over the voltage box bounds this from above. The code builds the branch current directly from the two complex terminal admittances and checks all 372 positive terminal-current multipliers.
* At a fixed, nonzero injection bus, $I_i/\overline{S_i}=1/\overline{V_i}$. This gives $V_i\overline{V_j}=|V_i|^2 I_i\overline{V_j}/\overline{S_i}$. Four scalar projections give interval bounds for the real part, imaginary part, and their sum and difference. The replay uses the actual $\sqrt{3}/2$ and $1/2$ extrema of the ±30° angle range to verify 2,112 weighted McCormick inequalities from these product identities.

Ten buses have zero current and strictly positive voltage magnitude. Eliminating their linear current equations leaves 108 complex voltages. A rational diagonal minorant extracts another $0.113269…/h$ from the voltage box. The replay proves the remaining Hermitian matrix positive definite by interval LDL factorization, with a strictly positive lower endpoint for every pivot. [Reduced multipliers](inputs/cross.json) · [Rational diagonal](inputs/cross-diagonal.json)

## Upper endpoint

The catalogue supplies a feasible-box center. We extracted its voltage center, radius and free-coordinate indices and discarded its stored inverse. The replay reconstructs the 163 fixed power-balance equations, calculates an interval bound for the Jacobian on the box, and proves a root exists by contraction. Its upper bound on the contraction factor is $1.55\times10^{-11}$. The corresponding root lies within $8.69\times10^{-16}$ per unit of the center in each free rectangular coordinate. At that root all 118 voltage limits, generator boxes, true branch-angle differences and both apparent-power limits on every branch hold. Re-evaluating the generation polynomial tightens the published upper endpoint slightly. [Feasible-box extract](inputs/center.json)

## Replay and attribution

From this directory, run `uv run check.py`. The script pins python-flint 0.9.0, verifies the source case’s SHA-256 and writes [report.json](report.json).

PGLib data are by the IEEE PES Task Force and are available under CC BY 4.0. The catalogue endpoints and `r`, `s`, `c` fields in the feasible-box extract are adapted from *Certified Optimality Intervals for the PGLib-OPF Benchmark Library*, v1.0.0, by Bryan W. Daugherty, Gregory Ward and Shawn Ryan, under CC BY-NC 4.0. The original witness SHA-256 is `9714dab88e79eb04788759a1fdbab3edc151f58d99740fa87716259f623964c7`. The AC lower multipliers and additional diagonal were generated in this project. [Catalogue and archive](https://doi.org/10.5281/zenodo.23592205) · [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/) · [PGLib](https://github.com/power-grid-lib/pglib-opf) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

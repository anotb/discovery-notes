# Independent trace of the 3/4 periodic field line

Using the CoilStellaration reference and the three frozen redesigns, we integrated the field line near the inner edge of the section at toroidal angle zero. Its four points on the field-period section are distinct. Four field periods take 1⅓ full toroidal turns in this three-period machine. Relative to the separately traced magnetic axis, the line winds once around the poloidal section during that time, giving a rotational transform of +3/4 for increasing toroidal angle with the geometric R–Z convention.

| Coil set | Greene residue of the four-field-period orbit |
| --- | ---: |
| Archived order 7 | −0.13257334 |
| Order 5 | −0.10716657 |
| Shorter order 5 | −0.03842671 |
| Shorter order 5 with five current adjustments | −0.00026130 |

The statistic is $(2-\operatorname{tr}M)/4$, where $M$ differentiates the four-period return in the cylindrical section coordinates $(R,Z)$. The residue stays negative in all four designs, so the periodic point is hyperbolic. At 2,048 panels per coil, its return error is below $1.5\times10^{-11}$ m and the determinant of $M$ differs from one by less than $5\times10^{-10}$. The quoted residues extrapolate from 1,024 and 2,048 polygon panels per filament. Using 512 and 1,024 instead changes each result by less than $7.1\times10^{-7}$. These are numerical convergence tests. Landreman, Medasani and Zhu discuss the use of individual periodic-orbit residues in stellarator optimization. [Paper](https://arxiv.org/abs/2106.14930)

The current adjustments preserve the Euclidean norm of the five independent currents to within $10^{-12}$ relative, and each changes by less than 1%. The search for the maximum absolute boundary-normal field ratio also favors the adjusted design: 0.7926% compared with 0.9434% for the reference. Area-weighted RMS is 0.2095% versus 0.2010%. These comparisons use a shifted 180-by-96 boundary mesh, followed by local refinement of all mesh maxima above 90% of the largest value.

One boundary trace shows why the local periodic-orbit metric and the shape of a magnetic surface need separate measurements. We launch on the positive R ray at 98% of the distance from the prescribed cross-section centroid to its boundary, at $R=0.985910447709$ m and $Z=0$. After checking 64 full toroidal turns, the largest sampled distance outside that surface is **0.789 mm with the original short-design currents and 11.261 mm after adjustment**. The lower-resolution field calculation gives 0.764 mm and 11.183 mm. This is one specified field line in a vacuum model. [Three-design comparison and the full seed ensemble](../)

## Calculation

The code rebuilds the thirty coils from the Fourier coefficients, including current reversals under stellarator symmetry. It evaluates the closed-form Biot–Savart field of each straight segment and differentiates it analytically in R and Z. The DOP853 integrator advances the field-line equations and the four entries of the variational matrix together. Symmetry-plane shooting locates the orbit, and the final comparison uses the full return. A circular loop checks the sign and field normalization. Centered finite differences check the analytic derivatives at three points. The seed calculation corrects the leading polygon error in the field before integration and samples the prescribed boundary at 192 toroidal slices per field period and 768 poloidal points per slice.

Install NumPy, SciPy and Numba. From this directory run:

```sh
python replay.py --quick
python replay.py --output replay.json
```

The quick run uses coarser polygon approximations. The full run rebuilds all orbit refinements, the two peak searches and the two 64-turn launch checks. [Recorded full run](receipt.json) · [Field and monodromy](check.py) · [Boundary peak](peak.py) · [64-turn trace](seed.py)

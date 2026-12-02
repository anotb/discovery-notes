# A smaller resonant-orbit residue can give larger field-line excursions

On one CoilStellaration case, changing five coil currents by at most **0.69%** reduced the magnitude of Greene's residue on a selected edge orbit by **99.3%**. The peak field normal to the target surface also fell, from 0.8454% to 0.7909% of the local field. Yet **15 of 64** vacuum field lines went at least 5 mm outside the prescribed surface within 64 toroidal turns. With the same coils and their original currents, **none of the 64** reached that distance. The RMS normal field increased. [Frozen coil geometries](../) · [Current adjustments](trim.json) · [Independent calculation](independent/)

![Upper edge of the magnetic section for the same launch with and without current trimming, alongside the number of field lines exceeding each distance from the target surface.](section-and-excursions.png)

All four fields use the boundary of CoilStellaration evaluation row 7 and thirty symmetry-related vacuum filaments. The fifth-order designs share the reference currents. The last row changes only the currents of the shorter design. The source benchmark evaluates coil geometry and boundary-field fit. This experiment follows lines of the calculated field. It makes no estimate of particle confinement, hot-plasma transport or production of fusion power. [Ewers and colleagues, benchmark and metrics](https://arxiv.org/abs/2611.12689) · [Coil data revision](https://huggingface.co/datasets/proxima-fusion/coilstellaration/tree/518e95068887fb4a539f01cd5a319b42c27f355b) · [Boundary revision](https://huggingface.co/datasets/proxima-fusion/constellaration/tree/3346beff09e2e57f2b568d49e08e899c82900367)

| Vacuum coil field | Peak normal field | Area-weighted RMS | Residue at the 3/4 orbit | Seeds ≥5 mm outside | Seeds ≥25 mm outside |
| --- | ---: | ---: | ---: | ---: | ---: |
| Archived order 7 | 0.9422% | 0.2010% | −0.132573 | 10 | 10 |
| Order 5, improved boundary fit | 0.8239% | 0.1708% | −0.107167 | 4 | 4 |
| Shorter order 5 | 0.8454% | 0.1996% | −0.038427 | 0 | 0 |
| Shorter order 5, trimmed currents | 0.7909% | 0.2095% | −0.000261 | 15 | 0 |

All 64 launches enter each row. The excursions show why the distance matters. At the target surface itself, 13 lines crossed on the short design and 22 on the trim. The farthest sampled point for the short design was 1.395 mm outside. On the trim it was 13.234 mm outside. Both remained below 25 mm, while the original reference had ten trajectories beyond 25 mm. The counts at 5 and 25 mm persisted at 256 turns. These are finite traces of specific field lines. An invariant magnetic surface need not coincide with the prescribed target. [All 64 launches and orbit diagnostics](results.json) · [Longer traces](long-horizon.json)

## The periodic orbit

A Poincaré map takes a starting point in an R–Z section and follows its field line through one field period. The coil set has three periods per full turn. The selected orbit passes through four distinct points before returning after four field periods. It winds once around the magnetic axis in that interval, giving rotational transform +3/4. The residue is $(2-\mathrm{tr}(D P^4))/4$, evaluated at the periodic point. Each of the four values remains negative, so this orbit stays hyperbolic. Its local instability weakens as the residue approaches zero. An orbit's residue describes its local return map. It does not establish the width of a surrounding island or the position of distant field lines. Hanson and Cary introduced this type of resonant-field adjustment; Geraldini, Landreman and Paul derived sensitivities for island width and residue. [Magnetic-surface optimization](https://doi.org/10.1063/1.864692) · [Adjoint sensitivity and island size](https://doi.org/10.1017/S0022377821000428)

The field is integrated in cylindrical coordinates, with toroidal angle as the independent variable: $dR/d\phi=R B_R/B_\phi$, $dZ/d\phi=R B_Z/B_\phi$. Stellarator symmetry locates the orbit by shooting from the outer midplane to a second midplane crossing two field periods later. The primary solver checks the four-period return and computes its linearization by centered differences. A second implementation uses closed-form fields for straight current segments, analytic field derivatives and an adaptive eighth-order integrator. Its winding and monodromy checks reproduce all four orbit classifications. The near-axis transforms in the reference, order-5, short and trimmed cases were approximately 0.6964, 0.6981, 0.7010 and 0.7029. [Independent orbit calculation](independent/)

## The launches and trim

Before following any field lines we fixed four radii (80%, 90%, 95% and 98% of the distance to the surface) on eight rays from the area centroid of the target section at toroidal angle zero, plus eight interleaved rays as a second grid. The same physical starting coordinates were used for every coil set. At each integration step we computed the signed Euclidean distance to the target polygon at that toroidal angle. The fine calculation used 256 quadrature points per filament, 128 RK4 steps per field period and 384 poloidal boundary samples per section. Halving both the filament and toroidal resolutions gave the same 5 mm and 25 mm counts. The independently implemented tracer found maximum excursions of 0.789 mm and 11.261 mm for the short and trimmed coils on the positive-R ray at the outermost launch radius.

We then treated the shorter design as a separate current-control experiment. Two iterations of a linear program adjusted five currents to reduce the peak normalized normal field while targeting a small negative residue. The relative trim was bounded at 1% per current. A common rescaling restored the original sum of squared currents. Training used coarser field and orbit grids and excluded the 64 field-line excursions from its objective. The final peak and RMS values in the table use the same 260 × 180 boundary mesh as the original comparison. [Training code](design_trim.py) · [Five frozen current changes](trim.json)

## Replay

Use Python with NumPy, SciPy and Numba. From this directory:

```sh
python -m pip install -r ../requirements.txt
python verify.py --check
python verify.py --nodes 256 --steps 128 --output fine.json
python verify.py --turns 256 --output longer.json
python independent/replay.py --quick
```

The fine run writes the individual distances as well as the threshold counts. Distances beyond 25 mm are capped in its output. To reproduce the current search, run `python design_trim.py`. To redraw the figure, install Matplotlib and run `python plot.py`.

Rahil Banthia

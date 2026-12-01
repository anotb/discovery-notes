# The frozen Bayer sorter at 8° incidence

With equal illumination from +x and −x at 8° from the surface normal, the frozen wider-band design collects **42.465%** of incident light for its weakest color, compared with **42.088%** for the 100 nm parent. The gain is **0.377 percentage points**. Red sets the minimum for both. The same two designs score 51.420% and 51.050% at normal incidence. This calculation samples two incident directions at one tilt. An aperture average would require an angular distribution.

| Incident rays | Parent weakest color | Candidate weakest color | Gain, percentage points |
|---|---:|---:|---:|
| Normal | 51.050% (red) | 51.420% (red) | +0.370 |
| 8°, +x | 41.182% (green) | 42.312% (blue) | +1.131 |
| 8°, −x | 39.880% (red) | 41.437% (red) | +1.557 |
| 8°, equal +x and −x | 42.088% (red) | 42.465% (red) | +0.377 |

For the primary two-direction comparison, the parent collects 43.060%, 43.834% and 42.088% in blue, green and red. The candidate collects 43.189%, 44.085% and 42.465%. The score averages the two directions **within each color before taking the minimum**. The identity of the weakest color changes with direction.

## What was calculated

The two masks are M. F. Schubert's archived 100 nm parent and the previously frozen +6,+6 grid-cell translation with a 2.2515 µm detector depth. The test uses the original six wavelengths (433, 467, 533, 567, 633 and 667 nm), two independent incident polarizations of equal weight, and 1,000 requested Fourier terms, giving 997 retained reciprocal lattice vectors. It separately evaluates each parameter file, wavelength and direction with the original INVRS Gym `component.response` in CPU double precision. Both the independent aggregation and the original benchmark scorer give the table above. [Parent parameters](../../parent.json) · [Candidate parameters](../candidate.json) · [Frozen test protocol](protocol.json) · [INVRS Gym scoring code](https://github.com/invrs-io/gym/blob/e4f4f9c9ce9de287fbe54618c8e6cce7681bc87e/src/invrs_gym/challenges/bayer/challenge.py)

The incident wavevector lies in the ambient medium, at polar angle 8π/180 radians and azimuth 0 or π. Its normalized in-plane components are (+0.1391731, 0) and (−0.1391731, 0) up to rounding. Both 200 × 200 masks are invariant under x/y reflection. That reflection preserves the blue and red detector regions and interchanges the two green regions, whose powers are summed. For this square isotropic model and unpolarized score, the corresponding ±y rays are symmetry-equivalent to ±x. Only the two x directions were explicitly solved. [Optical model and detector masks](https://github.com/invrs-io/gym/blob/e4f4f9c9ce9de287fbe54618c8e6cce7681bc87e/src/invrs_gym/challenges/bayer/component.py)

## Power balance and controls

All 36 direct solves completed. The zero-angle candidate score reproduces its earlier direct result to the shown precision. The parent is within 3.5 × 10⁻⁹ of its previously recorded score, expressed as a fraction.

For each of the 72 polarization results, the check sums transmission over the four detector quadrants and adds the solver's reflected power. The largest departure from unity is **0.511 percentage points off axis**, at +x, 633 nm, candidate, first polarization. Across the zero-angle controls it reaches **0.704 percentage points**. All runs pass the predeclared 1 percentage point closure threshold. Changing the registration of a periodic mask should preserve whole-cell power, and the largest matched parent–candidate discrepancy in total reflected or transmitted power was **0.00429 percentage points**. These checks diagnose whole-cell energy balance. They do not bound the numerical error in color routing, and this comparison uses one Fourier resolution. [All quadrant powers and per-polarization residuals](results.json)

## Replay

From this directory, check the saved results with the Python standard library.

```sh
python report.py
```

For a fresh run with the pinned solver versions, use the following commands. The default output is `replay.json`; rerunning with the same output path resumes completed rows. The original run used three logical CPUs and took 589 seconds. The default solver deadline is 35 minutes. On slower systems, the `--minutes` option changes the per-run deadline.

```sh
uv run --script run.py
python report.py replay.json
```

# Bayer router under a sampled circular pupil

For a ray tilted **8° at azimuth 45°**, the frozen wider-band router's weakest color falls from **44.9305% to 39.8161%**, a loss of **5.1144 percentage points**. Across a nine-node circular-pupil model, its weakest color rises from **43.0838% to 43.7311%**, a gain of **0.6473 points**. Red limits both pupil scores. These are numerical estimates at a single Fourier cutoff of 997 retained modes. [Parent design](../../parent.json) · [Candidate design](../candidate.json)

| Pupil or angle sample | Parent weakest color | Candidate weakest color | Gain, percentage points |
| --- | ---: | ---: | ---: |
| Normal incidence | 51.050% | 51.420% | +0.370 |
| 8°, four cardinal directions | 42.088% | 42.465% | +0.377 |
| 8°, four diagonal directions | 38.769% | 39.872% | +1.103 |
| 8°, eight directions | 40.429% | 41.168% | +0.740 |
| Nine-node pupil quadrature | 43.084% | 43.731% | +0.647 |

| Pupil color | Parent | Candidate | Change, percentage points |
| --- | ---: | ---: | ---: |
| Blue | 46.3762% | 46.6709% | +0.2947 |
| Green | 46.7492% | 46.4745% | −0.2747 |
| Red | 43.0838% | 43.7311% | +0.6473 |

## Which pupil

The assumed illumination is an incoherent mixture of plane waves, uniformly weighted per unit area in an air-side circular sine pupil. Its NA is 0.17045154, and its outer polar angle is 9.81407°. The aperture was chosen to reuse the independently tested 8° cardinal rays. Set $u=(\sin\theta/\mathrm{NA})^2$. Uniform disk area gives a uniform measure in $u$ and azimuth. The two radial Gauss–Radau nodes are $u=0,2/3$, with weights 1/4 and 3/4. Their moments for $1,u,u^2$ are exactly $1,1/2,1/3$. On the nonzero ring, eight equally weighted directions are separated by 45°. The color averages precede the minimum.

The physical tangential magnetic fields in the solver's uniform incident medium are its two source-amplitude coordinates. For a tilted diagonal ray, a unit $p$-polarized magnetic field has tangential components $(\cos\theta\cos\phi,\cos\theta\sin\phi)$ and a unit $s$-polarized field has components $(-\sin\phi,\cos\phi)$. The code combines the two original amplitude columns into these polarizations before the original solver normalizes each by its incident power. It then averages their powers. This avoids treating two Cartesian tangential fields as orthogonal three-dimensional polarizations on a diagonal ray. At normal incidence and along the principal axes the two conventions give the same unpolarized powers.

Transposing the mask exchanges x and y exactly. This maps the four cardinal directions to two equivalence classes, and the four diagonals to three. Both 200 × 200 masks and the blue, red and summed-green detector regions have the required reflection symmetry. The original 433, 467, 533, 567, 633 and 667 nm wavelengths and 997 retained modes (1,000 requested) were used without refitting.

## Directional losses

At 8° and azimuth 45°, weakest-color efficiency falls from 44.9305% to 39.8161%. The limiting color changes from green to blue. The opposite diagonal at 225° gains 5.753 percentage points. At the actual rim and 667 nm, the separate secondary check finds a red-quadrant gain of 0.694 points averaged over ±x. Positive x loses 0.781 points and negative x gains 2.169 points. Those rim points have zero weight in the primary rule.

## Controls and limits

Two independent 533 nm solves reproduce the prior normal and positive-x quadrant and reflection results to within $9.5\times10^{-14}$. The largest power closure residual among the 36 new diagonal solves is 0.4942 percentage points. The largest parent–candidate difference in whole-cell transmitted or reflected power is 0.0148 points. No row failed the predeclared 1 percentage point energy-balance test. Angular quadrature and Fourier truncation errors in individual colors are unbounded by these checks. A different pupil illumination, coherent focusing or off-center chief ray can change the result.

## Replay

The two protocols were recorded before their respective solves. From this directory, replay the aggregation, per-polarization conservation checks, directional scores, and separate rim comparison using only the Python standard library.

```sh
python analyze.py
```

To repeat the scattering calculations, use the pinned solver script below. It checks the hashes of the source parameters, the archived cardinal responses and the upstream solver function before rotating the incident basis. The primary run took 610 seconds and the rim diagnostic 66 seconds using four logical CPUs. Each run checkpoints completed pairs; rerunning with the same output path resumes them.

```sh
uv run --script run.py
uv run --script run.py --rim
python analyze.py --primary replay.json --rim replay-rim.json
```

[Primary protocol](protocol.json) · [Rim protocol](rim-protocol.json) · [Primary per-polarization outputs](results.json) · [Rim outputs](rim.json) · [Reused cardinal and normal data](../incidence/results.json) · [Original upstream optical model](https://github.com/invrs-io/gym/blob/e4f4f9c9ce9de287fbe54618c8e6cce7681bc87e/src/invrs_gym/challenges/bayer/component.py)

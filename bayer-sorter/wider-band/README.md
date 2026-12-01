# A color router selected across three wavelength panels

Moving M. F. Schubert's periodic mask by **60 nm on each axis** and moving the detector plane in silica from **2269.47 nm to 2251.50 nm** improved worst-color collection on all three panels used for selection. The silicon-nitride layer remains 400 nm thick, and the geometry checker measures 100 nm minimum feature width and gap. [Source design](https://github.com/invrs-io/leaderboard/blob/ed27c5c872940658e637ef37b6554e01785bd04c/challenges/bayer_sorter/solutions/240806_mfschubert_a7eed3ea8cbe7e49b1404d4a240cfaa4fbbf8c8f4ceeb905f1b77c7b806d1f47.json)

| Wavelengths per color in nm | Schubert parent | This design | Gain in percentage points |
|---|---:|---:|---:|
| 433/467, 533/567, 633/667 | 51.0496% | 51.4198% | +0.3702 |
| 450, 550, 650 | 49.7452% | 50.0484% | +0.3032 |
| 425/475, 525/575, 625/675 | 51.4199% | 51.7273% | +0.3074 |

The [first registration experiment](../README.md) favored the nominal and middle wavelengths. Its independent outer-panel score fell by 0.6554 percentage points at a finer discretization. For this follow-up we evaluated all 200 diagonal pixel translations and sampled the allowed spacer range, then refined the promising depths to 0.25 nm spacing. We selected the registration with the highest minimum gain across the three panels relative to the parent. The 15 wavelengths therefore belong to the selection set. Performance between sampled wavelengths and under fabrication errors requires independent testing. [Frozen search result](selection.json)

We froze the candidate and ran the full INVRS Maxwell solver directly on its translated mask at every selected wavelength. The table uses those calculations with 1,000 requested Fourier terms, two polarizations and the original aggregation metric. Distinct colors can set the limiting score on different panels. [Direct results](direct.json) · [Parameter file](candidate.json)

After the design was frozen, an independent check used six previously unused wavelengths: 438/462 nm for blue, 538/562 nm for green and 638/662 nm for red. The minimum rose from **50.420889% to 50.893132%**; red was limiting in both layouts. The directly computed transmission remained below 100% for every input. The largest absolute residual in reflected plus transmitted power was 0.5041 percentage points on a green sample, and at most 0.0729 points on the limiting red samples. [Predeclared panel and replay](validation/)

The same design was tested at **8° incidence** along the positive and negative x directions. Averaging the directions before scoring the weakest color gives **42.0881% for the parent and 42.4647% for this design**, a gain of 0.377 percentage points. Both results are lower than at normal incidence. This tests two specified incoming directions. [Off-axis simulations and assumptions](incidence/)

At an azimuth of 45° and the same 8° tilt, the weakest color falls from **44.9305% to 39.8161%**. Averaging over a nine-point circular pupil at one Fourier resolution gives **43.0838% to 43.7311%**. The changes with direction matter for any proposed lens. [Sampled pupil, angular losses and replay](pupil/)

Run the following command from this directory.

```sh
uv run --script check.py
```

`--panel nominal`, `--panel midpoints` or `--panel outer` scores an individual panel. `--geometry-only` checks both parameter-file hashes, binary and diagonal structure, periodic feature dimensions, translation and detector depths. The checker loads the published parent and the original evaluator from the directory above.

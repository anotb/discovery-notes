# A 100 nm Bayer color router with higher simulated collection efficiency

A 50 nm lateral shift of an existing silicon-nitride mask in each direction, combined with moving the detector plane 70.5 nm deeper into the existing silica substrate, raises the worst-color efficiency from **51.0496% to 52.4436%** on the six-wavelength INVRS benchmark. Both designs have 100 nm minimum features and 100 nm minimum gaps. The improvement is **1.394 percentage points** against the best published design with both dimensions at least 100 nm in the final INVRS archive. This comparison concerns normal-incidence simulated power at the detector plane. A physical device would require fabrication and further testing. [Archived scores](https://github.com/invrs-io/leaderboard/blob/ed27c5c872940658e637ef37b6554e01785bd04c/challenges/bayer_sorter/leaderboard.txt) · [Related fabricated camera architecture, Zou et al.](https://doi.org/10.1038/s41467-022-31019-7)

![Overlay of the 100 nm masks and simulated subpixel efficiencies](color-router.png)

The gain depends on which wavelengths the sensor has to collect. At higher Fourier resolution the six official wavelengths still improve from **51.1305% to 52.3624%**. On a separate green pair, **525 and 575 nm**, collection falls from **51.3178% to 50.6624%**. The independently simulated candidate at 675 nm also failed a passive-flux check at this resolution. We exclude that red reading from physical conclusions. [Independent convergence and wavelength checks](independent/)

A second registration trades some benchmark score for more consistent performance across wavelengths. Its six-wavelength archive gain is **0.370 percentage points**. After its coordinates were frozen, a separate six-wavelength test raised the worst-color efficiency from **50.421% to 50.893%**, a **0.472-point** gain. Both figures describe simulated light collection at normal incidence. [Second design and blind test](wider-band/)

| Quantity | Schubert parent | Translated design |
|---|---:|---:|
| Simulated blue efficiency | 57.0172% | 56.9100% |
| Simulated green efficiency | 53.3118% | 52.4436% |
| Simulated red efficiency | 51.0496% | 52.4698% |
| Worst-color efficiency | **51.0496%** | **52.4436%** |
| Worst-color efficiency at three held-out wavelengths | 49.7452% | 51.3872% |
| Minimum solid width / gap | 100 / 100 nm | 100 / 100 nm |
| Silicon nitride thickness | 400 nm | 400 nm |
| Detector depth in silica | 2269.47 nm | 2340 nm |

The change directs more red light into the red pixel, at a smaller cost to green and blue collection. The underlying 200 × 200 binary shape comes from M. F. Schubert's August 2024 entry. On the periodic 10 nm grid the new mask equals `numpy.roll(parent_mask, (5, 5), axis=(0, 1))`. The diagonal mirror symmetry survives the shift. [Parent design](https://github.com/invrs-io/leaderboard/blob/ed27c5c872940658e637ef37b6554e01785bd04c/challenges/bayer_sorter/solutions/240806_mfschubert_a7eed3ea8cbe7e49b1404d4a240cfaa4fbbf8c8f4ceeb905f1b77c7b806d1f47.json) · [Optical benchmark and stack](https://invrs-io.github.io/leaderboard/notebooks/challenges/bayer_sorter.html)

The direct rerun at 450, 550 and 650 nm also improved the minimum. Red at 650 nm remained the limiting channel in this separate comparison. [Machine-readable benchmark and holdout results](measured.json)

## Reproduce

```sh
uv run --script verify.py --check-reference --output my-scores.json
```

The script checks the two SHA-256 hashes, binary patterns, diagonal symmetry, both dimensional bounds and both minimum feature sizes. It then runs the unmodified INVRS Fourier modal response on CPU with 64-bit precision and the archive's requested 1,000 Fourier terms. The six benchmark wavelengths are 433, 467, 533, 567, 633 and 667 nm. Solving one wavelength at a time reduces peak memory. The script uses the original INVRS metric to aggregate their transmission for both incident polarizations. It also scores three additional wavelengths, 450, 550 and 650 nm, that were excluded from selection. [Archive scorer settings](https://github.com/invrs-io/leaderboard/blob/ed27c5c872940658e637ef37b6554e01785bd04c/src/invrs_leaderboard/utils.py)

## Search and scope

We computed the parent mask's fields at the entrance to the allowed detector-depth range. Angular-spectrum propagation through the homogeneous silica substrate supplied the fields at successive depths. Circular sums over the four pixel quadrants scored each lateral registration without repeating the material eigensolve. The search used 10 nm grid steps for translation and detector depth. We retained equal x and y shifts to preserve diagonal symmetry, froze the parameters, and rescored the translated mask by solving the full Maxwell model directly. The direct solve supplies the table above. The parent JSON and associated license accompany the candidate.

The original leaderboard repository is archived. The comparison covers its 100 nm feature class. Off-axis collection, broad illumination spectra, sidewall shape, fabrication yield and measured sensor performance remain open.

A separate placement study compared the two frozen designs under matched lateral and depth errors. With lateral errors up to 20 nm per axis and depth errors up to 50 nm, the worst of 75 sampled scores rose from **49.42% to 51.17%**. The candidate won 51 of the 75 paired comparisons. [Placement sensitivity and replay](registration/) · [Figure source](plot.py)

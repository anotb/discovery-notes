# Independent wavelength check for the balanced design

On six wavelengths excluded from selection, the worst-color score rose from **50.4209% to 50.8931%**, a gain of **0.4722 percentage points**. Red determined the score in both designs.

| Design | Blue | Green | Red | Worst color |
|---|---:|---:|---:|---:|
| Schubert parent | 57.0741% | 53.4363% | 50.4209% | 50.4209% |
| Balanced registration | 57.0756% | 53.6664% | 50.8931% | 50.8931% |

Every computed total transmission lay below one. Over all 24 design–wavelength–polarization combinations, the largest absolute departure of reflected plus transmitted power from unity was 0.5041 percentage points at 538 nm. In the red band it was 0.0729 percentage points. As a sensitivity check, dividing each sample's red-pixel power by its own reflected-plus-transmitted total gives a gain of 0.4714 percentage points. These checks characterize the numerical calculation. The score itself uses the original unadjusted detector fluxes.

We froze the six wavelengths and the two input hashes before running either design. The chosen wavelengths are 438 and 462 nm for blue, 538 and 562 nm for green, and 638 and 662 nm for red. The parent is M. F. Schubert's 100 nm design. The candidate translates the periodic mask six grid cells in each direction and places the detector plane 2.2515 µm into the silica. The two masks meet the same 100 nm minimum width and gap. [Published parent](https://github.com/invrs-io/leaderboard/blob/ed27c5c872940658e637ef37b6554e01785bd04c/challenges/bayer_sorter/solutions/240806_mfschubert_a7eed3ea8cbe7e49b1404d4a240cfaa4fbbf8c8f4ceeb905f1b77c7b806d1f47.json)

The optimizer had already seen the six archive wavelengths, their three band centers and six wavelengths near their band edges. These six additional samples fall inside those intervals. They test interpolation within the color bands. The validation design, parent and protocol SHA-256 hashes are in the raw results. The locally recorded protocol has SHA-256 `9fafec6b9d4f57470add5e95537435733ef163f793acf6e908aa35d8e0b15de9`. [Frozen protocol](protocol.json)

The evaluator recomputes both designs separately at normal incidence using the unmodified INVRS Fourier modal response. It records four detector quadrants, both incident polarizations and total reflected power at each wavelength. Each band score averages its two wavelengths and both polarizations before the scorer takes the lowest band. [Challenge scorer](https://github.com/invrs-io/gym/blob/210e4306e62b3f7564931a0b3a981f2b10d0c5d0/src/invrs_gym/challenges/bayer/challenge.py)

From this directory, run `python read_result.py` to check the saved scores with the Python standard library. To repeat the field solves, run

```sh
uv run --script validate.py --out replay.json
python read_result.py replay.json
```

The solver uses double precision and the archive's 1,000-term setting, which gives 997 reciprocal lattice vectors. This run took 227 seconds with four logical CPUs and 2.18 GB peak process memory on Windows. Scripts accept `--parent` and `--candidate` for alternative file locations. A first install of the dependencies can download the pinned materials database. The fixed-grid, normal-incidence test gives no quantitative manufacturing tolerance or continuous-spectrum guarantee. [Archive simulation parameters](https://github.com/invrs-io/leaderboard/blob/ed27c5c872940658e637ef37b6554e01785bd04c/src/invrs_leaderboard/utils.py)

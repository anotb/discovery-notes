# Independent numerical check of the 100 nm Bayer color router

The frozen derivative of M. F. Schubert's August 2024 mask gains **1.232 percentage points** on the six archive wavelengths at higher Fourier resolution. It loses **0.655 percentage points** on six predeclared wavelengths nearer the band edges. Both results measure the least efficient of the three color bands at normal incidence. [Archived scores](https://github.com/invrs-io/leaderboard/blob/ed27c5c872940658e637ef37b6554e01785bd04c/challenges/bayer_sorter/leaderboard.txt)

| Wavelengths, nm | Requested Fourier terms | Parent worst color | Candidate worst color | Gain, percentage points |
|---|---:|---:|---:|---:|
| 433, 467, 533, 567, 633, 667 | 1,000 | 51.0496% | 52.4436% | +1.3940 |
| 433, 467, 533, 567, 633, 667 | 1,400 | 51.1305% | 52.3624% | +1.2319 |
| 425, 475, 525, 575, 625, 675 | 1,400 | 51.3178% | 50.6624% | −0.6554 |

The wider pair in each band was fixed after the design was frozen. On that panel the limiting color is green in both masks. The parent collects 54.4883%, 51.3178% and 52.1812% in blue, green and red. The candidate collects 53.7580%, 50.6624% and 53.3797% after the 675 nm cross-check below. The candidate's green score alone sets a 50.6624% upper bound on its computed worst-color score. In a model-independent sense, these simulations establish neither absolute physical efficiency nor a bound on fabrication performance.

At 1,400 requested terms the circular truncation gives 1,405 reciprocal lattice vectors. At the six scoring wavelengths the parent collected 57.1578%, 53.2403% and 51.1305% in blue, green and red. The candidate collected 57.0691%, 52.3624% and 52.5561%. The simulations use the same 200 × 200 binary density, grid spacing, dispersion models, vertical stack, incidence and polarization averaging as the official challenge. The checker independently runs the full Fourier modal solver for every design and wavelength, then compares the official scorer against a direct calculation from the four detector quadrants. [Challenge source](https://github.com/invrs-io/gym/blob/210e4306e62b3f7564931a0b3a981f2b10d0c5d0/src/invrs_gym/challenges/bayer/challenge.py) · [Score settings](https://github.com/invrs-io/leaderboard/blob/ed27c5c872940658e637ef37b6554e01785bd04c/src/invrs_leaderboard/utils.py)

## Geometry and controls

- A periodic translation of the candidate by −5 grid positions along both axes restores all 40,000 entries of the parent mask. Both retain diagonal mirror symmetry, a 100 nm minimum width and a 100 nm minimum gap under periodic measurement. Both use 400.000006 nm of silicon nitride. The detector-plane depth in silica changes from 2,269.4695 to 2,340 nm, within the allowed range of 2,000–2,500 nm. The model's homogeneous substrate thickness stays at 3,000 nm. [Optical stack and fields](https://github.com/invrs-io/gym/blob/210e4306e62b3f7564931a0b3a981f2b10d0c5d0/src/invrs_gym/challenges/bayer/component.py)
- At fixed wavelength and polarization the total forward power over a complete cell is invariant under translating a periodic mask and moving the observation plane within a homogeneous, lossless substrate. The largest parent–candidate discrepancy in that total at the six scoring wavelengths is 0.00411 percentage points. This measures one numerical consistency condition. Two basis sizes do not give a rigorous error bound for the color scores.
- At 675 nm the raw 1,405-vector candidate solve returned 104.53% and 100.59% total transmission for the two polarizations. We retained the failing raw data. A repeat solve of the original mask at the new detector depth, followed by exact periodic translation of its full Poynting flux map by five grid cells along both axes, gives 56.3997% red efficiency with about 98% total transmission. A direct 1,201-vector solve of the candidate gives 56.3962% red efficiency, with the largest energy-balance discrepancy across both masks and polarizations of 0.017 percentage points. The 1,405-vector covariance result supplies the corrected red efficiency in this report. The green score uses the original 525 and 575 nm solves, where the largest total-transmission discrepancy between masks was 0.0042 percentage points.
- A separate uniform-film control compares the solver to the analytical Airy transmission of a vacuum–silicon nitride–silica stack. It also checks the complex field phase between two detector depths. At both polarizations, all six scoring wavelengths, a bare interface and a 600 nm nitride film, the largest absolute quadrant-power error was 3.1 × 10⁻¹⁶ and the largest relative propagation error was 3.7 × 10⁻¹⁵. Luke and Malitson data files have the same SHA-256 hashes as the refractiveindex2 package database at ddaffcc15c488a1e17846c239b28f04b63202097. [Nitride dispersion](https://doi.org/10.1364/OL.40.004823) · [Silica dispersion](https://doi.org/10.1364/JOSA.55.001205)

The published comparator is the best entry in the pinned INVRS archive with both dimensions at least 100 nm. The comparison covers these specific masks and the simulated stack. Fabrication, angular response and broadband performance under realistic illumination remain open.

## Replay

From this directory, with the two frozen designs in its parent directory, run

```sh
uv run --script paired_validation.py --out replay.json --seconds 1800
uv run --with-requirements requirements.txt python check_675.py --out replay675.json
python read_results.py replay.json --check675 replay675.json
```

Use `--inputs PATH` if the two designs are stored elsewhere. The first run took 525 seconds with four BLAS threads and about 4.0 GB peak working set on Windows. The 675 nm diagnostic took 52 more seconds. The 550-second default soft limit checkpoints partial results after each solve and can stop before all panels finish on slower machines. The output includes raw polarization-resolved quadrant transmissions, individual solve times, package versions, geometric checks and both file hashes. `python read_results.py` checks the saved raw results without installing optical software. The optional film control runs with `uv run --with-requirements requirements.txt python film_control.py`.

The archive audit enumerates all 13 entries, reads their stored heights, detector depths and binary masks, and ranks them by published score within each feature-and-gap floor. Five entries meet 100 nm. The highest reported score in that group is 51.0496%. To repeat the enumeration, clone the linked archive at commit `ed27c5c872940658e637ef37b6554e01785bd04c` and run `python audit_records.py --archive PATH_TO_CLONE`. The checked-in `archive-audit.json` includes each row and its canonical file checksum.

The parent parameter file and the translated derivative use the upstream MIT license and retain the upstream credit. [Parent design](https://github.com/invrs-io/leaderboard/blob/ed27c5c872940658e637ef37b6554e01785bd04c/challenges/bayer_sorter/solutions/240806_mfschubert_a7eed3ea8cbe7e49b1404d4a240cfaa4fbbf8c8f4ceeb905f1b77c7b806d1f47.json) · [Archive license](https://github.com/invrs-io/leaderboard/blob/ed27c5c872940658e637ef37b6554e01785bd04c/LICENSE)

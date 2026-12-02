# Where the extra charge appears at the string-breaking resonance

Cochran and colleagues observed that a charge becomes more likely at one vertex of their quantum lattice close to a predicted resonance. Their Fig. 5d hardware files also record all 17 links on every shot. We traced those links to ask whether a path still joined the two ends of the prepared string. At the stronger pair-creation coupling, the resonance enhanced the loss of connecting paths by **7.20 percentage points** (approximate 95% interval **5.34 to 9.05**). Almost the entire increase in the authors’ local charge signal occurred in snapshots with no connecting path. [Cochran et al., Fig. 5d](https://doi.org/10.1038/s41586-025-08999-9) · [Original shot data](https://doi.org/10.5281/zenodo.15008487)

![Field scan showing that local charge rises and connecting paths disappear near the resonance. The extra signal at the measured vertex divides into 11.16 percentage points in disconnected snapshots and 0.07 in connected snapshots.](path-resonance.png)

The left panel shows changes on raising the coupling λ from 0 to 0.50. The shaded fields, 1.8 and 2.2, bracket the predicted resonance at 2. The right panel splits the local charge response between snapshots with and without a path, after taking the central-field contrast defined below. Left-panel error bars span 1.96 standard errors. Right-panel bars use the blockwise intervals below.

## What the comparison measures

In units with J_E = J_M = 1, the experiment ran ten steps of duration 0.2. A path connects physical vertices 2 and 32 through any sequence of occupied gauge links. Vertex A1 is site 14. Its charge parity is odd when one or three of links 9, 13 and 19 are occupied. Each shot contributes once to the connection probability even if several paths join the endpoints. [Qubit geometry](../geometry/)

For each field h define the additional loss of connectivity as L(h) = P(path | h, λ=0) − P(path | h, λ=0.50). The reported 7.20 points are the mean of L(1.8) and L(2.2) minus the mean of L(1.0) and L(3.0). Fields 1.4 and 2.6 are shown for context. The same calculation with λ=0.25 gives **4.93 points [2.95, 6.90]**. The two comparisons share the zero-coupling reference. This particular center-versus-ends contrast, the path criterion, and the choice of primary coupling were fixed before scoring the 36 raw configurations. The six field values limit how precisely the peak can be located. [Analysis plan](protocol.md) · [All 36 cells](fields.csv)

| Field | Any route at λ = 0 | Any route at λ = 0.25 | Any route at λ = 0.50 |
| ---: | ---: | ---: | ---: |
| 1.0 | 48.55% | 37.95% | 23.94% |
| 1.4 | 44.59% | 32.81% | 18.91% |
| 1.8 | 45.91% | 29.98% | 15.63% |
| 2.2 | 46.35% | 30.18% | 14.92% |
| 2.6 | 48.12% | 31.71% | 19.53% |
| 3.0 | 50.28% | 38.63% | 27.56% |

For local charge the sign is reversed, comparing the increase over λ=0. At λ=0.50 its central-field enhancement is **11.23 points [9.35, 13.11]**. The joint event “charge at A1 and no route” accounts for **11.16 [9.47, 12.84]**. The complementary event “charge at A1 and a route” accounts for **0.07 [−0.86, 1.00]**. The two joint-event differences add exactly to the total. Each row is a terminal measurement on a separate run, so the data do not resolve the instant when a particular string breaks.

## Controls and uncertainty

The raw files contain **655,981,200** shots. The standard selection on all 18 Trotter ancillas keeps **195,210**, about 0.030%. Each field, preparation and coupling has 30 consecutive acquisition blocks of 607,390 raw shots. We divide by each block’s accepted count, then average the 30 frequencies. This convention reproduces **all 18** of the archived A1 probabilities to numerical precision. Decoding by a second physical-grid implementation reproduced every integer bin. The files provide shot order but no separate compilation or acquisition-time IDs.

The quoted Welch intervals propagate the variation of independent block means within each configuration and treat different acquisitions as independent. They describe sampling and compilation spread. Hardware calibration drift, readout errors, postselection bias and multiple comparisons across the secondary statistics are outside those intervals. Allowing arbitrary cross-condition correlation in the standard error and using a t multiplier with 29 degrees of freedom gives a sensitivity range of **1.92 to 12.47** points for the primary contrast.

- With **all raw shots**, the λ=0.50 contrast is **3.08 points** and the λ=0.25 contrast is **1.69 points**.
- The matched no-string preparations give **1.11 [0.06, 2.17]** and **0.58 [−0.43, 1.60]** points respectively among accepted shots. Subtracting this control gives **6.08 [3.95, 8.21]** and **4.35 [2.13, 6.56]** points for the comparison between preparations.
- The noiseless 17-link circuit using the published ReCirq gate ordering gives a **26.96-point** primary contrast. At λ=0 its prepared strings always have a connecting path, while the selected hardware data give 45–50% depending on field. The baseline subtraction helps separate field structure from this large discrepancy. The calibrated, noiseless response of the device remains uncertain. [Ideal output](ideal.json) · [ReCirq tutorial](https://quantumai.google/cirq/experiments/lattice_gauge/lattice_gauge)

## Reproduce

From this directory, Python 3.11 or newer can replay the block counts using only the standard library:

```sh
python verify.py --output all-results.json
```

For a full raw replay download Fig5.zip from the [original deposit](https://doi.org/10.5281/zenodo.15008487) and extract the four fig5d files named in the [source manifest](source.json). Then run:

```sh
uv run --with pandas --with numpy python rebuild.py /path/to/extracted/fig5d/files
uv run --with matplotlib python plot.py
uv run --with numpy --with scipy python ideal_scan.py
```

The raw replay verifies the source SHA-256 values before reading the four files. It labels connected components independently of the primary vectorized traversal and compares all 1,080 blocks, including both unfiltered and filtered counts. The 16 bins in each selection are indexed by four bits: any connecting route, all five original links occupied, charge at A1, and charge at A2. The [compact counts](counts.json.gz) and tabulated frequencies are adaptations of the Google Quantum AI measurements deposited by Tyler Cochran, under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

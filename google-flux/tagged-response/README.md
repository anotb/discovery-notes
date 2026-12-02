# Spatial response in Google’s lattice-gauge experiment

Cochran and colleagues marked one link of a quantum simulator with an auxiliary qubit, then measured the whole lattice. Their Fig. 4 reports how each tagged link correlates with itself later. The same shot records also contain the response at every *other* link. We reconstructed those spatial measurements from the 70 raw Fig. 4 files, compared them with two published ideal-circuit prescriptions, and tested one apparent register-order error against the authors’ figure data. [Paper and Methods](https://doi.org/10.1038/s41586-025-08999-9) · [Original data](https://doi.org/10.5281/zenodo.15008487)

Of **2,938,345,860 shots**, 7,338,033 passed the ancilla selection. On **6,400 held-out off-site measurements**, the ideal circuit described in the Methods predicts the inferred imaginary response with 0.05733 RMS error. The public ReCirq circuit gives 0.06946. The lower error survives dropping any one field or any one probe. Of the 30 field/probe runs at nonzero held-out field, 26 favor Methods and four favor ReCirq. At zero field the two off-site predictions agree to numerical precision.

| Held-out comparison | Methods circuit | ReCirq circuit |
| --- | ---: | ---: |
| RMS error, equal weight across cells | 0.05733 | 0.06946 |
| Correlation with measured response | 0.857 | 0.787 |
| RMS error after calibration on separate pilot runs | 0.02939 | 0.03758 |

Switching only the location of the field gates, while retaining the tutorial’s rotation splitting and initial angle, lowers the ReCirq error to **0.05788**. The placement of those gates accounts for most of the difference in this comparison.

**A spatial control.** During one ideal time step, the imaginary response is exactly zero between distinct links that share no plaquette. For the 472 such held-out pairs, the centered measured response has RMS 0.01343. For the 168 off-site pairs that share a plaquette it is 0.14872. The null follows because the only multi-link gates that add X or Y support to the time-evolved final Z in one step are X-type plaquettes touching that link. The commuting Z-type stars can add only Z on any new site. The commutator with the initial Z vanishes beyond those plaquettes. The finite measured value on that null set gives a direct view of noise and sampling error.

![Measured and simulated responses on the 17-link grid at four fixed times. The central cross marks the initial probe.](spatial-response.png)

The image uses the middle link at electric field 0.4 as one illustration. The numerical comparison includes four complete fields reserved for evaluation.

## What the auxiliary measures

Let A be Z on the initial tagged link, and B be Z on any final link. Write C = ⟨B(t) A⟩. In the first Hadamard basis, the measured auxiliary sign times the final Z sign estimates Re C. In the other basis the same product estimates Im C. In an ideal experiment Im C is the slope of ⟨B(t)⟩ when the initial state receives the small phase pulse exp(−i εA/2). This interpretation follows by differentiating at ε = 0. The chip measured the auxiliary circuit. The published experiment did not apply that additional pulse.

The source frames omit a basis label per shot. We divide each row into 30 equal consecutive blocks, and use the first 15 for the real estimate and the last 15 for the imaginary estimate. The assignments are inferred from controls. At time zero Re ⟨A A⟩ should equal one and Im ⟨A A⟩ should vanish. The shape and sign of the ensuing quadrature oscillations provide a second check. The hardware traces have residual differences from the authors’ plotted means even after the register correction.

We retained shots in which all 18 Trotter ancillas read zero. We calculated each mean separately within its block and then averaged block means. The Hadamard auxiliary is read in both states. Two sensitivity analyses use every shot and subtract the product of the auxiliary and link means within each block. In the ideal imaginary-basis circuit the auxiliary sign has zero mean. Noise, the extra Hadamard gates and postselection can affect these comparisons.

## Which circuit predicts the spatial pattern?

The Methods description uses a simultaneous single-link X/Z rotation before the plaquette and vertex gates. The public ReCirq implementation puts the plaquette and vertex gates first, followed by separate Z and X rotations. The tutorial also uses a different finite-grid size to estimate the initial WALA angle. We simulated both constructions on the full 17-link Hilbert space with no truncation. For every probe, the two state vectors at time t are U(t)|ψ⟩ and U(t)A|ψ⟩. Taking their overlap with B between them gives the complex predictions. The model variants cross all three choices so the order can be tested separately. [Earlier Fig. 5 circuit checks and exact conventions](../ideal/) · [Google ReCirq notebook](https://github.com/quantumlib/ReCirq/blob/e9f8b5aea594e4f32889696a7907bbde7bb6bf71/docs/lattice_gauge/lattice_gauge.ipynb)

The exploratory run used fields 0.1, 0.6 and 1.4 and the central top and bottom probes. We fixed the holdout as fields 0, 0.2, 0.4 and 0.8, all ten probes, all 16 other links, and all ten times. Every one of those 6,400 cells had equal comparison weight. The main scores use the unadjusted ideal amplitudes. A secondary score estimates one multiplicative attenuation per step and model on the six pilot sweeps only. Its held-out score describes prediction following a hardware calibration. Links measured in the same shot share noise, and these cell counts cannot be used as independent experimental replicates.

This empirical comparison is for the noisy Fig. 4 tagged circuits. The [earlier Fig. 5 comparison](../ideal/) tested which circuit reproduced the authors’ *noiseless* supplementary theory curves. Neither result identifies the microscopic device noise or rules out other circuit prescriptions.

## Does an initial link tag predict whether the entire string stays connected?

In the real-basis tagged circuit, auxiliary outcomes apply the initial projectors (I ± A)/2 to the system, as in Methods Eq. 8. A later graph search on the measured links can therefore determine whether the two endpoints are connected *conditional on that single initial tag*. At field 1.4 and t = 2.7, an occupied rather than empty Q19 tag changed that probability by about +1.3 percentage points. The exploratory 95% block interval spans approximately −0.1 to +2.8 points. Using all shots gives about +0.5 points. The other two pilot fields also gave intervals including zero at the endpoint. A link tag and a later snapshot cannot recover the first break time or uninterrupted trajectory of an individual string.

## Data and replay

- [Derived integer counts](counts.npz) store the sufficient statistics for all recorded runs and the alternative nominal Q23 counts. Dimensions are electric field, tagged probe, step, source block, shot selection (all, then accepted), tag outcome (zero, one) and observable. The last axis contains 17 link-occupation counts, the denominator, endpoints connected, original five-link path intact, and endpoints connected with the tagged edge deleted. The file also contains the reference real autocorrelations at the three fields in the authors’ plotted-data frame.
- [Predictions](ideal.npz) retain both quadratures of all eight model variants. Each key is `p` followed by three bits: larger tutorial grid for the initial angle, split single-link rotations, plaquette/vertex gates before the field. The axes are field, probe, step and final observable (17 links, then endpoint connectivity).
- [Manifest](source.json) records the ZIP member, byte ranges, CRC32, SHA-256 and readout slots. All 35 numbered registers stay in ascending order. See the [separate Q23 order assessment](../q23-register-order/) for the time-zero selection, held-out traces and independent check.

Run locally from this folder with Python 3.11 or newer. The compact check requires only NumPy and recomputes all scores from the counts. The model check also uses SciPy and the adjacent folder’s simulator.

```sh
uv run --with numpy python verify.py
uv run --with numpy --with scipy python simulate_response.py p000
uv run --with numpy --with scipy python simulate_response.py p111
```

To rebuild the integer counts from one raw member, use the command below. Omitting `--member` selects all 70 files. The raw replay skips pickle instructions and reads the literal packed int64 buffers directly. It verifies the independent archive CRC and the input SHA-256. Without `--download` it reads files previously downloaded to that directory.

```sh
uv run --with numpy python raw_replay.py raw --download --member fig4_raw_data_he_0.6_qubit_23.pkl
```

Tyler Cochran and colleagues collected the hardware shots and released them under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The derived counts and measurement figure use the same license. This reanalysis separates the two inferred measurement quadratures, reassigns the Q23 auxiliary slot, tabulates off-site correlations, and compares them with ideal-circuit simulations.

# Reading qubit 23 in Google’s gauge-theory archive

In four raw Fig. 4 files from Cochran and colleagues, the stored bit order puts the Hadamard auxiliary at slot 30. Moving that label to slot 25, with all 35 numbered sites in their original order, recovers the authors’ published qubit-23 autocorrelation with a root-mean-square difference of about 0.01 over nine held-out times. Slots are numbered from the least significant bit, starting at zero. [Nature paper, Fig. 4 and Methods](https://doi.org/10.1038/s41586-025-08999-9) · [Hardware dataset](https://doi.org/10.5281/zenodo.15008487)

| Electric field | RMS error with documented order | RMS error with slot 25 | Held-out data |
| --- | ---: | ---: | --- |
| 0.6 | 0.46449 | 0.01029 | Nine nonzero times |
| 1.4 | 0.54972 | 0.00794 | Nine nonzero times |

![At two held-out fields, interpreting the auxiliary at slot 25 follows the published autocorrelation trace, including its initial positive value. Using the stored label yields a negative initial value.](held-out-traces.png)

We found slot 25 using time zero at fields 0.4 and 0.8, before comparing either of the traces above. At time zero the probe should agree with itself in the real-part Hadamard experiment, and its imaginary autocorrelation should vanish. All 18 Trotter ancillas should usually read zero. We tried all 36 positions for the one auxiliary label. Slot 25 alone retained over 70% of shots in each half and gave a first-half autocorrelation above 0.75 and a second-half magnitude below 0.2. These thresholds summarize the separation. The same check on a normal Q19 file accepts its documented slot 20; the adjacent swap can also pass this particular control.

At field 0.6, slot 30 retains 367 of the first 6,000 zero-time shots and gives a negative self-correlation. Slot 25 retains 4,795, with self-correlation +0.931 when the 15 blocks have equal weight. The authors’ stored value is +0.928. A separate implementation using literal bit positions reproduced both nonzero-time error scores in the table.

The raw files omit a measurement-phase column. The first-half real and second-half imaginary interpretation is inferred from the zero-time checks, time dependence and the two circuits described in the paper. Residual differences from the published means remain. This test locates a discrepancy among the 36 possible single-label insertions. The cause could lie in acquisition, routing or export. The published curves agree closely with the alternative interpretation.

### Reproduce

Python’s standard library suffices to check the stored time-zero scan and recalculate the errors from the ten recorded correlation values at each field.

```sh
python verify.py
```

To rebuild one trace from the device shots, download two members of the original ZIP and run the independent raw-data reduction. Each downloaded member is checked against its ZIP CRC32, length and SHA-256. The data and derived counts are credited to Cochran et al. under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). This reanalysis tries alternative insertion slots and checks the reconstructed means against the authors’ figure data.

```sh
python get_sources.py raw fig4_results.pkl fig4_raw_data_he_0.6_qubit_23.pkl
uv run --with numpy --with pandas python slots.py raw/fig4_results.pkl raw/fig4_raw_data_he_0.6_qubit_23.pkl --output replay.json
```

[Measured counts and traces](slots.json) · [Source hashes and ZIP offsets](sources.json)

A separate reduction tested all seven qubit-23 fields and the 27 later-time points with published curves. Moving the auxiliary label to slot 25 gives RMS error 0.01045 across those points. Simply swapping bits 25 and 30 gives 0.24192. The local control does not identify every remaining physical label. [Independent register-order test](independent/)

# What the can thermocouples recorded

The most thermally robust schedule in our calculation did receive two short tests in Attia and colleagues’ study. Its two reorderings received five more. The authors measured can temperature only in the later validation batch, which contained none of those three protocols. The early-cycle estimates on those seven cells are predictions of lifetime. They are not measurements of peak temperature or end of life. [Four early-prediction logs](https://github.com/chueh-ermon/battery-fast-charging-optimization/tree/0068fd0136bcd65884f5cd94b2b967c1ba73a668/data/pred) · [Authors’ dataset notes](https://s3.amazonaws.com/publications.matr.io/1/api/v1/edp/projects/5d80e633f405260001c0b60a)

We could test a different pair on measured data. Two validation schedules used exactly the same currents for the same durations, with the 4.8C stage occurring either before or after two 5.2C stages. Their final 4.16C stage was identical. Starting at ambient temperature, the constant-resistance model predicts a peak at least as high when the **higher current comes later**. The sample means went the other way on both retained cycles we checked.

| First three stages | Cells | Mean measured rise, cycle 1 | Mean measured rise, cycle 10 |
| --- | ---: | ---: | ---: |
| 5.2C, 5.2C, 4.8C | 5 | 4.119 °C | 2.025 °C |
| 4.8C, 5.2C, 5.2C | 5 | 2.752 °C | 1.202 °C |

With only five cells per schedule, the individual readings overlap substantially. Of the 252 ways to assign the ten cells to two groups of five, **84** give a mean difference at least as large in absolute value on cycle 1, and **78** on cycle 10. The cycles reuse the same cells. These counts describe the sample's separation; exchangeability would be needed for a randomization-test interpretation. They do not establish that the model gets the population order wrong. A can-mounted thermocouple also measures a different quantity from the source-weighted temperature in the thermal-network theorem. [Thermal model and limits](../) · [Cell-by-cell measurements and raw-array hashes](cell-summaries.json)

## Why stage order matters in the model

For one cooling mode, write $\dot T=P-\lambda T$ in units where $P$ is proportional to current squared. Combine the two identical high stages into one block of duration $h$ and power $H$. Let the lower block have duration $s$ and power $L<H$. The delayed high block starts warmer than a high block at time zero. It therefore ends hotter in each mode. At the common end of the first three stages, delayed-high minus early-high temperature is

$$
(H-L)(1-e^{-\lambda h})(1-e^{-\lambda s})/\lambda .
$$

Before the common tail, a single mode under the early-high schedule stays below the larger of its temperatures at the ends of its high and low blocks. Both are bounded by that mode's delayed-high temperature at the end of its high block. During the common tail, the temperature difference simply decays. Adding modes with nonnegative weights preserves the peak ordering; a zero-decay mode can give equality. The argument assumes the same ambient start, thermal response and electrical resistance for the two schedules. Reversible heat, varying resistance and sensor placement can change the connection to a physical cell.

## The other seven protocols

Across all nine validation protocols, the integrated-heating score agreed with the order of the observed mean can-temperature rises on **19 of 36 pairs** in cycle 1, reversed 16 and tied one. The corresponding counts on cycle 10 were **24, 11 and 1**. On the same nine protocols this score had ordered 34 of 36 mean lifetimes correctly, with one reversal and one tie. Agreement with a lifetime ranking therefore gives weak evidence about what the thermocouple saw during the first charge. [Lifetime comparison](../validation.json)

We fixed the extraction rule before inspecting these temperature channels. The lifetime results on these same cells were already known to us. We selected the equal-integrated-heat comparison in advance; the analytical direction-of-order proof above was developed after seeing the temperature results. [Recorded protocol](protocol.md)

## Extraction and exclusions

We used all 45 cells from the authors’ January 24, 2019 validation archive. Their notes report that an inconsistent first cycle was removed. Our cycle numbers count the records that remain. For each selected record, charge onset is the first applied-current sample above **1.0 ampere**. The MATLAB files store current in C-rate, so we multiply by 1.1 Ah, and convert archived minutes to seconds. We subtract the thermocouple reading at onset from the largest sampled reading in the next 600 seconds. This is a sampled rise from the actual initial temperature, which can differ from chamber ambient. [Source processing code](https://github.com/chueh-ermon/BMS-autoanalysis/blob/c82ab7704211a6aee75bd926714b82d1f95e1a0e/cell_analysis.m)

The fixed rule required samples both at onset and in the last ten seconds of the window. Four cycle-1 records lacked a near-end sample, all in the 8C–6C–4.8C group. That group's cycle-1 mean uses only one cell. All 45 records qualified on cycle 10. A retained cycle-1 record for a different protocol had a 192-second interior gap. We kept it under the original rule. This matters when interpreting the all-protocol ranks. The ten cells in the order comparison all passed on both cycles. [Validation batch notes](https://s3.amazonaws.com/publications.matr.io/1/api/v1/edp/projects/5d80e633f405260001c0b60a/batches)

## Replay

Run `python replay.py` for the pair counts and label enumerations from the stored summaries. To re-extract all temperatures from the public MATLAB archive:

```sh
python -m pip install requests numpy h5py
python replay.py --from-archive
```

The optional raw replay uses HTTP ranges. Our full pass retrieved about 62 MB of the 2.60 GB archive. It checks SHA-256 hashes of all four numerical channels for each of the 90 selected records, recomputes every inclusion decision and verifies the retained measurements. Pass `--cache DIRECTORY` to keep the source blocks for another run. [Original validation archive](https://data.matr.io/1/api/v1/file/5dcef152110002c7215b2c90/download) · [Original experiments](https://doi.org/10.1038/s41586-020-1994-5)

Rahil Banthia

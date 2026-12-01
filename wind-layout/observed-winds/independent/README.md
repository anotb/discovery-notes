# Independent 120 m Borssele lidar replay

Under the Case 4 wake model, the nominal-AEP layout loses to DEBO on the full Lot 1 record and wins on the full Lot 2 record. **On timestamps available at both sites, its modeled gain is positive at both.** Lot 1’s change of sign shows why the full-record comparison cannot isolate a site effect. The all-bearing layout has a small positive mean at both sites under both time selections. [Data and primary analysis](../README.md)

| Site and selection | Usable ten-minute slots | Nominal gain, MWh per 8,760 sample-hours | All-bearing gain, same units |
|---|---:|---:|---:|
| Lot 1, full available record | 74,878 | −3,603.551 | +29.343 |
| Lot 2, full available record | 18,605 | +1,955.466 | +26.352 |
| Lot 1, shared UTC timestamps | 18,093 | +486.486 | +39.799 |
| Lot 2, shared UTC timestamps | 18,093 | +1,844.701 | +25.754 |

The annualized column multiplies mean modeled power on usable observations by 8,760 hours. Summing only the sampled ten-minute intervals gives **−5,133.689/+41.803 MWh** for the two Lot 1 layouts and **+692.189/+9.328 MWh** for Lot 2. Missing times contribute neither energy nor exposure. The paired speed and direction are measured, while all three layout power outputs are simulated.

## Which records counted

The audit verifies the source hashes for 18 Lot 1 and five Lot 2 processed Fugro files. It pairs the horizontal wind speed and bearing from the same 120 m row and parses each timestamp as UTC. Every retained timestamp lies on a ten-minute boundary. The wind-statistics exports have no separate per-row quality flag. The numeric-pair screen accepts finite speed in [0,100) m/s and direction in [0,360] degrees. Actual usable Lot 1 speeds range from 0.645 to 30.586 m/s; the replay applies turbine cut-in, rated and cut-out wind speeds after wake losses.

| Coverage | Lot 1 | Lot 2 |
|---|---:|---:|
| Raw rows | 77,487 | 21,000 |
| Distinct reported UTC times | 77,382 | 20,996 |
| Reported times lacking a usable numeric pair | 2,410 | 2,391 |
| Conflicting numeric pairs excluded | 94 | 0 |
| Ten-minute slots absent between first and last report | 12,868 | 0 |
| Usable fraction of first-to-last span | 82.97% | 88.61% |

All 94 Lot 1 conflicts come from overlap between V3_3 and the explicitly recalculated September–October 2015 file. Preferring the recalculation gives −3,612.533/+29.359 MWh per 8,760 sample-hours. Preferring the earlier values gives −3,597.945/+29.369. The primary rule drops conflicting times. The matched subset spans 12 February through 22 June 2016. [Checked file hashes, counts, revision checks and native power comparisons](results.json)

Fugro’s campaign report states that 0°/360° denotes wind **from** north. We use the reported bearing directly in the benchmark’s meteorological convention. In the Lot 2 validation report, Fugro also identifies possible lee effects from existing wind farms to the southwest. Preconstruction of Borssele therefore does not imply undisturbed inflow. [Campaign monitoring and validation report, §§4.2.3 and validation §3](https://offshorewind.rvo.nl/file/download/4e5eb9e5-7460-4fc2-8b99-23783cd6a2ef/147257070720160830_ecn_fugro_period%205_june_july%202016_%20metocean%20measurement_location%20belgian%20windfarms_ws156_data%20and%20validation-f.pdf)

## Replay

The independent implementation uses each recorded bearing and speed without binning. At 21 actual observations per site, chosen across time, speed and angular-layout power differences, the original scalar calculator reproduced each of the three modeled powers within $5.7\times10^{-13}$ MW. The coordinate hashes for the nominal and all-bearing layouts begin with `2e32180d` and `6ee01842`. [Nominal coordinates](../inputs/nominal.json) · [All-bearing coordinates](../inputs/all_bearing.json) · [Archive manifest](../rvo_manifest.json)

From this directory, the verifier uses the CSVs extracted by the parent directory’s acquisition script. It checks the coordinates, source members and original calculator before comparing outputs.

```sh
git clone https://github.com/jaredthomas68/thomas2022-8-opt-algs-wflop.git case4-reference
git -C case4-reference checkout 5e06b812a9855cd4ee5ea536b49a0463157e6733
uv run --script audit.py --archive case4-reference --rvo ../rvo
```

# A Borssele check using measured 120 m winds

We held three 81-turbine layouts and the Case 4 power model fixed, and replaced the benchmark wind distribution with simultaneous observations of wind speed and direction. The two Dutch floating lidar buoys measured winds at 120 m during site development, within 1 m of the model's 119 m hub height. The data are atmospheric measurements. All power and energy values below are model outputs. [RVO campaign and data](https://offshorewind.rvo.nl/studiesborssele) · [IEA model and reference layouts](https://doi.org/10.5281/zenodo.7125349)

| Borssele measurements | Valid 10-minute samples | DEBO MWh per 8,760 h | Nominal layout gain | All-bearing layout gain |
| --- | ---: | ---: | ---: | ---: |
| Lot 1, June 2015 to February 2017 | 74,878 | 2,818,677 | −3,603.55 | +29.34 |
| Lot 2, February to June 2016 | 18,605 | 2,338,810 | +1,955.47 | +26.35 |
| Lot 1, timestamps valid at both sites | 18,093 | | +486.49 | +39.80 |
| Lot 2, same timestamps | 18,093 | | +1,844.70 | +25.75 |

The all-bearing layout had a positive mean gain in each calendar month with valid measurements, 20 at Lot 1 and five at Lot 2. The nominal layout earned about +1,851 MWh/year under the benchmark distribution. Its change of sign between the full campaigns depends partly on their different sampling periods. It wins at both sites on matched timestamps. The all-bearing gain at Lot 1 is about 0.0010% of DEBO. Measurement and wake-model uncertainties can readily matter at this scale. No farm production, economic benefit, or field validation of the wake model was measured.

Lot 1 lay at 51°42.41388′ N, 3°2.07708′ E near the zone center. Lot 2 lay at 51°38.778′ N, 2°57.0846′ E near the Belgian wind farms. At Lot 1, 77,382 unique reported timestamps fell within a span of 90,250 ten-minute slots: 12,868 absent and 2,504 excluded, including 94 conflicting overlaps. Lot 2 reported all 20,996 slots, with 2,391 unusable pairs. July 2016 appears in the files but supplies zero valid pairs at 120 m. No positive wind speed was imputed during gaps. We used the lidar's reported bearings and measured horizontal speeds directly, without angular or speed binning or height scaling. No paired 120 m record had zero speed. We removed unusable pairs, counted duplicate timestamps once, and excluded disagreements. Neighboring measured-height tests yielded nominal/all-bearing gains of −3,386/+29.4 at 100 m and −4,067/+27.5 at 140 m for Lot 1. Lot 2 yielded +2,042/+26.0 and +1,385/+23.3, respectively. [Lot 1 validation report](https://offshorewind.rvo.nl/file/download/9ec3400f-68a5-4a09-9e06-1f03c621c716/146729830720160630_ecn_fugro_period%207_april_may%202016_%20metocean%20measurement_location%20centre%20bwfz_ws157_data%20and%20validation-f.pdf) · [Lot 2 validation report](https://offshorewind.rvo.nl/file/download/0daef365-46cd-4187-a944-1b7674e10da6/146729842720160630_ecn_fugro_period%203_april_may%202016_%20metocean%20measurement_location%20belgian%20windfarms_ws156_data%20and%20validation-f.pdf)

## Independent ten-year offshore station check

KNMI station 321, Europlatform (52.0000° N, 3.2833° E), lies approximately 37 km from Lot 1. The physical sensor height is 29.1 m. KNMI publishes potential wind referenced to 10 m over open water. The fully specified 2011–2020 decade contained 87,672 hourly slots. We used 84,637, including 168 zero-speed observations with calm or variable direction. There were 2,801 missing measurements, 169 nonzero-speed calm-direction records and 65 nonzero-speed variable-direction records. We excluded those ambiguous nonzero pairs. KNMI reports bearings to 10°. Height transfer multiplies the published speed by (119/10) raised to the exponent below and holds direction fixed. These exponents are sensitivities. [KNMI station series](https://www.knmi.nl/nederland-nu/klimatologie/potentiele-wind) · [KNMI technical report, station 321](https://cdn.knmi.nl/system/data_center_publications/files/000/072/522/original/TR-26-06_Automatic_Generation_of_Exposure_Correction_Factors_for_the_Calculation_of_Potential_Wind.pdf)

| Exponent | Nominal MWh per 8,760 h | Positive years out of ten | All-bearing MWh per 8,760 h | Positive years out of ten |
| ---: | ---: | ---: | ---: | ---: |
| 0, reported reference speed | −178 | 3 | +24.7 | 10 |
| 0.06 | −2,394 | 2 | +28.2 | 10 |
| 0.10 | −3,902 | 1 | +29.4 | 10 |
| 0.14 | −5,983 | 0 | +32.7 | 10 |
| 0.20 | −7,661 | 0 | +45.8 | 10 |

Shifting every reported direction by −5° or +5° at exponent 0.10 yielded nominal gains of −2,712 and −2,987 and all-bearing gains of +41.1 and +28.9. At the most aggressive exponent, 0.20, shifting bearings −5° produced an all-bearing loss of 32.5 MWh in 2018. The official all-bearing certificate fixes each direction's conditional speed distribution. Empirical positivity under these other weather samples has no such proof. [All years and sensitivity runs](euro_years.csv) · [Coverage by year](euro_counts.csv) · [All lidar periods and actual sampled energy](lidar_results.csv) · [Time-matched results](matched_120m.json) · [Independent reconstruction from all 23 source files](independent/)

## Reproduce

From this directory, run:

```powershell
uv run --with numpy --with pyyaml python replay.py
uv run --with requests python fetch_rvo.py
uv run --with numpy --with pyyaml python lidar.py
```

The scripts check the three layout hashes, the reference model, KNMI archive and each downloaded RVO table. The RVO script uses HTTP byte ranges to fetch only the relevant wind tables from the monthly ZIP archives. [Original protocol](protocol.md) · [23 RVO archives and SHA-256 hashes](rvo_manifest.json) · [Frozen layouts](inputs)

Each headline is the average farm-power difference across valid paired timestamps multiplied by 8,760 hours. The numerator and denominator use identical intervals for the two layouts in each comparison. Monthly and partial-year values are not whole-year energy predictions. The original benchmark's 360 one-degree directions and 20 conditional speed bins were used only in the prior benchmark result. The empirical replay uses the same turbine curve, upstream criterion, wake expansion, and root-sum-square wake superposition. Point checks against the authors' scalar evaluator agreed within 1.2 × 10⁻¹³ MW.

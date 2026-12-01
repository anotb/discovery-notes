# How many extra complete stays fit?

On synthetic hospital benchmark **i19**, exactly **55** additional optional patients can have surgery and finish their stays when every previously admitted patient keeps their original admission day, room and operating theatre. The corresponding maximum on **m29** is between **122 and 126**, inclusive.

| Case | Original admissions | Witness admissions | Maximum extra admissions | Official cost, original → witness |
| --- | ---: | ---: | ---: | ---: |
| i19 | 264 | 319 | 55 | 42,833 → 54,313 |
| m29 | 382 | 504 | 122–126 | 48,075 → 78,669 |

Both witnesses pass the organizers’ validator with zero hard violations. Every added stay ends within the 28-day horizon. The entire original nurse assignment is identical in each witness, including every nurse, shift and room assignment. Both upper bounds continue to hold even if those nurse assignments can change. Benchmark costs rise by 11,480 and 30,594 respectively, including increases in delay and nurse workload penalties. The companion study gives schedules that simultaneously add patients and reduce weighted cost. [Eight cost components and input hashes](manifest.json) · [Cost-improving schedules](../insertions/)

## Why i19 cannot admit a 56th additional patient

First, screen each unscheduled optional patient on their own. A possible start requires enough residual surgeon minutes, a theatre that can fit the procedure, and a single compatible room with a bed throughout the stay. Competition from other added patients can only remove possible starts. The screen leaves 76 patients across seven surgeons.

For each surgeon, choose the set of days below. Count once every patient with any possible start *outside* that set. The remaining patients must use its days. Bound how many can fit by adding the shortest eligible durations until the available minutes run out. This can be done per day or across the set as a whole. The smaller result still bounds all feasible schedules.

| Surgeon | Chosen days (zero-based) | Eligible outside this set | Upper bound within it | Total bound |
| --- | --- | ---: | ---: | ---: |
| s0 | none | 12 | 0 | 12 |
| s1 | 17, 18, 21 | 2 | 4 | 6 |
| s2 | 21 | 2 | 1 | 3 |
| s3 | 16 | 13 | 1 | 14 |
| s4 | none | 7 | 0 | 7 |
| s5 | 18, 21, 22, 23 | 0 | 11 | 11 |
| s6 | 21, 22 | 0 | 3 | 3 |

These bounds sum to 56. Attaining 56 would require every surgeon to reach the last column. With at most 450 minutes on day 18, the same calculation bounds s1 at 5. With at most 240 minutes on day 18, it bounds s5 at 10. All procedures take multiples of 30 minutes. For **both** surgeons to reach their maxima they would therefore need at least **480 + 270 = 750** theatre minutes on day 18. Only **720** remain. This rules out 56, and the 55-patient witness attains the bound. [Executable arithmetic](bounds.py) · [Patient assignments](i19-witness.json)

## Why m29 cannot admit a 127th additional patient

The original single-worker, time-limited integer search found the interval **[122, 134]** in about 70 seconds. A separate weighted-capacity certificate narrows it to **[122, 126]**. Which of 122 through 126 is the maximum remains open here.

Enumerating possible starts gives 1,066 patient/day pairs and 2,712 patient/day/theatre combinations. Each operation uses one patient, some of a named surgeon’s minutes, and the same minutes in one theatre. The certificate puts nonnegative integer weights on 86 patient limits, 19 surgeon/day capacities and 13 theatre/day capacities. Procedure time and residual surgery capacities are counted in 30-minute units.

For each of the 2,712 possible choices the sum of the weights on the resources it consumes is **at least 12**. Multiplying every available resource by its weight gives **1,514** units in total. Thus every feasible batch of extra operations satisfies **12 × admissions ≤ 1,514**. Dividing gives 126⅙, and admissions are integers. The verifier tests every column and computes the weighted sum using integer arithmetic. [All 118 weights](m29-upper.json) · [122-patient assignments](m29-witness.json)

## Replay

Run the following from this directory in a checkout containing the sibling `insertions/` folder. Python 3.10+ and the compiled official validator suffice. The verifier downloads the pinned case files if absent, checks their SHA-256 hashes, reconstructs two complete solutions, verifies unchanged original placements and nurse assignments, runs the official validator on all four schedules, checks all eight weighted cost components, and verifies both bounds. It writes `sol_i19.json` and `sol_m29.json` to the output directory.

```sh
python verify.py --cache cache --output rebuilt --validator /path/to/IHTP_Validator
```

The source solutions and synthetic instances come from the IHTC organizers’ repository at commit `5f798445728f5d057cb9a4d854aa7ba61f8037a1`. The organizer table credits the m29 reference to Uran Lajçi and Kadri Sylejmani, University of Prishtina. The instance data carry a CC BY 4.0 license. [Pinned organizer table](https://github.com/ihtc2024/ihtc2024.github.io/blob/5f798445728f5d057cb9a4d854aa7ba61f8037a1/ihtp/index.html) · [Official C++ validator and build instructions](../insertions/#rebuild-organizer-format-json) · [Benchmark authors and paper](https://doi.org/10.1016/j.ordal.2025.200481)

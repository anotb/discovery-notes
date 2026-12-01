# More admissions with the existing patients’ placements fixed

On the synthetic **m29** case, four additional patients can have surgery and complete their inpatient stays within the benchmark horizon. Admissions rise from **382 to 386** and total cost falls from **48,075 to 48,042**. Every previously scheduled patient's admission day, room and operating theatre stays the same. The official checker reports zero hard-constraint violations.

On **i19**, two additional patients complete their stays, increasing admissions from **264 to 266** and reducing total cost from **42,833 to 42,830**. Both comparisons use the solutions linked from the organizers’ table at commit `5f798445728f5d057cb9a4d854aa7ba61f8037a1`. The m29 reference is credited there to Uran Lajçi and Kadri Sylejmani, University of Prishtina. [Pinned organizer table](https://github.com/ihtc2024/ihtc2024.github.io/blob/5f798445728f5d057cb9a4d854aa7ba61f8037a1/ihtp/index.html) · [Benchmark and authors](https://doi.org/10.1016/j.ordal.2025.200481)

| Case | Candidate | Admissions | Total cost | Existing room–shift nurse assignments changed |
| --- | --- | ---: | ---: | ---: |
| i19 | Most admissions found with lower cost | 266 (+2) | 42,830 (−3) | 86 |
| i19 | Lowest cost found with more admissions | 265 (+1) | 42,815 (−18) | 77 |
| m29 | Most admissions found with lower cost | 386 (+4) | 48,042 (−33) | 676 |
| m29 | Lowest cost found with more admissions | 384 (+2) | 47,982 (−93) | 614 |

## Additional inpatient stays

Days and IDs use the organizers’ zero-based convention. All four m29 stays and both i19 stays fit in the 28-day horizon.

| Case | Patient | Surgery and admission day | Room | Theatre | Length of stay (days) |
| --- | --- | ---: | --- | --- | ---: |
| i19 | p103 | 18 | r08 | t2 | 6 |
| i19 | p205 | 11 | r06 | t0 | 6 |
| m29 | p052 | 18 | r37 | t3 | 4 |
| m29 | p166 | 19 | r20 | t0 | 9 |
| m29 | p237 | 15 | r12 | t0 | 2 |
| m29 | p238 | 13 | r38 | t4 | 4 |

No new room–shift coverage links are needed. The four-admission m29 solution redistributes those existing assignments among on-duty nurses. Forty previously unused on-duty nurse shifts receive rooms; 54 previously used shifts no longer have rooms. The weighted continuity-of-care penalty improves by 63. Additional admission delays cost 630 and four fewer unscheduled patients save 600. Its nurse workload-excess penalty stays zero. Skill-shortfall, age-mixing, theatre-opening and surgeon-transfer costs are unchanged.

For i19, six previously unused on-duty nurse shifts receive rooms and four previously used shifts no longer have rooms. The two additional admissions save 500 points in unscheduled-patient penalties. Delay, continuity, skill shortfall, excessive workload, transfer and age-mixing penalties rise by 360, 65, 40, 20, 10 and 2 respectively. This yields the three-point improvement under the organizers’ published weighting. [All score components, IDs and hashes](manifest.json)

## Screen and search limits

The sweep validated the pinned reference solution on **59 of the 60** cases, excluding m28, which was investigated separately. Fifty-three of those references left at least one optional patient unadmitted, totaling 2,392 unscheduled optional patients. We enumerated admissions keeping existing patient placements, bed capacities, room eligibility and gender compatibility, surgeon availability, theatre minutes and on-duty shift coverage fixed. Eight cases allowed an insertion: i19, i23, i30, m01, m11, m12, m27 and m29. Across those eight, 483 distinct patients had at least one candidate whose whole stay fit in the horizon; they cannot all be admitted simultaneously. The 97,268 full-stay combinations count separate patient/day/room/theatre choices. [Case-by-case screen](screen.csv)

The bounded search tried insertion, same-roster nurse reassignment, and additional admissions on promising schedules. It found the strict improvements above in two cases. The placements establish feasible upper bounds on cost; they do not establish maximum admissions or minimum cost. The remaining six permissive cases did not yield a verified strict improvement in this search. The result concerns benchmark instances rather than an operating hospital.

## Rebuild organizer-format JSON

The four small patch files record the added patient assignments and the room–shift nurses being replaced. Replay loads each pinned reference, applies the patch, checks all existing patients and room–shift coverage, and runs the official validator on both schedules. It writes complete files with the organizer names under `most-admissions/` and `lowest-cost/`. Python 3.10 or newer is sufficient for the replay script.

```sh
python replay.py --validator /path/to/IHTP_Validator --cache cache --output rebuilt
```

The cache is populated from the pinned organizer repository on first use. To build the validator, compile the organizer’s `IHTP_Validator.cc` with nlohmann’s `json.hpp` alongside it, for example with `g++ -O2 -std=c++17 IHTP_Validator.cc -o IHTP_Validator`. The source SHA-256 is pinned in the manifest. [Official validator source](https://raw.githubusercontent.com/ihtc2024/ihtc2024.github.io/5f798445728f5d057cb9a4d854aa7ba61f8037a1/assets/files/IHTP_Validator.cc) · [JSON header](https://raw.githubusercontent.com/nlohmann/json/v3.11.3/single_include/nlohmann/json.hpp) · [Instance license](https://creativecommons.org/licenses/by/4.0/)

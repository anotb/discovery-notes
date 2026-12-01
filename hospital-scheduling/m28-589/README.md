# Exactly 589 operations fit in m28

**589 is the maximum number of admissions in this 611-patient, 28-day synthetic hospital benchmark.** The construction retains all 588 patients scheduled in the organizers’ November 30 reference, adds elective patient `p297`, and improves the official weighted cost from **42,946 to 42,758**. Both schedules use 114 operating-theatre days. All 420 mandatory patients are admitted. The added patient’s 13-day stay, days 14 through 26 inclusive, fits entirely within the modeled horizon. Every schedule below passes all nine official hard-constraint checks. The exact maximum applies even if every elective patient’s admission status, date, ward and theatre can be reconsidered. The weighted objective’s global optimum remains open. [Full submission-format solution](sol_m28.json) · [Organizers’ reference and leaderboard](https://ihtc2024.github.io/ihtp/index.html)

| Measure | Organizer | Fixed dates | 589, lower cost | 589, smallest maximum postponement |
| --- | ---: | ---: | ---: | ---: |
| Admissions | 588 | 588 | **589** | **589** |
| Full stays within 28 days | 541 | 541 | 542 | 540 |
| Stays extending beyond day 27 | 47 | 47 | 47 | 49 |
| Existing admissions moved earlier / later | 0 / 0 | 0 / 0 | 4 / 6 | 8 / 11 |
| Largest postponement, days | 0 | 0 | 17 | **5** |
| Existing patients changing ward | 0 | 0 | 25 | 25 |
| Total admission delay, patient-days from release | 1,494 | 1,494 | 1,528 | 1,517 |
| Occupied theatre-days | 114 | 114 | 114 | 114 |
| Extra theatres used by surgeons on a day | 48 | 22 | 22 | 22 |
| Official weighted cost | 42,946 | **42,661** | **42,758** | **42,837** |

Freezing all 588 admission dates makes an additional operation impossible. Every omitted operation is longer than its designated surgeon’s free time on every eligible day. The fixed-date schedule improves the weighted score by 285 through theatre and nurse assignments. An earlier fixed-date refinement scored 42,681. Both fixed-date checkpoints are included. The 42,758 schedule costs 97 more than that fixed-date alternative and schedules one extra person. Its existing 47 spillover stays retain exactly the same patient identities. In the 42,837 alternative, two existing stays newly cross the boundary, `p267` and `p569`. It retains the complete added stay and is 109 points below the posted reference. [Alternative full schedules](alternatives.zip) · [All patient IDs, date changes and exact components](report.json)

## Why 590 cannot fit

For each surgeon, schedule every mandatory patient and count how many of their shortest electives could fit in the total available minutes. Ignoring the calendar gives these upper bounds in surgeon order `s0` through `s9`: **71, 50, 48, 59, 46, 58, 89, 51, 56, 62**. They sum to 590. Surgeon `s4` cannot reach 46.

That surgeon has 8,400 minutes. The 35 mandatory operations consume 6,660 minutes, and the 11 shortest elective operations together need 1,620. Three distinct dates force at least 180 idle minutes.

1. On day 1, the 360-minute slot can take at most 300 minutes. The eligible operations last 300, 300, 300, 300, 90 and 90 minutes.
2. Mandatory patient `p299` must have a 300-minute operation on day 9. That day has 360 minutes. This surgeon’s shortest operation is 90 minutes.
3. Mandatory patient `p302` has a 300-minute operation and an admissible window from day 22 through day 25. Only days 22 and 25 have sufficient capacity, and each has 360 minutes.

Thus 46 operations for `s4` would require at least **6,660 + 1,620 + 180 = 8,460 minutes**. Reducing that surgeon’s bound to 45 gives 589 across the hospital. The bundled complete feasible schedule attains the bound. [Arithmetic verifier](verify.py)

## Why one existing admission must move at least five days later

The posted schedule saturates every surgeon’s corrected admission bound except `s3`. Among that surgeon’s omitted cases, only `p297` fits the remaining 180 minutes. Adding it requires filling all 8,160 minutes of the surgeon’s calendar. To test a maximum four-day postponement, the verifier permits arbitrarily early moves within release dates, leaves existing due dates intact, and permits the added stay to extend past the horizon. It enumerates the possible counts of operations of each duration on each available day. When two available operations have equal duration, the one with the earlier deadline can be placed first by swapping them in a feasible schedule. Memoization reduces the search to **1,063 states**. None completes all 59 operations. An independent one-patient/one-date integer model reproduces the exclusion. The complete five-day alternative supplies the matching upper witness. [Finite enumeration](delay.py) · [Independent integer model](independent_delay_cp.py)

## Who moves

All days are zero-based. In the 42,758 schedule, six prior admissions move later: `p085` 22→25, `p172` 4→17, `p186` 4→21, `p267` 22→23, `p493` 21→22, `p577` 23→25. Four move earlier: `p305` 17→14, `p306` 14→4, `p382` 23→22, `p393` 25→22. Existing patients collectively gain 20 days of delay, and `p297` adds 14 days from release to admission. Nursing continuity worsens by 125 weighted points, while the excess-workload cost stays at 180. The 19 changes in the five-day alternative are itemized in the comparison file. [Patient-level comparison](report.json)

| Weighted cost component | Organizer | Fixed dates | Lower-cost 589 | Five-day 589 |
| --- | ---: | ---: | ---: | ---: |
| Mixed age groups in rooms | 46 | 46 | 43 | 47 |
| Nurse skill deficits | 1,855 | 1,710 | 1,815 | 1,830 |
| Continuity of care | 12,835 | 12,950 | 12,960 | 12,990 |
| Excess nurse workload | 180 | 185 | 180 | 320 |
| Open operating theatres | 4,560 | 4,560 | 4,560 | 4,560 |
| Surgeon transfers | 480 | 220 | 220 | 220 |
| Admission delays | 14,940 | 14,940 | 15,280 | 15,170 |
| Unscheduled electives | 8,050 | 8,050 | 7,700 | 7,700 |

## Replay and attribution

Run `python verify.py` for the count and displacement proofs. From the repository checkout, `python verify.py --official --report verified.json` downloads the pinned official C++ source and JSON header, builds the validator, and verifies all five full schedules and their expected scores. An x64 Visual Studio Native Tools prompt, GCC or Clang is required for the build. With an existing official executable, use `python verify.py --validator PATH_TO_VALIDATOR --report verified.json`. The independent integer check runs with `uv run --with ortools==9.15.6755 python independent_delay_cp.py`. The main proofs require Python’s standard library only.

The synthetic m28 instance is from Ceschia, Rosati, Schaerf, Smet, Vanden Berghe and Zanazzo’s IHTC 2024 benchmark. The competition instances carry a CC BY 4.0 license. The 42,946 reference is credited to **Uran Lajçi and Kadri Sylejmani** of the University of Prishtina. The archive pins the instance and that reference. The organizer page dates their entry November 30, 2026, and the source repository records the solution update on December 1. The earlier 587-case, 45,333 fixed-date result elsewhere in this repository used an older reference. These are optimization results on the published synthetic model. [Instance archive](https://github.com/ihtc2024/ihtc2024.github.io/blob/40e6e1345dd780afd052ea19ad0d4f84ea1cddb4/assets/files/ihtc2024_final_instances.zip) · [Pinned 588-patient solution](https://github.com/ihtc2024/ihtc2024.github.io/blob/578c5d6be67478416c24e3b9f5c7b6dba2a9efaa/assets/files/solutions/hidden/IHTP/sol_m28.json) · [Benchmark paper](https://doi.org/10.1016/j.ordal.2025.200481) · [License](https://creativecommons.org/licenses/by/4.0/)

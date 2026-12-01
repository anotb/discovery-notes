# Hospital scheduling on the IHTP benchmarks

The organizers later posted a lower-cost m28 schedule with 588 admissions. We kept all 588 and added one. The resulting **589 operations are the maximum allowed by the instance**, even if other elective patients could be substituted and the dates and wards freely reassigned. The 587-operation results below apply to the earlier pinned schedule. [589-operation schedule, cost, date changes and upper-bound proof](m28-589/)

Two other cases allow additional stays with the original patients’ dates, rooms and theatres fixed. Four more patients fit on m29 and two more on i19. Both complete schedules score below the posted references. [Added admissions and official replay](insertions/)

Removing the cost limit gives a different answer. Exactly 55 extra complete stays can fit on i19 while every original patient keeps their placement. The 55-stay witness costs 54,313. On m29, 122 fit and at most 126 can fit under the same placement restriction. [Witnesses, staffing costs and upper bounds](admission-ceilings/)

The organizers’ December 1 table contains two earlier schedules from this project, i17 at 39,685 and i19 at 42,833. Their posted JSON matches our submissions in every patient and nurse record. Both author cells in that snapshot are blank. [Posted files and matching checksums](posted-matches.json) · [Organizer table](https://ihtc2024.github.io/ihtp/index.html)

## Earlier 587-operation m28 reference

The published schedule for the synthetic hospital instance **m28** assigns 587 operations over four weeks. Reassigning the operating theatres lets the same cases go ahead on the same dates in **115 room-days instead of 122**, with **22 modeled surgeon transfers instead of 48**. We proved that this assignment attains the minimum weighted theatre cost for these operations on their existing dates. [Published schedule](https://github.com/ihtc2024/ihtc2024.github.io/blob/40e6e1345dd780afd052ea19ad0d4f84ea1cddb4/assets/files/solutions/hidden/IHTP/sol_m28.json)

| m28 measure | Organizer schedule | New schedule |
| --- | ---: | ---: |
| Scheduled operations | 587 | 587 |
| Occupied operating-room days | 122 | 115 |
| Additional theatres used by surgeons on a given day | 48 | 22 |
| Weighted theatre cost | 5,360 | 4,820 |
| Full benchmark cost | 45,873 | 45,333 |
| Hard constraint violations | 0 | 0 |

The benchmark counts each additional distinct theatre a surgeon uses on a given day as a transfer. The seven fewer room-days contribute 280 points to the improvement and the 26 fewer transfers contribute 260. The same patients, dates, wards and nurse assignments also preserve the other six cost components. The global optimum with different admission decisions remains unknown from this work. [Benchmark specification](https://doi.org/10.1016/j.ordal.2025.200481)

## Run it

From this directory, run the following with Python 3.10 or newer. Both programs use the standard library.

```sh
python replay.py
python solve_m28.py
```

The first command reconstructs the published m28 witness and checks both its hash and its optimality certificate. The second independently generates an optimal assignment from the original surgery schedule and room availability. It does not read the solution witnesses or use their reported costs to guide the search. Multiple assignments can achieve the same score. First use downloads the pinned upstream inputs into `.replay/`.

To rebuild the organizers' C++ validator and check every schedule, run the following. Use GCC, Clang, or the Visual Studio x64 Native Tools prompt on Windows.

```sh
python replay.py --all --official
python solve_m28.py --official
```

The full replay checks 24 witnesses across 23 instances, including the first m28 improvement and its stronger successor. It reconstructs complete JSON schedules under `.replay/candidates/`, compares each with its published reference, and runs the organizer validator on both. All 24 comparisons passed with zero hard violations and the recorded scores. The independent construction also passed with cost 45,333. The inputs and checker come directly from their upstream sources. Their SHA-256 digests are checked before use. [Official validator source](https://github.com/ihtc2024/ihtc2024.github.io/blob/40e6e1345dd780afd052ea19ad0d4f84ea1cddb4/assets/files/IHTP_Validator.cc) · [JSON parser](https://github.com/nlohmann/json/tree/v3.11.3)

## Inspect the evidence

The original search improved 23 of the 60 published schedules. The assignments directory records the precise changes as patient-to-theatre maps, including the original 23 witnesses and the stronger m28 assignment. Applying a map to the corresponding pinned reference reconstructs the full validated solution. The CSV records each score pair, theatre totals, source-file hashes and the hash of the complete reconstructed candidate in canonical JSON. [All score pairs](results.csv) · [Final m28 changes](assignments/m28-exact.json) · [Pinned upper-bound table](https://github.com/ihtc2024/ihtc2024.github.io/blob/40e6e1345dd780afd052ea19ad0d4f84ea1cddb4/ihtp/index.html)

Two bounds explain the m28 result.

1. **Room-days.** For each day, sum the required operation minutes and sort room capacities largest first. Even with cases divisible across rooms, one fewer room cannot supply enough minutes. The new schedule fits its indivisible cases into exactly the minimum number of rooms on every day. [Daily minute totals and bounds](m28_exact_room_days.csv)
2. **Room-days and transfers together.** Draw an edge between a working surgeon and every theatre they use. With *S* surgeons, *K* theatres and *C* connected components, at least *S + K − C* edges are required. The benchmark counts the number of edges beyond *S* as transfers, so every allocation has at least *K − C* transfers. Each component's rooms must cover all the minutes required by its surgeons. The certificate enumerates the maximum possible number of capacity-feasible components for each possible theatre count, giving it the largest available rooms. This gives a lower bound on the weighted cost. The schedule attains that bound on every day. [Certificate code](component_bound.py) · [All 28 daily comparisons](m28_exact_component_bounds.txt)

The initial experiment used CP-SAT to reassign cases within a day. Cases sharing a surgeon and duration could be grouped. The standalone solver uses the component bound to determine the necessary transfers, enumerates ways to split each surgeon's cases across the corresponding number of rooms and packs the resulting groups into the available theatres.

## Attribution and scope

The source schedules and benchmark come from the Integrated Healthcare Timetabling Competition. The comparison uses its November 26, 2026 repository snapshot, checked on November 30. Credit for the underlying schedules belongs to their authors. Garcia Tercero and colleagues previously described the fixed-day operating-theatre reassignment problem as a search neighborhood. These results establish improvements against the pinned schedules and a checkable optimum for the m28 theatre subproblem. A live hospital would also need to model case start times, equipment and specialty staffing. [Live results](https://ihtc2024.github.io/ihtp/) · [Prior work](https://doi.org/10.1016/j.cor.2026.107453)

The organizers license their **instances** under CC BY 4.0. The source paper is Sara Ceschia, Roberto Maria Rosati, Andrea Schaerf, Pieter Smet, Greet Vanden Berghe and Eugenia Zanazzo, *The Integrated Healthcare Timetabling Competition 2024*. [Competition](https://ihtc2024.github.io/) · [Paper](https://doi.org/10.1016/j.ordal.2025.200481) · [Instance license](https://creativecommons.org/licenses/by/4.0/)

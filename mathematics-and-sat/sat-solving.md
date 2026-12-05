# Certified SAT solving: `color-clique` and SAT General

Think of scheduling exams: if a group of exams all clash pairwise, each needs a different time slot, and when the group is larger than the number of available slots no timetable exists. Once a scheduling, routing or coloring problem is translated into thousands of Boolean clauses (DIMACS CNF), that structure is no longer labeled.

`color-clique` is a single-file C++ specialist that recovers aligned groups of choices directly from raw clauses, searches for an oversized clique, and emits a cutting-planes proof citing the original clauses so an independent checker can verify the contradiction.

![Graph-coloring problems solved under the same six-second limit](sat-scorecard.png)

*Paired six-second runs on all 25 `graph-coloring` formulas from the 2026 SAT Competition Main Track on the same Ryzen 9 9950X3D logical CPUs. The six-second limit covers startup, reading, solving and writing the proof; independent proof checking ran separately afterward.*

## Specialist results: `color-clique`

- **Paired six-second head-to-head on all 25 `graph-coloring` inputs (SAT Competition 2026 Main Track).** `color-clique` produced **24 independently verified UNSAT proofs** versus **12** for the archived overall Main winner (`Satsuma-iter + Kissat`) in the same paired run on identical pinned CPUs. On the 12 formulas solved by both, elapsed time from launch through final proof verification summed to 10.218 s for `color-clique` versus 112.164 s for the archived winner. If checking also had to complete inside the six-second limit, the counts were 23/25 versus 8/25. In a separate paired six-second comparison against `CaDiCaL-XLC-freeze` (which also recovers clause alignments), the score was **24/25 versus 7/25**.
- **Context on the 25-formula family.** Twelve inputs come from Reeves and Sheng's `adv_gc` generator (which plants an oversized clique), twelve are graph-coloring encodings submitted by Anders and Codel, and the 25th (`factorize-1022117`, where `color-clique` returned UNKNOWN) is a factorization formula carrying the `graph-coloring` tag. This family served as development data (raising the color cap from 48 to 96 moved `color-clique` from 23 to 24). In the official 5,000-second competition on competition hardware, `Satsuma-iter + Kissat` solved 22 of the 25.
- **Unchanged `color-clique` across all 400 Main Track problems (six seconds per problem).** The same binary produced **43 independently verified UNSAT proofs** and returned UNKNOWN on 357: 24 in `graph-coloring` plus 19 outside it (six exam-scheduling formulas, six CHNL, three FPGA routing, two Sudoku PHP, one `coloring` and one register-allocation formula). Every proof passed VeriPB and CakePB against the original CNF.

## General solver progress: SAT General

A separate solver, `SAT General` (whose source code remains private), pairs `color-clique` with general search when the clique test comes up empty. Its per-problem results on the same 400 Main Track inputs at a six-second per-problem timeout are published alongside `color-clique`:

| Six-second local run on all 400 Main Track inputs | Run type | SAT | UNSAT | Checked total |
| --- | --- | ---: | ---: | ---: |
| `color-clique` (standalone specialist) | Standalone replay | 0 | 43 | 43 |
| `Satsuma-iter + Kissat` (archived 2026 Main winner) | Paired with R4 | 10 | 52 | 62 |
| `SAT General` R4 | Paired with archived winner | 35 | 59 | 94 |
| `SAT General` R5 | Separate candidate-only replay | 38 | 66 | 104 |

R4 and the archived winner ran head-to-head. R5 ran separately on the same inputs and CPU assignments. Each run allowed six seconds for startup, reading the input, solving and writing the answer or proof. Independent checkers verified every counted answer afterward. The competition uses a 5,000-second limit, so these results describe local short runs.

## How `color-clique` works and prior literature

`color-clique` reads only raw clauses, with no graph or color names. Wide clauses identify groups of choices and binary clauses reveal pairwise exclusions; the solver aligns color order across groups, searches for a group requiring more colors than exist, and emits a cutting-planes proof citing original clause numbers. In a variable-renaming test on five competition files, a fixed-order baseline lost all four proofs while `color-clique` recovered all four.

The underlying mathematics draws on [Sheng, Reeves and Heule (SAT 2025)](https://doi.org/10.4230/LIPIcs.SAT.2025.29) for literal-order recovery from exclusive clauses, [Anders, Codel and Heule (SAT 2026)](https://doi.org/10.4230/LIPIcs.SAT.2026.4) for oversized cliques in symmetry preprocessing, and [Dold et al. (CP 2026, §4.1)](https://doi.org/10.4230/LIPIcs.CP.2026.21) for the per-color proof recurrence.

## Primary sources

- [`color-clique` repository (C++ source, proofs and replay scripts)](https://github.com/anotb/color-clique)
- [One-page explanation (PDF)](https://github.com/anotb/color-clique/blob/main/note/clique-certificates.pdf)
- [Paired six-second comparison vs. archived 2026 Main winner](https://github.com/anotb/color-clique/tree/main/results/champion) · [Per-case CSV](https://github.com/anotb/color-clique/blob/main/results/champion/cases.csv)
- [Paired six-second comparison vs. `CaDiCaL-XLC-freeze`](https://github.com/anotb/color-clique/tree/main/results/closest)
- [All 400 Main Track results and SAT General summary](https://github.com/anotb/color-clique/tree/main/results/main-2026) · [`color-clique` CSV](https://github.com/anotb/color-clique/blob/main/results/main-2026/cases.csv) · [`SAT General` CSV](https://github.com/anotb/color-clique/blob/main/results/main-2026/sat-general.csv)

The scorecard is reproduced unchanged from [`color-clique`](https://github.com/anotb/color-clique/blob/main/results/scorecard.png), by Rahil Banthia, under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

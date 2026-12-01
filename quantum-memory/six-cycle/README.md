# Nineteen fewer minimum fault sets in the BB90 quantum memory

The same seven layers of gates can protect eight logical qubits at circuit distance 9 with **16,586** minimum-weight fault sets over six noisy cycles. The best public uniform schedule has 16,605. We changed the gate timings on 28 of the 90 checks. On 26 of those checks the relative gate order also changes. [Schedule JSON](schedule.json) · [Replay output](verification.json) · [QArena board and scoring rules](https://qarena.ai/b/bbdcirc)

| Six-cycle circuit | X memory | Z memory | Total |
|---|---:|---:|---:|
| Published uniform schedule, distance 9 | 9,135 | 7,470 | 16,605 |
| This schedule, distance 9 | 8,946 | 7,640 | 16,586 |

A second implementation builds the circuits from the gate schedules and counts the failures with its own C++ search. It recovered all four counts and passed nine brute-force controls in an offline replay. [Independent checker](independent/) · [Recorded run](independent/verified.json)

In the paper's physical noise model the leading probability of an undetected logical error falls 23.09% in X memory and rises 12.16% in Z memory. Giving the two experiments equal weight yields a 14.49% decrease as the physical error rate approaches zero. [Exact weights, assumptions and replay](noise/)

At 04:29 UTC on December 1, 2026, QArena accepted submission #9 by `anot` and ranked it first. All three previous entries had tied at 16,605. QArena excluded every weight from one through eight and independently counted all 16,586 minimum fault sets. A clean GitHub runner reproduced both counts. The distance-10 question remains open. These counts describe distinct sets of merged detector-and-logical fault columns. A physical error probability requires a noise distribution and decoder. [Official verdict](https://qarena.ai/b/bbdcirc/s/9) · [GitHub replay](https://github.com/anotb/discovery-notes/actions/runs/46568315680) · [Leaderboard](https://qarena.ai/b/bbdcirc/leaderboard?i=bb90-d7)

## Construction

We started from the uniform schedule of Bin Cheng, Naixu Guo and Feng Pan, survey row **2429**. Its X slots are `(1,3,5,6,0,2)` and its Z slots are `(0,6,4,3,5,1)`. QArena uses it as `qarena-baseline`. Its published-method entry is **BB90 circuit distance submission #3**, `lit-cheng-bb90-d9`. The tournament example re-uploaded as #4 has identical bytes. The upstream code is MIT licensed, copyright 2026 Feng Pan. [Paper](https://arxiv.org/abs/2611.08247) · [Pinned code and survey](https://github.com/Fanerst/tropidist/tree/b03ec2d4077f287f89f97b5c2c16ce5ce17c2c58) · [QArena #3 and license](https://qarena.ai/b/bbdcirc/s/3) · [QArena #4](https://qarena.ai/b/bbdcirc/s/4)

A periodic three-column perturbation gave a starting score of 16,785. We forced a gate-order change on one check at a time and repaired the surrounding clocks under the wire and measurement constraints. One family of paired X and Z changes reached 16,705. A four-row timing change exposed a third possible ordering and reached 16,648. Placing the three orders independently at 15 lattice positions and testing the resulting circuits produced 16,586. The final schedule repeats exactly six times and has no nontrivial spatial translation symmetry. The underlying bicycle code is due to Bravyi and colleagues. [Code and lattice definition](https://arxiv.org/abs/2308.07915)

## Reproduce the count

`verify.py` builds the two Stim circuits from the schedule and calls the original exact search from `tropidist`. Run on Linux with Python 3.11 or newer, Git and a C compiler. The checkout must be writable for the search library to compile. Run these commands from this directory.

```sh
git clone https://github.com/Fanerst/tropidist.git
git -C tropidist checkout b03ec2d4077f287f89f97b5c2c16ce5ce17c2c58
python3 -m venv .venv
.venv/bin/python -m pip install numpy==2.2.6 stim==1.16.0
OMP_NUM_THREADS=4 .venv/bin/python verify.py ./tropidist
```

The default check takes the union of the fault columns from the submitted circuit and fourteen translated copies. The exact search excludes all weights below nine in that union. Each original circuit is a subset, so it inherits that exclusion. Keeping the weight-nine supports whose columns all occur in the original circuit gives its count. Each kept support has zero detector syndrome and flips at least one logical observable. Both original sectors have 315 detector rows and 2,790 distinct fault columns. `--direct` runs the same exhaustive search on the original sectors alone with every column as a starting point.

For the contest's own verifier bundle, run `python3 -I verifiers/run_one.py bbdcirc bb90-d7 /absolute/path/to/schedule.json` from the bundle root. [QArena verifier instructions](https://qarena.ai/b/bbdcirc/verifier)

The unmodified 1,296-byte submission file has SHA-256 `c9fb5e53cf90f2a56b96ad2783552a1d40d1ad6b923fbe061864f84794b097f1`.

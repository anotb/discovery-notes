# Independent six-cycle verification

This checker reconstructs the candidate and published baseline from their gate schedules. It implements the BB90 circuit model in Python and counts fault sets using a separate C++20 program. It runs offline after its dependencies are installed. The only input from the parent directory is the 1,296-byte [submitted schedule](../schedule.json), SHA-256 `c9fb5e53cf90f2a56b96ad2783552a1d40d1ad6b923fbe061864f84794b097f1`.

| Six-cycle memory | Fewest undetected logical faults | Distinct sets in X memory | Distinct sets in Z memory | Total |
|---|---:|---:|---:|---:|
| Published uniform schedule | 9 | 9,135 | 7,470 | 16,605 |
| Submitted schedule | 9 | 8,946 | 7,640 | 16,586 |

The total falls by 19. The X-memory count falls by 189, and the Z-memory count rises by 170. Counts refer to distinct sets of nine merged fault columns in the specified circuit model. [Board and scoring definition](https://qarena.ai/b/bbdcirc)

The archived replay used Stim 1.16.0 and four simultaneous four-thread searches on a Ryzen 9 9950X3D. Each sector finished in 74–77 seconds. The run used a read-only source directory and disabled network access. [Full verification log](verified.json)

## Reproduce

From this directory on Linux, use Python 3.11 and a C++20 compiler with OpenMP support. Debian's `g++` works. Run the environment setup once.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
```

For a quick check of all four model dimensions, the invalid-schedule control and the brute-force tests, run:

```sh
.venv/bin/python replay.py --smoke
```

For the exhaustive count of all four sectors, run:

```sh
.venv/bin/python replay.py --jobs 4 --threads 4 --report my-run.json
```

`--jobs` controls concurrent memory-basis searches. `--threads` controls CPU threads per search. The comparison checks every weight from one through nine and requires all 2,790 starting columns to be exhausted in each sector. Each basis reports the histogram, search-node counts and elapsed seconds. Nine small cases compare the same counter against brute-force enumeration. They include two independently planted nine-fault failures, as well as cases whose first failure occurs at lower weights.

## Circuit and search

[model.py](model.py) encodes the two cyclic shift polynomials, seven CNOT layers, six noisy cycles and measurement rules from the published board specification. It assigns separate ancillas to all 90 checks, verifies wire contention and X/Z overlap parity, and derives eight independent logical observables over GF(2). Stim constructs the detector-error model in the selected basis. The program merges fault mechanisms only when both the detector and logical signatures agree. Each of the four models has 315 detector rows and 2,790 distinct fault columns. The implementation uses the same noise after gates and during idles, resets and measurements for both schedules. [Board specification](https://qarena.ai/b/bbdcirc) · [Cheng, Guo and Pan, 2026](https://arxiv.org/abs/2611.08247) · [Stim 1.16.0 source at ec941b1](https://github.com/quantumlib/Stim/tree/ec941b15451222a8b78dcdf51a48c3c69cbfc335)

[count.cpp](count.cpp) assigns every minimum failure set to its lowest-index column. A nonzero partial syndrome must be corrected by a remaining column touching a fired detector. The search branches on these columns and forbids earlier siblings in later branches, which gives each minimum set one path. If a proper subset of a minimum logical error had zero syndrome, that subset or its complement would be a smaller logical error. The search may therefore stop when a prefix first reaches zero syndrome.

The last two columns use a hash join followed by an exact 315-bit comparison. A packing of detectors that cannot be hit together gives a lower bound on the remaining number of faults. Additional filters project the detector syndrome onto all rounds combined or onto rounds of matching parity. Every solution satisfies these projected conditions. Hash collisions in these filters only cause extra candidates to be checked. The search uses the full six-round circuit, with no symmetry reduction or extrapolation between round counts.

The independent circuit builder and search were written directly for this package. The public baseline's gate schedule and reported counts are printed by QArena. The original authors' circuit builder was also used for a separate cross-check at commit `b03ec2d4077f287f89f97b5c2c16ce5ce17c2c58`. This package requires no upstream circuit-builder or search-code checkout. QArena runs its own checker for the official verdict. [Baseline report](https://qarena.ai/b/bbdcirc/s/3) · [Original research code at the audited revision](https://github.com/Fanerst/tropidist/tree/b03ec2d4077f287f89f97b5c2c16ce5ce17c2c58) · [QArena verifier](https://qarena.ai/b/bbdcirc/verifier)

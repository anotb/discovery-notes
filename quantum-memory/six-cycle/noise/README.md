# What the six-cycle schedule changes under physical noise

With the same small error probability at every noisy operation, the new BB90 schedule reduces the **leading probability of an undetected logical error by 14.49%**, averaged equally across X and Z memory experiments. An undetected error here means that all 540 detectors stay quiet and at least one of the eight logical readouts is wrong. For either basis, its probability is `C p⁹ + O(p¹⁰)` as the per-operation error probability `p` approaches zero. [Schedule and six-cycle comparison](../README.md) · [Circuit and noise model](https://arxiv.org/abs/2611.08247)

| Six-cycle experiment | Uniform baseline C | New schedule C | Change |
|---|---:|---:|---:|
| X memory | 5,099.057635 | 3,921.639160 | −23.09% |
| Z memory | 1,645.060044 | 1,845.105372 | +12.16% |
| Equal-basis mean | 3,372.058839 | 2,883.372266 | −14.49% |

QArena counts each qualifying set of nine merged fault signatures once. Their physical weights vary. In X memory the number of sets drops from 9,135 to 8,946, and the average contribution to C per set falls from 0.55819 to 0.43837. In Z memory the set count rises from 7,470 to 7,640 and the average contribution rises from 0.22022 to 0.24151. The larger X decrease gives the lower mean. The calculation concerns silent errors in this simulated small-`p` limit. Decoded error rates at a chosen operating point and hardware performance need separate measurements. [QArena scoring definition](https://qarena.ai/b/bbdcirc) · [Published baseline, survey row 2429](https://qarena.ai/b/bbdcirc/s/3)

## Counting the physical events

Each experiment has 6,660 independent noisy locations across six cycles. Preparation and measurement flips have probability `p`. An idle qubit has each of its three nonidentity Paulis with probability `p/3`. After a CNOT, each of the 15 nonidentity two-qubit Paulis has probability `p/15`. We propagate all 56,340 elementary alternatives and record their detector and logical flips. [Paper's circuit builder](https://github.com/Fanerst/tropidist/blob/b03ec2d4077f287f89f97b5c2c16ce5ce17c2c58/papers/bb6_depth7.py) · [Pauli propagation](../../fault_sites.py)

Circuit distance nine excludes any lighter logical failure. Every silent nine-location failure therefore projects to nine distinct nonzero signatures in the 315 memory-basis detectors and eight logical bits. A repeated or zero signature would leave a shorter projected logical failure. For every minimum set the replay checks that the physical locations contributing to its nine signatures are disjoint. This makes the product of the individual location probabilities valid at order nine.

Each projected signature can still flip any of the other 225 detectors. For each of the nine signatures, we group its physical alternatives by those remaining detector bits. We sum only combinations whose bitwise XOR is zero. This restores the full condition that every detector stays quiet. Each coefficient is an integer divided by `15⁹`, with the exact numerator recorded for each basis. [Certificate](certificate.json)

## Replay

Use the Python environment and pinned `tropidist` checkout in the parent directory. Run the replay from `six-cycle/`.

```sh
.venv/bin/python noise/replay.py ./tropidist
```

The replay checks every stored support against the rebuilt Stim detector matrices, reconstructs the elementary fault weights and computes the integer sums two ways. One combines the factors successively. The other splits the nine factors into two groups and joins matching detector syndromes. It also checks the physical fault weights against Stim's detector-error-model rates at `p = 10⁻⁷` and `10⁻⁸`. Add `--recount` to recompute the exhaustive support counts for both schedules using the pinned original search. The default uses the compressed 257 KB support archive. The certificate records the schedule, archive and individual support-table hashes. [Replay program](replay.py) · [Minimum supports](supports.npz)

# A one-cycle decoder comparison for the 90-qubit bicycle code

Two published gate schedules for the [[90,8,10]] quantum memory have the same circuit distance. The one with **more** distinct minimum fault sets has a **12.31% smaller leading decoded-error coefficient** in a single noisy cycle. Both use the same 90 data qubits, 90 ancillas and 540 CNOTs in seven layers. The calculation uses the circuit model and exhaustive fault-set enumerator of Bin Cheng, Naixu Guo and Feng Pan. [Paper, supplementary section 8.1](https://arxiv.org/html/2611.08247v1) · [Upstream code and schedules](https://github.com/Fanerst/tropidist/tree/b03ec2d4077f287f89f97b5c2c16ce5ce17c2c58)

| One noisy cycle | QArena baseline | Selected schedule |
|---|---:|---:|
| CNOT slots for X checks | 1, 3, 5, 6, 0, 2 | 2, 1, 4, 6, 0, 3 |
| CNOT slots for Z checks | 0, 6, 4, 3, 5, 1 | 0, 6, 3, 4, 5, 2 |
| Circuit distance, X and Z | 9, 9 | 9, 9 |
| Distinct minimum fault sets, X + Z | 1,485 + 1,170 | 1,665 + 1,665 |
| Optimal decoded block-error coefficient, multiplying p⁵ | 33,436,408.94 | 29,321,451.40 |
| Silent block-error coefficient, multiplying p⁹ | 77,327.40 | 23,912.25 |

Here p is the physical error probability per noisy circuit operation. The decoder estimates all eight logical measurement bits given the measured syndrome. The decoded block-error probability is the chance it gets one or more bits wrong. We average two separate memory experiments with equal weight, one in the X basis and one in the Z basis. The silent probability counts runs in which the detectors register no error and at least one logical bit flips. Here its leading coefficient falls by 69.08%.

These percentages describe the limit as p approaches zero. The two-schedule comparison does not establish the best decoded schedule, a hardware result, or a gain at any specified operating error rate. At the six cycles used by QArena, the selected schedule has 22,680 minimum fault sets against the baseline’s 16,605, both at distance nine. The six-cycle decoded probabilities remain unmeasured. [QArena rules and reference circuit](https://qarena.ai/b/bbdcirc)

## Counting decoder failures

The silent-error comparison also holds when the relative error rates of gates, idles, and resets/readout vary. Every minimum silent failure of the selected schedule needs at least two CNOT faults. The baseline has a minimum failure from idle noise alone. [Three-channel calculation and exact coefficients](noise_channels.md)

1. We propagate each allowed Pauli fault through the circuit and record its detector and logical flips. One circuit has 1,260 independent noisy locations and 9,540 elementary Pauli alternatives. The model includes data preparation and readout flips, ancilla reset and measurement flips, idle depolarization and CNOT depolarization. Matching detector and logical signatures can be merged by adding their elementary probabilities. The one-cycle circuit has 540 distinct nonzero signatures.
2. At distance nine, an optimal logical decoder corrects every set of at most four faults as p approaches zero. A five-fault explanation can lose to a four-fault explanation with the same syndrome and different logical output. Their union is a weight-nine silent logical set. For a syndrome that first admits conflicting explanations at five faults, the union of two differing explanations is a weight-ten silent logical set. The two halves in either comparison cannot share a signature, because canceling it would give a silent logical set below distance nine.
3. We enumerate all weight-nine and weight-ten silent logical sets and split them into five-fault subsets. We deduplicate subsets and group them by observed syndrome and logical output. When a four-fault explanation exists, its logical class wins. All five-fault explanations of a competing class occur among the weight-nine splits. For the remaining ambiguous syndromes we add the probability mass of each logical class and subtract the largest class from the total. This gives the coefficient for the maximum-likelihood logical decoder, including ties in fault count.
4. A minimum nine-fault set uses distinct physical locations. If two of its signatures could arise at the same location, their product would be an allowed single Pauli at that location, yielding a shorter silent logical set. The same argument excludes shared locations inside a five-fault explanation in a tie-only syndrome, since that would give a four-fault explanation. These properties let us multiply the first-order signature probabilities for each counted subset. The verifier explicitly checks physical locations for every weight-nine set.

Five faults confusable with four account for 4.8% of the baseline coefficient and 3.9% for the selected schedule. Most of the low-noise failures come from competing five-fault explanations. Sections 9.4 and 9.6 of the original study give earlier examples of using low-weight fault sets for decoded-error estimates. [Cheng, Guo and Pan](https://arxiv.org/html/2611.08247v1)

## Reproduce

Run from this directory on Linux with Python 3.11, Git and GCC/G++. The script reconstructs the four circuits from the upstream examples, traces every elementary physical fault, enumerates logical sets and checks the integer numerators for both metrics. The C++ program groups five-fault sets over the full torus. A separate calculation that grouped syndromes by translations gave the same four integers. Both calculations used the authors’ C search to find the logical sets.

```sh
git clone https://github.com/Fanerst/tropidist.git
git -C tropidist checkout b03ec2d4077f287f89f97b5c2c16ce5ce17c2c58
python3 -m venv .venv
.venv/bin/pip install numpy==2.2.6 stim==1.16.0
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 .venv/bin/python verify.py ./tropidist
```

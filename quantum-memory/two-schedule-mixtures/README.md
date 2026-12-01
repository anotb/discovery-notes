# A distance-nine obstruction for nonperiodic mixtures of two BB90 schedules

For each of the 160 published uniform schedules that attain circuit distance nine on the [[90,8,10]] bivariate bicycle code, take the exact six gate ticks at an X check and at a Z check. Choose two such parent schedules. Allow each of the 90 checks independently to take its entire local row from either parent, subject to the circuit's wire and syndrome constraints.

**Result.** Exactly 48 of the 12,720 unordered parent pairs permit gate orders with no translational symmetry on the 15-by-3 data lattice. In each of these 48 families **every legal mixture has circuit distance at most nine** in the published six-cycle noise model. The certificate uses only Z-memory failures, which suffice since the circuit distance is the minimum of the X- and Z-memory distances. Distance eight or lower is compatible with this upper bound.

Each of the 48 pairs has 45 freely choosable binary labels. The family count is therefore 48 × 2⁴⁵ = 1,688,849,860,263,936 **labeled** mask choices. Removing duplicate schedules at the shared uniform endpoints gives **1,688,849,860,263,904 distinct exact-tick schedules** before identifying lattice translations or other circuit symmetries.

Here is how the overlap is resolved. Each nonconstant mask uses both local timing rows in each sector, since each component contains one X and one Z check and both row orders genuinely differ between parents. The pair of unordered sets of X and Z rows is a recoverable signature of the parent pair. The verifier checks that these signatures differ for all 48 families. Nonconstant masks therefore contribute 48 × (2⁴⁵ − 2) = 1,688,849,860,263,840 distinct schedules. The 96 labeled uniform endpoints represent 64 distinct schedules. The count includes periodic members.

Of these schedules, **1,688,849,853,953,760 have no nonidentity translation symmetry**. The 45 components are indexed by their X checks and torus translations permute them regularly. A subgroup of size h fixes 2^(45/h) masks. Subgroup-lattice inclusion-exclusion on C₁₅ × C₃ gives 2⁴⁵ − 4×2¹⁵ + 3×2⁵ − 2⁹ + 4×2³ − 3×2 per family with trivial stabilizer. Dividing the total by 45 gives 37,529,996,754,528 classes under translations alone. The [separate subgroup and GF(2) verifier](independent/README.md) checks the counting and failure certificates by another implementation.

## Replay

Run this command with standard Python 3.10 or newer, offline, from this directory.

```text
python verify.py
```

Expected output:

```text
Uniform parents: 160 unordered pairs: 12720
Pair counts by size of forced translation subgroup: {1: 48, 3: 476, 9: 204, 15: 2544, 45: 9448}
Checked 96 physical nine-fault witnesses for 48 families of 2^45 masks each.
Distinct exact-tick schedules: 1,688,849,860,263,904 (before physical or lattice symmetries).
```

`bb90-uniform.json.gz` contains the published 8,496-row input with its original bytes after decompression. The verifier checks SHA-256 `26d63954b449e2c96b16fa5b3d45631e3e9b6059c96d2ee31656bed370cafd1a`, then takes the 160 rows whose lesser reported sector distance is nine. This calculation uses those published parent distances as input. `faults.json` stores two nine-fault lists for each eligible pair. Parent identifiers are zero-based row indices in the full upstream input. [Pinned input](https://github.com/Fanerst/tropidist/blob/b03ec2d4077f287f89f97b5c2c16ce5ce17c2c58/results/papers3/bb6/bb90_all.json) · [Original paper](https://arxiv.org/abs/2611.08247) · [Benchmark](https://qarena.ai/b/bbdcirc)

## Why the mask enumeration is exact

Number the X checks 0 through 44 and the Z checks 45 through 89. Each row inherits its parent's distinct local gate ticks; no intra-row conflict is possible. Check every pair of rows sharing data. At a common wire, the two CNOTs must use different ticks. For opposite check types, an even number of common data wires must cross in X-before-Z order. These are the pairwise commutation and wire conditions of the syndrome protocol. They are sufficient here because the checks are CSS and any induced X-ancilla-to-Z-ancilla CNOT cancels when its overlap parity is even. The verifier derives the overlaps from the code's six monomials. [Published circuit builder](https://github.com/Fanerst/tropidist/blob/b03ec2d4077f287f89f97b5c2c16ce5ce17c2c58/papers/bb6_depth7.py)

Label the parents 0 and 1. The choices (0,0) and (1,1) pass every pairwise constraint because the parents are legal. Forbidding (1,0) imposes one implication from the first row to the second. Forbidding (0,1) imposes the reverse implication. A legal mask is therefore any labeling closed under the directed edges. Two row labels are equal in every legal mask exactly when their vertices belong to the same strongly connected component. If the components differ, closing one vertex under reachability, or closing the other, supplies a separating labeling.

When the parent gate orders differ in a sector, a translation is forced on that sector's gate-order field precisely if it maps every vertex into its own component. When the two orders are identical the sector imposes no restriction on an order translation, even if the idle ticks differ. Testing all 45 translations gives the histogram above. In each of the 48 pairs with only the identity forced, the graph has 45 components, each containing exactly one X check and one Z check. There are no implications between components. Selecting a single component for label 1 gives an explicitly nonperiodic gate-order field, proving the claimed existence.

## Why two witnesses cover 2⁴⁵ assignments

Fix the value, either 0 or 1, of the component containing X check 0. For each value the certificate specifies physical insertions in the last of the six measurement cycles. All 96 listed failures use X Pauli faults in a Z-memory experiment. One X fault is on the X-check ancilla and eight are on data. The ancilla Pauli propagates onto every data qubit touched later by that ancilla. All data effects, including those injected directly, stay on their data qubits and propagate forward to subsequent Z-check ancilla measurements. The tick value −1 denotes the data idle immediately after ancilla reset and before the first CNOT layer. Other values denote single-qubit errors immediately after the numbered gate layer. A single-qubit Pauli at a participating wire is available as one outcome of the two-qubit gate noise.

The affected data and their arrival ticks depend only on the fixed hook row and the supplied direct fault times. A particular Z-check's measurement parity depends only on these data and that Z-check's own row. For the Z check matched to the fixed X component, the verifier checks the fixed label. For each other Z check it checks both labels independently and requires zero parity under both. Thus every Z-check result stays clean for every completion of the other 44 bits. Earlier rounds are untouched. The verifier also checks that the final data error commutes with all Z checks and lies outside the binary span of the X stabilizers. At least one stored logical observable consequently flips with no detector events.

The compact verifier implements this argument directly using bit arithmetic. During witness generation each of the 96 lists was also replayed on both a compatible uniform schedule and a compatible random mixed schedule using the six-cycle Stim circuit; these example replays alone do not imply universality.

## Scope

The obstruction covers the exact-tick, two-parent families with no forced nonidentity translation of their gate orders. It leaves open the general depth-seven distance-ten question. In particular, three-parent mixtures, checks with newly synthesized orders, and reassignments of ticks after selecting orders are outside the theorem. Families with forced periodicity were classified by the graph; no blanket distance claim for those families is made here. This does not bound the weight-nine failure count used as a leaderboard tiebreak.

The upstream schedule data are distributed under the accompanying MIT license in `LICENSE-input.txt`.

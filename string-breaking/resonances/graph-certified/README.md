# Certified corner connectivity in the 49-link string-breaking circuit

After eight Trotter steps, the chance that an occupied path joins the two charges is at least **67.45%** at star coupling $J_s=4$ and at most **1.22%** at $J_s=2$. Subtracting the exact outward endpoints below gives a guaranteed separation of **66.24 percentage points**. The bounds on the ideal circuit include the errors in the tensor-network trial states and in the numerical evaluation of the certificate.

| Star coupling | Step | Trial bond cap | Lower probability | Upper probability |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 4 | 64 | 0.220687863847 | 0.294016431076 |
| 2 | 8 | 128 | 0 | 0.029544971913 |
| 2 | 8 | 256 | 0.000361512485 | 0.012113512820 |
| 4 | 4 | 64 | 0.517163021291 | 0.607705470187 |
| 4 | 8 | 128 | 0.626402128842 | 0.783355491332 |
| 4 | 8 | 256 | 0.674556309133 | 0.739786145027 |
| 5 | 4 | 128 | 0.830221838853 | 0.851671629582 |
| 5 | 8 | 192 | 0.724009497681 | 0.799292584726 |

The sign of the four-to-eight-step change reverses twice. Write $F(J)=P_8(J)-P_4(J)$, where $P_t$ is corner connectivity after $t$ steps. Subtracting opposite interval endpoints gives

| Coupling | Guaranteed change in probability |
| ---: | ---: |
| $J=2$ | $F(2)\leq -0.208574351027$ |
| $J=4$ | $F(4)\geq +0.066850838946$ |
| $J=5$ | $F(5)\leq -0.030929254127$ |

For real $J$, the finite circuit is a product of gates whose entries are analytic in $J$. Each probability and their difference are therefore continuous. The opposite strict signs prove that $P_8=P_4$ for at least one coupling strictly between 2 and 4 and for a distinct coupling strictly between 4 and 5. The proof establishes existence in the finite circuit. The crossing locations, counts within each interval and multiplicities remain unresolved by these endpoint tests.

The observable includes any route through the lattice, including detours. A snapshot counts once if an occupied path connects opposite corners. The circuit starts with the nine specified staircase edges occupied. It has 49 link qubits, $J_p=h_M=1$, $h_E=4$ and timestep $1/10$. Changing $J_s$ scales precisely the 30 star rotations while preserving their signs and the gate order. This is a statement about the stated finite, noiseless circuit. [QArena reconstruction](https://qarena.ai/b/tnc) · [Experimental paper](https://arxiv.org/abs/2604.07435)

### Why the interval covers the exact circuit

At each commuting layer $U_j$, choose any nonzero trial state $f_j$ represented by a finite matrix product state. Take each stored binary64 entry as its exact complex dyadic value. The simulation's SVD selects these trials. It contributes no assumed accuracy to the proof.

The code encloses all three contractions needed for the normalized ray overlap,

```text
c_j = |<f_j | U_j | f_(j-1)>| / (||f_j|| ||f_(j-1)||).
```

For the very shallow first layer it uses direct 384-bit complex ball arithmetic on every entry. Later layers use classical complex matrix products with explicit local roundoff bounds and 192-bit Arb arithmetic for scalar enclosures. Each Pauli phase is computed as an Arb enclosure of the exponential of the exact imaginary rational $i n/10$. The first trial is the exact basis input. Unitary invariance and the triangle inequality for the Fubini–Study distance therefore bound the angular error of the normalized final trial by $A=\sum_j \arccos(c_j)$. The verifier takes lower bounds on $c_j$ and upper bounds on every angle.

To evaluate the projector on the trial, a deterministic binary decision diagram reads each occupied-link bit in tensor order and tracks connected components of the active vertices. At a cut it merges prefix states only when the decisions for all possible suffixes coincide. There are at most 90 live diagram nodes in the specified order. For each node environment $E$, bit $b$ contributes $A_b^*EA_b$ to its destination. A rejecting branch contributes zero. The terminal scalar equals the unnormalized Born weight summed over all accepted bitstrings.

The frontier retains both charges and every lattice vertex incident to a processed edge and an unprocessed edge. Its partition records which retained vertices are connected by occupied processed edges. A newly encountered vertex begins in a singleton block. On an occupied edge the two blocks merge. Forgetting a vertex after its last incident edge preserves every remaining connection in its block. A whole block with no retained vertex can never reach a future edge or either charge. These updates preserve the partition invariant for every input word. Joined charges stay joined, and the final acceptance decision is exact. The bottom-up reduction identifies states by their ordered pair of successor decisions; induction on the number of unread bits preserves the decision on every suffix. This invariant covers all $2^{49}$ occupations. [Diagram constructor](../../connectivity/transfer.py)

The verified transfer computes the two matrix products per live branch and each destination addition with explicit binary64 roundoff bounds. To bound the effect of a local matrix defect $H$, reshape all exact remaining trial tensors into a suffix matrix $R$. At a given node, acceptance on suffix words is a diagonal zero-one operator $D$. Thus the absolute error contributed to the terminal scalar is bounded by

```text
|tr(H R D R*)| ≤ ||H||_F ||R D R*||_F ≤ ||H||_F ||R||_F ||R||₂ .
```

The stored local tensors need no exact canonicality. Outward bounds for the operator and Frobenius norms of each suffix come from verified oriented Gram matrices of the raw tensor entries. The sum of each site's fresh defects times the remaining suffix bound telescopes to a terminal error bound. The resulting event weight is divided by the separately enclosed squared state norm. The backend assumes IEEE binary64 round-to-nearest operations preserving the sequential dot-product order, the explicit Numba loops compiled with fastmath disabled, and the correctness of FLINT/Arb interval arithmetic. The checker enforces dimension and finite-norm limits. The backend documentation gives the per-product inequality, underflow allowance and suffix Gram proof. [Arithmetic proof](../../certified/README.md) · [Implementation](../../certified/fast.py)

Finally let $q$ be the trial event probability and $p$ the exact probability. Cauchy–Schwarz for the two measurement outcomes implies that the overlap between the unit states is at most $\sqrt{pq}+\sqrt{(1-p)(1-q)}$. Therefore the event angles $\arcsin\sqrt p$ and $\arcsin\sqrt q$ differ by at most $A$. Clip the resulting interval to $[0,\pi/2]$ and square its sine. Every endpoint in the JSON is an outward integer multiple of $10^{-12}$.

### Replay and controls

Run these commands from this directory within the string-breaking source tree, with [uv](https://docs.astral.sh/uv/) installed. The scripts specify the Python and package versions.

```sh
uv run --python 3.12 --script control.py
uv run --python 3.12 --script replay.py
uv run --python 3.12 --script compare.py --star 2 --steps 8 --cap 128
uv run --python 3.12 --script compare.py --star 4 --steps 8 --cap 128
```

On an AMD Ryzen 9 9950X3D with one CPU thread, the two eight-step cap-128 calculations took 81.79 and 76.82 seconds. Each call regenerates the exact trial tensors and computes its own enclosure. Different SVD implementations can produce different trials and different valid endpoints. Each record includes a SHA-256 digest of all those tensors, the state-angle bounds, and the rounded interval for the final trial's probability. The verifier checks SHA-256 of the original circuit (`0527cb5090dd5420a6169f0fc7b34394f0aac0c7aac686534ba9847ad7538541`) and physical-link order (`4c3b2ec6630e4616a9691bdbc63b3412be63d3d29e917c35cdd0057348b59e9b`) before generating trials.

The separate control rebuilds the raw CNOT block's action on each of the 49 binary basis directions, checks star supports and charge signs, checks every ordering inversion commutes, and matches each of the 15 retained eight-step X/Z layer multisets. The initial Z layer acts as a global phase on the basis input. The terminal Z layer commutes with the diagonal measurement. The graph decision is separately compared with ordinary breadth-first search on every occupation mask of two small grids in three edge orders, and on 1,076 selected full-size masks. Three noncanonical complex dyadic trial states on a seven-edge graph are compared with dense integer amplitude evaluation on all 128 words.

An additional full-grid contraction follows the 49 layers of the decision diagram backwards in direct 192-bit complex ball arithmetic. On a one-step cap-6 trial it encloses the unnormalized event weight at 0.910655396004723762250741848892187166957349863535197535 with an absolute radius below $4\times10^{-55}$. The forward error-bounded transfer contains that entire ball.

A separate graph-minor verifier establishes Boolean equivalence on every one of the $2^{49}$ words. It counts exactly 74,568,672,196,498 connecting words, providing a full-lattice positive control on the symmetric product state. [Independent Boolean and contraction audit](../graph-audit/)

The default replay regenerates six trial-state sequences, recomputes every bound, and checks both strict sign changes with integer arithmetic. Its most expensive case takes about four minutes on one CPU thread. For a standard-library-only check of the saved endpoint arithmetic, run `python replay.py --archived`.

To reproduce the strongest bounds in the table, use `uv run --python 3.12 --script replay.py --strong`. It substitutes the two cap-256 eight-step runs, which took 582 and 492 seconds. The shorter default replay already guarantees more than 59.68 percentage points of separation and both crossings. `python replay.py --strong --archived` checks all three strongest endpoint differences directly from the saved integers.

For a shorter test, run `uv run --python 3.12 --script replay.py --quick`. Two cap-32 calculations took about three seconds each after setup and gave $P_8(2)\leq0.276993210705$ and $P_8(4)\geq0.285188524215$. Even this small run certifies that increasing the coupling from 2 to 4 increases eight-step connectivity by over 0.81 percentage points.

# Bounding the four-step probability

For QArena’s 49-link circuit, the four-step probability falls between **0.06185 and 0.06230** under the analytical error bound evaluated below. The interval controls the error from truncating the matrix-product states. Its numerical evaluation uses ordinary double precision. We have not certified the endpoints with directed rounding. [Circuit and probability definition](../README.md) · [QArena’s circuit description](https://qarena.ai/b/tnc)

| Maximum bond dimension | Steps | Forward projector weight | Adjoint correction | Calculated interval |
|---|---:|---:|---:|---|
| 24 | 2 | 0.50624154 | −0.00001257 | [0.50588171, 0.50784793] |
| 128 | 4 | 0.06187583 | −0.00000089 | [0.06185288, 0.06229746] |

The two-step interval contains QArena’s published 0.506267 control. Both runs use the same forward simulator as the main estimate. This check adds a backwards calculation and contracts each full circuit layer independently of the gate-by-gate compression. [Two-step output](two-step-control.json) · [Four-step output](four-step.json)

## Where the interval comes from

Write the seven layers as $U_1,\ldots,U_7$ in time order. Gates within each layer commute. Let $f_j$ be the stored approximate state after layer $j$, with $f_0$ exactly the input. Each local residual is $r_j=U_j f_{j-1}-f_j$. Bound its norm by $a_j$. The final exact state $\psi$ satisfies $\|\psi-f_7\|\le E=\sum_j a_j$ by telescoping and unitarity.

Let $P$ project onto all nine string links occupied. Begin a backwards calculation at $h_7=P f_7$ and store approximate adjoint states $h_j$. If $b_j$ bounds $\|U_j^\dagger h_j-h_{j-1}\|$, then $D_j=\sum_{k>j} b_k$ bounds the error in the backwards state at layer $j$.

Set $L=\langle f_7,P f_7\rangle+2\operatorname{Re}\sum_j\langle h_j,r_j\rangle$ and $B=2\sum_j a_jD_j$. In exact arithmetic the probability obeys

$$
L-B\ \le\ \langle\psi,P\psi\rangle\ \le\ L+B+E^2.
$$

To see this, expand the probability around $f_7$. Moving the exact adjoint through each layer expresses the linear term as a sum over $r_j$. Replacing each exact adjoint by $h_j$ changes the sum by at most $B$. The remaining quadratic term is $\|P(\psi-f_7)\|^2$, between zero and $E^2$. For four steps, $L=0.06187493906$, $B=0.00002205372$ and $E=0.02001148$.

Each full-layer residual norm follows from two MPS norms and the mixed overlap $\langle f_j,U_j f_{j-1}\rangle$. The overlap routine tracks the parities of phase operators that cross each cut of the qubit chain. For an X layer it first changes the physical basis with Hadamards. It also computes $\langle h_j,r_j\rangle$ and the backwards residual norms. A dense five-qubit control checks both forward and inverse phase layers and complex overlaps.

The code takes the smaller of the full-layer residual estimate and the sum of discarded norms from individual gates. It adds $5\times10^{-12}$ to the calculated squared layer residual before taking the square root, adds $2\times10^{-9}$ to the gatewise bound, and pads the final probability endpoints by $5\times10^{-9}$. These are numerical safeguards. They do not establish a worst-case error for the floating-point contractions, QR factorizations or SVDs.

## Replay

From this directory, the following command runs the dense control, the two-step comparison and the four-step calculation on one CPU thread. The four-step run took about 85 seconds on the original host.

```sh
uv run --python 3.13 replay.py
```

The optional `--output filename.json` saves the four-step result. The rows in each output give the layer index (starting at zero and listed backwards), the forward residual bound, the backwards residual bound and the real part of the linear overlap for that layer. The code skips the backwards transition before the first layer because it contributes to no $D_j$.

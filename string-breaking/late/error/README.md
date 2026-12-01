# Error checks for the original nine-link staircase

At step six, the probability that all nine original links are occupied is **between 413 and 499 per million** under the analytical truncation bound evaluated here. At step eight a separate calculation puts the probability **above 3.24 per million**. The eight-step lower bound leaves room around the estimate of 9.6 per million. Both calculations use the first-resonance, noiseless 49-link reconstruction, with unrestricted occupations on the other 40 links. [Circuit and late-time estimates](../README.md)

| Steps | Numerical result | Check |
|---:|---:|---|
| 2 | 0.50626726850 | Published control rounds to 0.506267 |
| 6 | Corrected estimate 0.00042788963 | Calculated interval [0.0004136201, 0.0004985762] |
| 8 | Witness amplitude 0.00252663235 | Amplitude error radius 0.00072576959 gives a probability lower bound of 0.00000324310 |

These are analytical bounds for the tensor truncations, evaluated in complex128 arithmetic. The numerical safeguards in the code do not certify worst-case roundoff. Both methods share the forward MPS implementation with the main estimate. [Two-step calculation](two-step-control.json) · [Six-step calculation](six-step.json) · [Eight-step witness](eight-step-witness.json)

## Six steps

We move the nine-link measurement backwards through the final gates, representing the resulting operator as a matrix-product operator. Rotations that commute with every possible Pauli term cancel. In the earliest of the three included layers, seven commuting rotations are handled by the forward calculation to keep the measurement operator compact. Its maximum bond dimension is 68. Each retained gate acts unitarily on operator space. Summed discarded Frobenius norms, converted to the original operator normalization, bound the operator-norm error. The resulting allowance, including numerical padding, is $1.03\times10^{-8}$.

Let $O$ be the exact projector at this cut, $f$ the approximate forward state, and $q$ a backwards MPS approximating $Of$. The squared mismatch is $\langle f,Of\rangle+\|q\|^2-2\operatorname{Re}\langle q,Of\rangle$, since $O^2=O$. We evaluate both mixed matrix elements with the independently constructed operator and include its error in each. This gives an initial backwards error bound without assuming that the backwards MPS compressions were accurate.

We then apply the earlier adjoint identity to the remaining forward layers. Here the corrected estimate is 0.0004278896292, the linear error allowance is 0.0000142694866, and the forward state error bound is 0.0075111254. The squared forward error enters only the upper endpoint because $O$ is a projector. [Derivation of the adjoint inequality](../../adjoint/README.md)

## Eight steps

Any normalized vector $w$ supported on the nine-link event gives $\Pr(P)\ge|\langle w,\psi\rangle|^2$ by Cauchy–Schwarz. We use the approximate output to choose a product-state witness, enforce all nine occupations again, and normalize the result. This makes the lower bound valid for the chosen witness regardless of how well it represents the full conditional state.

For a forward residual $r_j=U_j f_{j-1}-f_j$, let $a_j$ bound its norm. Start the backwards calculation at $h_N=w$ and let $D_j$ be the sum of its subsequent backwards residual bounds. The exact complex amplitude lies in a disk centered at $\langle w,f_N\rangle+\sum_j\langle h_j,r_j\rangle$ with radius $\sum_j a_jD_j$. The disk excludes zero at bond dimension 128. Subtracting the radius from the center’s magnitude and squaring gives the reported lower bound. The calculation establishes no corresponding tight upper bound at step eight.

## Replay

From this directory, `uv run --python 3.13 replay.py` checks a complex matrix element against a dense five-qubit circuit and reproduces the two-step control. The two longer runs use one CPU thread each.

```sh
uv run --python 3.13 replay.py --run six
uv run --python 3.13 replay.py --run eight
```

On the original host, six steps took about 4½ minutes and the eight-step witness took about 2¾ minutes. The script checks the SHA-256 of the frozen QArena four-step input and repeats its ordered step to obtain the six- and eight-step circuits. The check concerns the specified reconstruction. [QArena gate conventions and controls](https://qarena.ai/b/tnc)

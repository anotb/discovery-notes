# Corner-connectivity sign changes across the star-coupling period

The direction of the four-to-eight-step change in corner connectivity reverses at least **six times** as the signed star coupling $J$ traverses the interval $[0,5\pi]$. There is a sign-changing zero in each of the open intervals $(0,2)$, $(2,4)$, $(4,5)$, $(5,8)$, $(8,14)$ and $(14,5\pi)$. The following outward limits cover both tensor-network truncation and roundoff.

| $J$ | Guaranteed interval for $P_8(J)-P_4(J)$ |
| ---: | ---: |
| 0 | [0.241490759841, 0.292419292575] |
| 2 | [−0.293654918591, −0.208574351027] |
| 4 | [0.066850838946, 0.222623123736] |
| 5 | [−0.127662131901, −0.030929254127] |
| 8 | [0.015926097898, 0.076011675390] |
| 14 | [−0.763551801875, −0.013647244537] |
| $5\pi$ | Same as $J=0$ by the circuit identity below |

Let $P_t(J)$ be the probability of an occupied path between the two corner charges after $t$ steps in the finite 49-link reconstruction, with star coupling $J$, $J_p=h_M=1$, $h_E=4$ and step size $1/10$. Define $F(J)=P_8(J)-P_4(J)$. The same proof-backed connectivity projector and roundoff bounds used for $J=2,4,5$ give the additional endpoint enclosures in this folder. [Connectivity certificate](../graph-certified/)

### Period and sign changes

The graph measurement is diagonal and the initial state is a computational-basis state. The boundary diagonal layers therefore have no effect on a measurement probability. Every remaining diagonal layer contains all 30 signed stars. Each vertex star $S_v$ is the product of $Z$ on its incident edges. Its sign $s_v$ is negative at the two charges and positive elsewhere. As each link is incident to exactly two vertices,

$$\prod_v s_v S_v=I.$$

Increasing $J$ by $5\pi$ multiplies the $v$th rotation by $i s_v S_v$, so the whole commuting diagonal layer acquires the scalar $i^{30}=-1$. Hence $P_t(J+5\pi)=P_t(J)$ and $F(5\pi)=F(0)$. This is a period of the specified probabilities.

On any basis word the number of negative signed-star eigenvalues is even. Their sum is $30-4k$ for an integer $0\leq k\leq15$. Up to a scalar phase, a diagonal layer is consequently a matrix polynomial of degree at most 15 in $z=\exp(-2iJ/5)$. Eight steps have seven interior diagonal layers. Thus $F$ is a real trigonometric polynomial of degree at most 105 in the angle $2J/5$. Opposite strict signs at the endpoints of an interval imply at least one sign-changing zero in its interior.

### Reproduce the new checks

```sh
uv run --python 3.12 --script gates.py
uv run --python 3.12 --script compare.py --star 0 --cap 96 --output my-js0.json
uv run --python 3.12 --script compare.py --star 8 --cap 192 --output my-js8.json
uv run --python 3.12 --script compare.py --star 14 --steps 4 --cap 128 --output my-js14-t4.json
uv run --python 3.12 --script compare.py --star 14 --cap 192 --output my-js14-t8.json
python signs.py
```

The gate control traces the raw CNOT sandwiches at $J=0,8,14$, verifies all 30 signed incident-edge supports, checks the scalar acquired by the full interior layer, and confirms that every gate reordering inversion commutes. At $J=0$ the numerical checker omits the rotations by an exactly zero angle. Each numerical run uses one thread and treats its generated binary64 trial tensors as exact dyadics. An eight-step run encloses the normalized probabilities at both steps 4 and 8. A trial digest and separate total state-angle bound are recorded at each checkpoint. The endpoint arithmetic uses integer multiples of $10^{-12}$.

The $J=0$ and $J=8$ runs took 19 and 234 seconds, respectively. The $J=14$ witness combines a four-step cap-128 certificate and an eight-step cap-192 certificate produced independently with the original graph checker and an extended integer argument range. Its eight-step replay took 215 seconds. The three original cases use the adjacent graph certificate. The model describes the finite noiseless reconstruction. The proof gives a lower bound on the number of crossings and does not determine the smallest positive period or the location of a zero within each bracket.

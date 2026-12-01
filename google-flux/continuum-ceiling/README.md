# A flux path more likely after nine circuit steps than at any Hamiltonian time

In the ideal 17-link Z₂ gauge model used by Cochran et al., start with the paper's vacuum preparation and ask whether two specified boundary vertices belong to the same connected component of occupied electric flux. The ReCirq circuit gives this event a probability of **1.43820352%** after nine steps. Under continuous evolution by the target Hamiltonian, the **supremum over all times is 0.00223523704%**. The circuit probability is **643.42 times** that supremum. Even its smallest nonzero sampled value, at step six, exceeds the supremum by a factor of 128.95. These numbers compare two noiseless evolutions of the same initial state and observable.

The model is the Fig. 5b,c vacuum arm at electric field $h_E=1.4$, matter coupling $\lambda=0$, and $J_E=J_M=1$. One digital step has duration 0.3 and uses the published ReCirq gate order. The observable asks about vertices 2 and 32 in the Zenodo indexing. A measured one denotes an occupied link. The six plaquette flips generate 64 electric-basis configurations from the zero-flux word. Every vertex has even degree, so occupied links form closed flux. In 27 of these configurations the marked vertices are connected; a connection can pass through touching cycles. The calculation concerns an ideal circuit. The hardware frequencies are available separately. [Paper and supplement, particularly Figs. S8–S10](https://arxiv.org/pdf/2409.17142v2) · [Pinned ReCirq gate code](https://github.com/quantumlib/ReCirq/blob/e9f8b5aea594e4f32889696a7907bbde7bb6bf71/recirq/lattice_gauge/lattice_gauge_experiment.py#L354) · [State preparation in the notebook](https://github.com/quantumlib/ReCirq/blob/e9f8b5aea594e4f32889696a7907bbde7bb6bf71/docs/lattice_gauge/lattice_gauge.ipynb) · [Data release](https://doi.org/10.5281/zenodo.15008487) · [Shot analysis](../README.md)

| Circuit step | Nominal time | Ideal path probability | Ratio to continuous supremum |
|---:|---:|---:|---:|
| 0 | 0.0 | 0.000399% | 0.18 |
| 1 | 0.3 | 0.573410% | 256.53 |
| 2 | 0.6 | 0.368323% | 164.78 |
| 3 | 0.9 | 0.582166% | 260.45 |
| 4 | 1.2 | 0.777527% | 347.85 |
| 5 | 1.5 | 1.201562% | 537.55 |
| 6 | 1.8 | 0.288255% | 128.96 |
| 7 | 2.1 | 0.796793% | 356.47 |
| 8 | 2.4 | 1.292458% | 578.22 |
| 9 | 2.7 | 1.438204% | 643.42 |

![Probability of connecting the two marked sites under exact continuous evolution and at the nine digital snapshots, on a logarithmic scale.](continuum-ceiling.png)

At the same final time of 2.7, **37 equal steps** are needed before this particular circuit order first brings the probability below the Hamiltonian's all-time ceiling. The checker encloses the probability for every step count from 1 through 37. Falling below a ceiling is a weaker test than reproducing the probability at time 2.7. [Step-count check](steps.py) · [Figure source](plot.py)

The authors had already studied Trotter errors and the closeness of their starting state to the ground state. The comparison here concerns a specific graph event and the sharp bound on its probability for this finite model. [Independent graph and gate audit](independent/) · [Shorter ground-state bound with rational arithmetic](check_ground/) · [Independent algebra check](algebra/)

## Reproduce it

```sh
uv run --no-project --with python-flint==0.9.0 python certify.py
uv run --no-project --with python-flint==0.9.0 python steps.py
```

Run this command from this directory without Python's `-O` flag. The [verifier](certify.py) constructs the lattice, integer Hamiltonian and event directly. It uses FLINT integer polynomials and 768-bit Arb real/complex intervals. There are no input datasets or numerical tuning parameters to supply. Integer endpoints in its output are multiplied by the listed power of ten. [FLINT/Arb documentation](https://flintlib.org/doc/arb.html)

## Circuit and state

Index basis states by the subset $S$ of the six plaquettes flipped from the empty configuration. Let $w(S)$ be their boundary, formed by XOR of their four-link masks. The WALA amplitude of this state is $r^{|S|}/(1+r^2)^3$, where $r=\tan(\theta/2)$. Using the notebook's finite-grid energy call gives the unique root on $(0,1)$ of $15r^4-70r^3+168r-15=0$. In radians, $\theta=0.1786820289191329\ldots$. This fixes the mathematical initial state independently of floating-point optimization.

After removing the constant star energy, write $K=-5H$. Its integer diagonal is $7(17-2|w(S)|)$, and its off-diagonal entry between two subsets differing by one plaquette is 5. At each digital step the verifier applies the six commuting rotations $\cos(0.3)I+i\sin(0.3)B_p$, then the diagonal field phase. The final probability is the sum of 27 squared complex interval amplitudes.

The source notebook numerically minimizes the energy. Over the entire angle interval **[0.178681, 0.178683] radians**, which includes the notebook's numerical angle, the continuous supremum stays below **0.002236119%**, and the nine-step digital probability stays above **1.4380775%**. The ratio remains **greater than 643**. Every nonzero sampled step remains more than 128 times the continuum ceiling. The angle-window bound uses interval evaluation of the spectral certificate and the trace distance between two normalized WALA states. Their overlap is $\cos((\theta-\theta')/2)^6$.

## Why the ceiling holds at every time

1. The integer characteristic polynomial of $K$ has four distinct irreducible factors, of degrees 12, 12, 16 and 24. Let $p$ be the factor of degree 24. The code verifies $p(K)E=0$ exactly, where the seven columns of $E$ are the indicators of subsets with zero through six flipped plaquettes. Every WALA state lies in their span. Only the 24 eigenvalues of this factor can contribute.
2. For each isolated real root $\alpha_j$ of $p$, the spectral projector on this supported space acts as $Q(\alpha_j)/p'(\alpha_j)$, where $Q(z)=(p(z)I-p(K))/(zI-K)$. Polynomial division here is an exact recurrence on the seven integer columns. Let $c_j$ be that projected initial vector restricted to the 27 configurations satisfying the path event. Define $G_{jk}=c_j^\mathsf{T} c_k$. At time $t$ the probability equals $z^*Gz$ for phases $z_j=\exp(i\alpha_j t/5)$, up to a common phase.
3. Relax time evolution to arbitrary phases $|z_j|=1$. The simple inequality $z^*Gz\leq\sum_{jk}|G_{jk}|$ already proves a ceiling of **0.002264045%** at the exact angle. For the sharp value, take the 24 signs $s_j$ listed in the verifier, in increasing eigenvalue order, and put $d_j=s_j(Gs)_j$. The matrix $L=\operatorname{diag}(d)-G$ satisfies $Ls=0$ by construction. Interval LDLᵀ elimination verifies 23 strictly positive pivots in its leading 23-by-23 minor. Since the last entry of $s$ is nonzero, this certifies $L\succeq 0$ and $\ker L=\operatorname{span}(s)$. Therefore $z^*Gz\leq\sum_j d_j=s^\mathsf{T}Gs$ for arbitrary phases, with equality at $z=s$. The verified enclosure of this probability lies strictly between **0.000022352370406610835819** and **0.000022352370406610835820**.

## Why it is the supremum

The reduction of $p$ modulo 31 is irreducible. Modulo 233 it splits into $x+82$ and an irreducible polynomial of degree 23. The verifier checks both finite-field witnesses. Thus $p$ is irreducible over the rationals, and Dedekind's cycle-type theorem puts a 23-cycle in its Galois group. The group acts transitively on the 24 roots. The 23-cycle is transitive on the other roots while fixing one; conjugacy gives this property for the stabilizer of any root. [Dedekind's theorem](https://kconrad.math.uconn.edu/blurbs/gradnumthy/galois-Q-factor-mod-p.pdf)

Suppose the roots have a rational relation $\sum_j a_j\alpha_j=0$ with $\sum_j a_j=0$ and some $a_i\ne0$. Averaging the relation over the subgroup that fixes $\alpha_i$ gives coefficient $a_i$ at $i$ and $-a_i/23$ everywhere else. This would make $\alpha_i$ the mean of all roots. That mean is rational, so transitivity forces every root to equal the same mean, contradicting distinctness. Hence the 23 differences $\alpha_j-\alpha_{24}$ are linearly independent over the rationals.

By the continuous-time Kronecker theorem, the 23 relative phases are dense in the 23-dimensional torus. The time evolution can approach the maximizing signs arbitrarily closely, proving that the phase maximum is the infinite-time supremum. It is never attained at a finite time. Equality would require all relative phases to be signs, forcing the ratio of two nonzero eigenvalue gaps to be rational at any nonzero time. At time zero the nonconstant maximizing signs also differ from the actual phases. The proof establishes arbitrarily close approach without estimating a recurrence time. [Linear flows on the torus, §5.1](https://www.ma.imperial.ac.uk/~jswlamb/M345PA46/A%20First%20Course%20in%20Dynamics_%20With%20a%20Panorama%20of%20Recent%20Developments%20-%20Boris%20Hasselblatt.pdf#page=156)

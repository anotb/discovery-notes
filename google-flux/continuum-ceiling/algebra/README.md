# Why the continuous-time ceiling is the supremum

For the ideal 64-state model and the specified preparation angle, the path probability approaches the phase optimum arbitrarily closely. It reaches that value at no finite time. The [interval certificate](../certify.py) encloses the supremum between `0.000022352370406610835819` and `0.000022352370406610835820`.

## Independent spectral check

Represent a configuration by a subset `S` of the 3×2 rectangle of plaquettes. Its number of occupied edges equals four times the number of selected plaquettes minus twice the number of side-adjacent selected pairs. In the integer matrix `K = −5H`, up to an irrelevant scalar shift, the diagonal is `7·(17−2·occupied_edges)`. Each single-plaquette flip has off-diagonal entry 5.

The two rectangle reflections partition the 64 states into 24 orbits. The initial state has constant amplitude on each orbit because its amplitudes depend only on the number of selected plaquettes. The Hamiltonian preserves that subspace. The checker computes its 24×24 quotient directly, checking that every representative in each orbit gives the same row. Newton's identities give the characteristic polynomial `p` from traces of integer matrix powers. Its trace is 56. The quotient is a restriction of a real symmetric operator, so its eigenvalues are real. [Standard-library checker](check.py) · [Exact polynomial, coefficients listed constant first](quotient.json)

Run `python check.py` from this directory. It confirms that `p` is irreducible modulo 31 and that modulo 233 it has the distinct factors `x+82` and an irreducible degree-23 polynomial. The first fact implies irreducibility over the rationals and transitivity of the Galois group on the 24 roots. The second gives a 23-cycle by Dedekind's factorization theorem. The stabilizer of its fixed root acts transitively on the other 23 roots. Conjugating gives the same property at every root. [Dedekind's theorem and proof](https://kconrad.math.uconn.edu/blurbs/gradnumthy/galois-Q-factor-mod-p.pdf)

## From the roots to physical time

Write the 24 roots as `λᵢ`. If a rational relation `Σ aᵢλᵢ = 0` has `Σ aᵢ = 0` and some `aⱼ ≠ 0`, average it over the stabilizer of root `j`. The resulting equality is `23λⱼ = Σᵢ≠ⱼ λᵢ`. This makes `λⱼ = 56/24` rational, contradicting irreducibility. Thus all 23 gaps `λᵢ−λ₁`, `i>1`, are rationally independent.

The positive-time relative phases `exp(it(λᵢ−λ₁)/5)` are therefore dense in the 23-dimensional torus. For instance, the time average of every nonconstant Fourier character tends to zero because its frequency is a nonzero integer combination of the gaps. The path probability is continuous in these phases, so its time supremum equals its maximum on the torus. This argument gives no estimate of a time required to approach the optimum.

The interval certificate provides a mixed sign vector `s` attaining that torus maximum. Its dual slack matrix is positive semidefinite, annihilates `s`, and has a positive-definite 23×23 principal submatrix. Equality requires the phase vector to lie in the resulting one-dimensional nullspace. At time zero all phases are equal. At any other finite time, matching three equal signs in `s` would force the corresponding two nonzero gaps to have rational ratio. Gap independence excludes this. The supremum is approached only along sequences of unbounded times.

The same supremum holds when **the exact Hamiltonian** is sampled at times `nδ` for any fixed nonzero algebraic step `δ`, including `3/10`. A discrete obstruction would require `(δ/5) Σ mᵢ(λᵢ−λ₁) = 2πk` with integers `mᵢ,k`, some `mᵢ ≠ 0`. The left side is algebraic. Transcendence of π forces `k=0`, and independence then gives a contradiction. This corollary concerns exact evolution sampled on a grid. The digital product formula has its own evolution operator.

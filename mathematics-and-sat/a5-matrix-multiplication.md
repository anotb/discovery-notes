# 4×4 complex matrix multiplication under standard $A_5$ symmetry needs at least 48 terms

Strassen's 1969 algorithm multiplies two 4×4 matrices in 49 products. Over $\mathbb{F}_2$, AlphaTensor lowered that count to 47. Over $\mathbb{C}$, AlphaEvolve reached 48, and Dumas, Pernet and Sedoglavic gave rational 48-product formulas. Whether 47 products suffice over $\mathbb{C}$ remains open.

Because unconstrained search over rank-47 decompositions is vast, symmetric families are a primary place researchers search. For 4×4 multiplication, Grochow and Moore (2016) singled out the alternating group $A_5$ acting through its standard four-dimensional irreducible representation $V = \{x \in \mathbb{C}^5 : \sum x_i = 0\}$ as the natural classical symmetry group, and exhibited an $A_5$-invariant decomposition of length 61.

## What changed

We prove that every exact $A_5$-invariant decomposition of the 4×4 matrix multiplication tensor $M_{\langle 4 \rangle} \in \operatorname{End}(V)^{\otimes 3}$ over $\mathbb{C}$ under simultaneous conjugation through the standard four-dimensional representation has **at least 48 terms**, counted with multiplicity, with matrix factors of arbitrary rank.

In this model, $A_5$ permutes the multiset of nonzero simple tensors $A_t \otimes B_t \otimes C_t$ exactly. By averaging coefficients, the same lower bound excludes decompositions whose set of simple-tensor lines is invariant (in particular, no globally minimal decomposition of rank $\le 47$ can have an $A_5$-invariant set of lines under this action). If a 47-product complex algorithm exists, it cannot live in this standard $A_5$ symmetry family.

## How the proof works

The proof closes every orbit configuration through length 47 in stages:

1. **Exact characteristic-zero census.** Working inside the 69-dimensional invariant space $(\operatorname{End}(V)^{\otimes 3})^{A_5}$ over $\mathbb{Q}$ and $\mathbb{Q}(\zeta_3, \zeta_5)$ reduces 7,897,622 normalized non-30 stabilizer-character multisets through length 47 to 3,135 exact-span survivors.
2. **All 30-orbits excluded through length 47.** Mixed-sign 30-orbits are ruled out by invariant-kernel residual alternation and double central projection onto a four-parameter matrix pencil; all-positive 30-orbits reduce via a 67-dimensional quotient to two canonical unit-ideal systems.
3. **Eliminating non-20 survivors.** Seed-preserving hybrid relaxations produce explicit Nullstellensatz certificates for all 813 survivors without a 20-orbit or 30-orbit, forcing every hypothetical decomposition of length $\le 47$ to contain a 20-orbit.
4. **Structural family obstructions and closing frontier.** Length-unrestricted family theorems, including a projected $V_4$ matrix-pencil argument, a trace-frame argument, a seven-cubic contradiction, two $C_5$-span obstructions and an integer polynomial identity for two $C_3$ orbits, together with four disjoint closing families exhaust the remaining 624 configurations (72 two-$C_5$, 150 $C_5$–$V_4$–$C_3$, 246 small-orbit and 156 two-$C_3$ cases).

## Proof scope and verification boundary

This is a **complete computer-assisted proof**, verified by exact characteristic-zero linear algebra, explicit Nullstellensatz identities, and 29 canonical characteristic-zero unit-ideal computations in Singular independently corroborated by `msolve`. Twenty-one polynomial-core files are checked in Lean 4, and a separate 96-module Lean 4 supplement proves the mixed-sign 30-orbit obstruction directly from the tensor equation.

The bound applies to simultaneous conjugation through the standard four-dimensional representation. The unrestricted 47-product question and the existence of a 48-product decomposition with this symmetry remain open. The complete proof uses the exact computer-algebra checks described above; its Lean developments verify the polynomial cores and the mixed-sign 30-orbit theorem.

Earlier partial exclusions on specific $A_5$ orbit budgets were reported by Cloudroom (2026) and Chen (2026); full citations and provenance appear in the paper and repository.

## Connection to our earlier matrix-multiplication experiment

This repository also contains an earlier note on [the numerical stability of 48-product 4×4 algorithms](../matrix-multiplication/alphaevolve-stability/), which constructs a recursive schedule over rational 48-product formulas (building on AlphaEvolve, Dumas–Pernet–Sedoglavic and Chen) to lower the floating-point error-growth factor at 16×16 and larger sizes. That experiment studies numerical accuracy of known 48-product schemes; the $A_5$ theorem here studies exact algebraic impossibility below 48 terms under symmetry.

## Primary sources

- [Repository and v0.4.0 release](https://github.com/anotb/a5-matrix-multiplication-obstructions/releases/tag/v0.4.0) ([GitHub repository](https://github.com/anotb/a5-matrix-multiplication-obstructions))
- [Research paper (PDF)](https://github.com/anotb/a5-matrix-multiplication-obstructions/blob/main/paper/a5-paper.pdf)
- [Model, census and complete proof assembly](https://github.com/anotb/a5-matrix-multiplication-obstructions/blob/main/docs/proofs.md)

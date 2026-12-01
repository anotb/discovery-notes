# Water in the five-up, five-down electron sector needs 30–32 local Pauli settings

For the archived 14-qubit water Hamiltonian in its original Jordan–Wigner ordering, **32 settings cover all 1,857 nonconstant source terms, and 29 settings cannot suffice**. Each source term may individually be replaced by a Pauli word with the same matrix elements, up to an overall sign, inside the fixed five-up, five-down electron sector. A setting still chooses X, Y or Z on each qubit. The exact minimum remains one of 30, 31 and 32. [32 settings](upper.json) · [Original Hamiltonian](https://arxiv.org/abs/1701.08213) · [Ordered Pauli support](../../inputs/H2OJW.txt)

From this directory, run the following command with Python 3.10 or newer and NumPy. The complete check took four seconds on the reference workstation. It uses integer arithmetic and reads the included source support.

```sh
python verify.py
```

## Which replacements are valid?

Write a Pauli word as flip and phase masks `(x,z)`. Acting on computational basis state `b` takes it to `b XOR x`, with sign determined by `z·b` and a fixed Pauli phase. For each flip mask the checker enumerates the sector occupations for which both endpoints belong to the sector. Every source flip mask has at least one such transition. Words with different flip masks have disjoint nonzero matrix entries. For a fixed flip mask, two phase masks differ by a constant character precisely when their difference is orthogonal over the binary field to every difference between these occupations. Hermiticity makes the resulting relative phase a sign.

The verifier constructs the full orthogonal space. Inside each spin block, the sites flipped by `x` have exactly half their occupations filled, and the other sites contain the remaining electrons. On a nontrivial fixed-weight bucket, a character is constant exactly when it toggles all or none of the sites. In an empty or fully occupied bucket every toggle is constant. The verifier checks these generators on every transition and checks their dimension by binary elimination. This gives **750 nonconstant signed equivalence classes**. An overall sign can be applied in classical postprocessing.

## Lower bound

The verifier calculates which bases cover each projected class by generating all compatible product settings from its minimal Pauli representatives. It checks the incidence entries for 67,962 retained settings. For every one of the 4,782,969 possible product settings, it verifies that a retained setting covers every class the original setting covers. Thus each member of a hypothetical 29-setting cover can be replaced by a retained setting. [Retained settings and coverage](settings.bin.gz) · [Dominance assignments](dominating.bin.gz)

At each proof node, the remaining classes receive nonnegative integer weights. Let their total be W, let C be the maximum total a permitted setting can cover, and let `k` be the number of settings available. A node closes immediately when `W > kC`. A proposed setting with weight less than `W − (k−1)C` can also be eliminated, because even adding `k−1` settings at capacity C would leave some weight uncovered. After these eliminations, the checker branches on a required class and tries every surviving setting that covers it. The root has 40 such choices. The proof closes every branch in 180 integer pricing checks. [Integer proof](lower.json.gz) · [Verifier](verify.py)

The upper and lower bounds apply to independent signed-Pauli substitutions and term-by-term coverage on the specified spin sector. They measure distinct local settings. Shot counts, energy variance and strategies that combine several source terms into different observables require separate analyses.

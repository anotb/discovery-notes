# Erdős #687 and Jacobsthal's function: a Lean-verified logarithmic gain

Pick one remainder modulo each prime $p \le x$. How long an unbroken interval of integers can the union of those residue classes cover? Write $Y(x)$ for the longest such interval. Erdős problem #687 asks for good estimates of $Y(x)$. Its subquadratic question, $Y(x)=o(x^2)$, is now settled; the sharper question $Y(x)\ll x^{1+o(1)}$ remains open.

A closely related quantity is the maximal Jacobsthal function $h(k)$: the smallest interval length that guarantees at least one integer coprime to any positive modulus $m$ with at most $k$ distinct prime factors.

## What changed

We prove a fixed power-of-$\log$ saving on both functions:

$$Y(x) \ll \frac{x^2}{(\log x)^{2 + 1/8}}, \qquad h(k) \ll \frac{k^2}{(\log k)^{1/8}}.$$

In September 2026, [OpenAI](https://github.com/openai/math/blob/fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb/preprints/A-quadratic-bound-for-Jacobsthals-function-September-25-2026/paper.pdf) broke past the quadratic barrier on Jacobsthal's function with $h(k) \ll k^2 / (\log\log 3k)^2$. [H. J. van Veen](https://github.com/30k30/scholia/tree/b072c89c3edac06521868e32cc15b2bc91bd8533/erdos-687) then used the Chinese remainder theorem to deduce $Y(x) \ll x^2 / ((\log x)^2 (\log\log x)^2)$ and formalized $Y(x) = o(x^2)$ in Lean.

Our transfer argument replaces the iterated-logarithm factor $(\log\log)^2$ with $(\log)^{1/8}$ in both bounds. Both theorems have complete Lean 4 proofs under the standard axioms (propositional extensionality, classical choice and quotient soundness), with no remaining analytic hypotheses. Formal Conjectures records both bounds as [`erdos_687.variants.logarithmic_gain`](https://github.com/google-deepmind/formal-conjectures/blob/1395422585c3a28bde1474d7229bac59fa253b0c/FormalConjectures/ErdosProblems/687.lean#L204-L211) and [`erdos_970.variants.logarithmic_gain`](https://github.com/google-deepmind/formal-conjectures/blob/1395422585c3a28bde1474d7229bac59fa253b0c/FormalConjectures/ErdosProblems/970.lean#L77-L85), with the formal proof linked to the Palomar entry.

## How the proof works

Starting from OpenAI's quantitative survivor theorem, the transfer extends the sieve cutoff from $z$ to $z(\log z)^{1/16}$ while bounding how many survivors each newly introduced residue class can remove. Three tightenings bring the exponent up to $1/8$:

1. Evaluating the fourth first-omission loss term in closed form rather than using a coarse majorant.
2. Tightening the cost-mass bound where the densities are explicit.
3. Rebalancing the error budget across the transferred primes.

The research note bounds each added residue class with the progression sieve of [Banks, Ford and Tao](https://doi.org/10.1007/s00222-023-01199-0), while the Lean formalization uses [Arend Mellendijk's adjustable Selberg sieve](https://github.com/AlexKontorovich/PrimeNumberTheoremAnd/blob/c39a751132c88b6e8080b74c74023fd95b3d8be0/PrimeNumberTheoremAnd/BrunTitchmarsh.lean) from `PrimeNumberTheoremAnd`. The paper and Lean proofs use different intermediate numerical margins and establish the same $1/8$ exponent. A second transfer carries the primorial bound to arbitrary moduli with at most $k$ prime factors.

## Scope

The fixed logarithmic saving improves the earlier bounds for both $Y(x)$ and $h(k)$. Determining the sharp order of growth of $Y(x)$, or even proving $Y(x)\ll x^{1+o(1)}$, remains open.

## Primary sources

- [Repository and v0.2.1 release](https://github.com/anotb/erdos-687-log-gain/releases/tag/v0.2.1) ([GitHub repository](https://github.com/anotb/erdos-687-log-gain))
- [Research note (PDF)](https://github.com/anotb/erdos-687-log-gain/blob/main/note.pdf)
- [Lean 4.34.1 proofs and replay instructions](https://github.com/anotb/erdos-687-log-gain/tree/main/lean434)
- [Palomar registration (`PALOMAR-2026-12-04-000091`)](https://palomar-registry.org/entry.html?id=PALOMAR-2026-12-04-000091) · [Palomar package](https://github.com/anotb/erdos-687-palomar)
- [Formal Conjectures statement of Erdős #687](https://github.com/google-deepmind/formal-conjectures/blob/8f228f29e9b56002251133eb417e1e2019265d63/FormalConjectures/ErdosProblems/687.lean)

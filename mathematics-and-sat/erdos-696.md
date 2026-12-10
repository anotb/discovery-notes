# Erdős #696: complete Lean 4 proof for prime chains and divisor chains

Take a positive integer $n$ and form the longest increasing chain of divisors of $n$ in which every term is congruent to $1$ modulo its predecessor ($d_i \equiv 1 \pmod{d_{i-1}}$). Write $h(n)$ for the longest such chain using only prime divisors of $n$, and $H(n)$ for the longest chain allowing arbitrary divisors of $n$.

Erdős problem #696 asked whether allowing composite divisors makes the chain arbitrarily longer than sticking to primes for almost all integers, meaning $H(n)/h(n) \to \infty$ in natural density.

## What changed

We complete a full Lean 4 proof under standard axioms answering Erdős's question in the negative: allowing arbitrary divisors only doubles the asymptotic length for almost all integers. Specifically,

$$h(n) \sim \tfrac{1}{2}\log^* n, \qquad H(n) \sim \log^* n, \qquad \frac{H(n)}{h(n)} \to 2$$

in natural density, where $\log^* n$ counts repeated natural logarithms down to $e$.

The formalization builds on [David Turturean's chain argument](https://github.com/davidturturean/erdos-696/tree/4fa1bf2c6ff6f2e0c7024f814614c7455404fdd3), which proved the doubling behavior from three analytic estimates left as axioms in Lean. Our contribution closes the remaining gaps so the complete theorem compiles with no unproven analytic assumptions:

1. **Replacing all three analytic axioms.** We prove the required Mertens, Brun–Titchmarsh and Siegel–Walfisz estimates in Lean, rebuilding the reciprocal prime- and composite-successor sums by partial summation from a weaker logarithmic error bound (using OpenAI's uniform real-zero bound among the imported analytic libraries).
2. **Bridging exact Formal Conjectures definitions.** We reconcile the chain conventions and transport density-one sets to prove both normal orders, the ratio limit $H(n)/h(n) \to 2$, and the exact negation of the [Formal Conjectures statement of Erdős #696](https://github.com/google-deepmind/formal-conjectures/blob/7db2ea3b91bfbd0ab620215163e6c488bbb916d5/FormalConjectures/ErdosProblems/696.lean).

Turturean's underlying chain argument is preserved alongside the completed proofs.

## Verification

The completed package is registered on Palomar as `PALOMAR-2026-12-05-000053` (version 1) and passed `lake comparator`, Lean, NanoDa and `con-ron` with no warnings. Formal Conjectures links [`erdos_696`](https://github.com/google-deepmind/formal-conjectures/blob/685c22802e52ea374bf767145c102950cd629fd1/FormalConjectures/ErdosProblems/696.lean#L79-L81) to the Palomar proof and cites [the completed proof and report](https://github.com/google-deepmind/formal-conjectures/blob/685c22802e52ea374bf767145c102950cd629fd1/FormalConjectures/ErdosProblems/696.lean#L27-L28).

## Primary sources

- [Palomar entry (`PALOMAR-2026-12-05-000053`, v1)](https://palomar-registry.org/entry.html?id=PALOMAR-2026-12-05-000053&version=1)
- [Repository and v0.1.0 release](https://github.com/anotb/erdos-696-palomar/releases/tag/v0.1.0) ([GitHub repository](https://github.com/anotb/erdos-696-palomar))
- [Research report (PDF)](https://github.com/anotb/erdos-696-palomar/releases/download/v0.1.0/erdos696-note.pdf)
- [David Turturean's original chain argument](https://github.com/davidturturean/erdos-696/tree/4fa1bf2c6ff6f2e0c7024f814614c7455404fdd3)

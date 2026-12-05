# Mathematics and SAT solving

How long can prime residue classes cover consecutive integers? How many products does matrix multiplication need? When can a solver recognize that a timetable is impossible?

These notes explain the recent results and the arguments behind them. Each links to the full paper, formal proof or solver repository.

## Prime coverings: Erdős #687 and Jacobsthal

Choosing one remainder for each prime covers some integers and leaves others untouched. We improved the upper bound on how long a covered interval can be, building on OpenAI's survivor theorem and H. J. van Veen's transfer. The new bounds are

$$Y(x)\ll \frac{x^2}{(\log x)^{2+1/8}},\qquad h(k)\ll \frac{k^2}{(\log k)^{1/8}}.$$

Both have complete Lean 4 proofs. The sharp growth rate in Erdős #687 remains open. [Read the argument](erdos-687.md) · [Paper and proofs](https://github.com/anotb/erdos-687-log-gain)

## Matrix multiplication: an obstruction to 47 products

AlphaEvolve reached 48 products for 4×4 complex matrices. We proved that every exact decomposition invariant under the standard four-dimensional $A_5$ action needs at least 48 terms. Any 47-product algorithm must break that symmetry.

The proof combines an exhaustive orbit census, structural algebraic arguments and exact polynomial computations, with parts checked in Lean. [Read the theorem and proof](a5-matrix-multiplication.md) · [Research repository](https://github.com/anotb/a5-matrix-multiplication-obstructions)

## Divisor chains: Erdős #696

Build an increasing chain of divisors of $n$, with every entry congruent to 1 modulo the previous entry. Erdős asked whether allowing composite divisors makes these chains arbitrarily longer than using only primes. For almost all integers, it makes them asymptotically twice as long.

We completed David Turturean's Lean proof by proving the three missing analytic estimates and connecting the argument to the exact Formal Conjectures definitions. The complete result is registered on Palomar. [Read the result](erdos-696.md) · [Formal proof](https://github.com/anotb/erdos-696-palomar)

## SAT solving: finding conflicts in Boolean clauses

The `color-clique` specialist recovers hidden coloring conflicts from raw clauses and writes independently checkable proofs. On the 2026 Main Track's 25 graph-coloring inputs, it proved 24 impossible versus 12 for the archived Main winner in a paired six-second run. Checking followed the timed runs.

Across all 400 Main Track inputs, the same specialist proved 43 impossible. A separate SAT General R5 run produced 104 checked answers under the same six-second limit. [Results and measurement protocols](sat-solving.md) · [Public solver and data](https://github.com/anotb/color-clique)

## Connections to earlier experiments

- [Numerical stability of matrix multiplication](../matrix-multiplication/alphaevolve-stability/) studies the accuracy of known 48-product formulas when used recursively. The $A_5$ result concerns how few products a symmetric formula can use.
- [Paley sign recovery](../paley-recovery/) grew out of our [Hadamard order-2396 search](../hadamard-2396/), which excluded one fixed-Paley construction family. Robert Hanson subsequently published an [order-2,396 Hadamard matrix](https://github.com/roberthansonco/hadamard-2396) on December 2, 2026, settling that existence question.

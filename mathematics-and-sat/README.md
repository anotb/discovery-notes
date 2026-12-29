# Mathematics and SAT solving

These notes explain the results and the arguments behind them. Each links to the full paper, formal proof or solver repository.

## Collatz: an explicit fraction that reaches 1 quickly

Kenny Lau proved, and Axiom Math formalized in Lean, that at least 1 in every 2^2^2^163 odd integers reach 1 within 10.46 log n Collatz steps. We bring the top of that tower down to 72, using a multi-step backward seed, a smaller conductor, an exact level-26 GPU computation and an explicit form of the classical Vinogradov mean-value method. The best bound with a complete Lean 4 proof is 1 in 2^2^2^87, and Lean proofs also cover 116 and 156. All of them are unconditional. [Read how the exponent comes down](collatz-density.md) · [Paper, scripts and Lean packages](https://github.com/anotb/collatz-density)

## Erdős #388 (1976) · Equal products of consecutive integers

Seven consecutive integers starting at 8 have the same product as four starting at 63. For seven against four, that’s the only match with no overlap. What if we let both lengths vary?

We proved that only finitely many pairs of disjoint runs of at least four consecutive positive integers have equal products. The same holds for any fixed positive rational ratio between the products, even for runs as short as three. [How the factors pair up](erdos-388.md) · [Paper and Lean proofs](https://github.com/anotb/equal-products/releases/tag/v1.0.0)

## Singmaster’s conjecture and Erdős #849 · Repeated entries in Pascal’s triangle

The number 3003 appears in four rows of Pascal’s triangle, twice in each. David Singmaster asked whether one bound limits the number of appearances of every integer greater than one. The [Singmaster Lean project](https://github.com/famininoo/singmaster-lean/releases/tag/v1.0.0) proved that it does.

We found a different proof using two estimates from [Erdős #388](erdos-388.md). We also looked for another eight. From 2 through $10^{120}$, **3003 is the only number that appears more than six times**. [Four rows, eight copies](erdos-849.md) · [Paper, Lean proofs and search](https://github.com/anotb/pascal-multiplicity/releases/tag/v1.0.0)

## Erdős #730 (1975) · Prime divisors in Pascal’s triangle

Starting at row 2, the central binomial coefficients are 2, 6, 20, 70, 252, and so on. Their prime divisors change at every one of those steps. Further down the list, the same set can persist for as many steps as you like.

We proved that for any fixed length, a positive fraction of starting indices give a run of that length, even if you restrict the index to numbers ending in 7. We can also prescribe which steps gain primes, lose them, do both or keep the set unchanged. [From pairs to runs](central-binomial-runs.md) · [Paper and proof](https://github.com/anotb/central-binomial-runs/releases/tag/v1.0.0)

## Hickerson’s conjecture (Erdős #373) · Equal products of factorials

Across all $n$, there are just four ways to write $n!$ as a nonempty product of factorials with arguments from 2 to $n-2$, ignoring order. What if both sides can have as many factors as we like? We proved that one absolute bound still limits every argument, provided every argument on the left is at least two larger than every argument on the right. Through 128, exactly five primitive identities generate every solution. [The five identities](erdos-373.md) · [Papers and proofs](https://github.com/anotb/power-factorials/releases/tag/v1.2.0)

## Erdős #687 and Jacobsthal’s function (#970)

For each prime, choose one remainder and cross out the numbers with that remainder. A bound on how long you can keep crossing out every number tells you where at least one must survive. We proved a uniform lower bound on **how many** survive, even when you can choose the primes as well as the remainders. The bound improves an estimate of Banks, Ford and Tao. The near-linear upper bound in Erdős #687 remains open. [What the sieve leaves behind](erdos-687.md) · [Paper and proofs](https://github.com/anotb/erdos-687-log-gain/releases/tag/v0.3.0)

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

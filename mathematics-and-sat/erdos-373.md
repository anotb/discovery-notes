# Hickerson’s conjecture (Erdős #373) and equal products of factorials

Multiplying the numbers from 1 to 10 gives the same result as multiplying $7!$ by $6!$.

$$10! = 7!\,6!$$

Cancel $7!$ and the reason is easy to see. The remaining product $8\times9\times10$ is 720, exactly $6!$.

Erdős [asked in 1976](https://users.renyi.hu/~p_erdos/1976-39.pdf#page=4) how often a factorial $n!$ is a product of factorials with arguments between 2 and $n-2$. Dean Hickerson conjectured that the following list was complete, apart from reordering the factors.

| Factorial | All factorizations under this rule |
| --- | --- |
| $9!$ | $7!\,3!\,3!\,2!$ |
| $10!$ | $7!\,6!$ and $7!\,5!\,3!$ |
| $16!$ | $14!\,5!\,2!$ |

[Chufeng Xiao](https://github.com/xiaocf0610/hickerson-lean/blob/a9c206a974697f5e3aa4887ba75e8eedebfbb32a/paper/hickerson.tex#L88-L165) proved the list complete. Our proof recovers the same list and goes further. We allow **any number of factorials on both sides**.

## A single bound for lists of any length

Make two nonempty lists of integers at least two. Every number in the first list must exceed every number in the second by at least two. Take the factorial of each number and multiply along each list. Repetitions are allowed.

**We proved that if the products agree, one absolute constant bounds every number in both lists.** The bound stays the same however long the lists get. In particular, even if we can choose a different positive exponent $e$ for each $n$, only finitely many $n$ work with $(n!)^e$ on the left.

A gap of one would make the conclusion false. Take $n=r!$. Then $n!=(n-1)!\,r!$ gives examples as large as you like.

## Five identities through 128

We can multiply the examples for $9!$ and $10!$ to make a longer one.

$$9!\,10! = (7!)^2\,6!\,(3!)^2\,2!$$

Call an identity *primitive* if it cannot be split into two smaller ones satisfying the same rule. We proved that there are only finitely many primitive identities. Every solution is a product of them, provided all the factors share a common gap. For instance, multiplying the identities for $9!$ and $16!$ puts 9 on the left and 14 on the right, breaking the rule.

For arguments up to 128, even with unlimited repetitions, **exactly five** primitive identities suffice. Four are in the table. The fifth, also found in Xiao’s work, is

$$(9!)^2=(7!)^2\,(3!)^3\,4!.$$

The bound for arbitrary arguments is far too large for an exhaustive search. The Lean proof leaves open whether any further primitive identity has an argument above 128.

## What if the two lists overlap?

Now pair each argument on the shorter side with one of the largest arguments on the longer side. Require a gap of at least two only within each pair. In $16!\,10!=14!\,7!\,6!\,5!\,2!$, the pairs are $(16,14)$ and $(10,7)$, even though 14 is larger than 10.

[Jingzhi Chen](https://zenodo.org/records/25436072) established finiteness for a fixed number of pairs under a bound on the prime divisors of consecutive integers. Using [OpenAI’s multiplicative abc theorem](https://github.com/anotb/power-factorials/blob/v1.2.0/OAI/NumberTheory/ABC/Main.lean), we obtained an unconditional bound on how the answers grow with the number of pairs. For $s$ pairs and every $\varepsilon>0$, both the sum of the unpaired arguments and the logarithm of the largest argument are at most $C_\varepsilon s^{2+\varepsilon}$.

## Papers and proofs

- [Hickerson’s list and powers of a factorial](https://github.com/anotb/power-factorials/blob/0c18f3fc71e73e2b027c76bc0ba819a902fa8b38/paper/factorials.pdf) · [Palomar](https://palomar-registry.org/entry.html?id=PALOMAR-2026-12-21-000040&version=1) · [Formal Conjectures PR for the largest solution](https://github.com/google-deepmind/formal-conjectures/pull/11038)
- [A common gap between the lists](https://github.com/anotb/power-factorials/blob/v1.2.0/paper/separated.pdf) · [A gap within each pair](https://github.com/anotb/power-factorials/blob/v1.2.0/paper/ordered.pdf) · [Lean proofs and checks](https://github.com/anotb/power-factorials/blob/v1.2.0/verification/README.md) · [Palomar for both papers](https://palomar-registry.org/entry.html?id=PALOMAR-2026-12-22-000121&version=1)

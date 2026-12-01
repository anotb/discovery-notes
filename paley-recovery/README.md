# Recovering changed signs in a Paley sequence

A Fourier magnitude tells you how much energy a signal has at each frequency, but it discards phase. For a length-599 binary signal close to a known Legendre sequence, the magnitudes still determine the locations of up to **12 changed signs**, up to one unavoidable reflection and sign change. The precise input is the exact periodic autocorrelation, which is equivalent to the complete squared Fourier magnitude by Fourier inversion.

For example, start with the length-43 Legendre sequence, fill its zero with +1, and flip signs at positions 4, 9 and 37. From its autocorrelation the reference decoder returns exactly two possibilities: that input, and its signed reversal with central sign −1 and flips at positions 6, 34 and 39. [Run the example](reference.py)

## Statement

Let $p$ be a prime congruent to 3 modulo 4. Fix an origin and orientation for the quadratic character $\chi$ on $\mathbb Z/p\mathbb Z$, with $\chi(0)=0$. Let $f$ and $g$ take values in $\{-1,1\}$. Each differs from $\chi$ in at most $R$ positions outside the origin. Their signs at the origin are free.

If $4R^2<p$ and $f$ and $g$ have the same periodic autocorrelation, then either $g(x)=f(x)$ at every position or $g(x)=-f(-x)$ at every position.

The two possible words are distinct at the origin and always give identical data. The conclusion concerns words satisfying the same reference and radius promise. In particular, it does not assert uniqueness among all binary sequences or recover an absolute origin from shift-invariant measurements. The bound gives a sufficient radius. [Elementary proof](proof.md)

## Reproduction

The reference implementation uses Python 3.10 or later and the standard library. From this directory run:

```text
python reference.py
python check.py
```

The checks exhaust every admissible sign word for $p=7,11,19,23,43$. At $p=43$ this gives 24,768 words and 12,384 autocorrelation profiles, all of multiplicity two. At $p=599$ the decoder recovers the two expected words in each of 24 deterministically generated tests, including 12-flip cases, double flips in an antipodal pair, and both choices of central sign. The decoder enumerates only the orientations of singly affected antipodal pairs and tests the full exact autocorrelation. Its worst-case orientation search grows as $2^R$. [Tests](check.py)

The separate [binary linear decoder](decoder/) gives another way to resolve orientations at $p=599$. The [even-character extension](even-character/) treats primes congruent to 1 modulo 4, where ordinary reversal preserves the reference.

## Context

The guarantee arose while analyzing quadratic-character candidates in a Hadamard-matrix search. Its distinctive assumption is a known dense reference and a bound on how many noncentral signs changed. The proof uses the two-level character autocorrelation to recover the odd part of the error by rounding an integer, then factors a convolution square in a prime cyclotomic field to prove uniqueness of its even part. We have not established priority for this guarantee or submitted it for peer review.

Elser studies periodic binary phase retrieval and gives a doubling-map/Frobenius decoder for reflection-symmetric sign sequences in equations 12–15. Yuan and Wang study phase retrieval for sparse binary signals. These are relevant precedents; neither phase retrieval nor the use of finite-field doubling is new here. [Elser, *The complexity of bit retrieval*](https://arxiv.org/abs/1601.03428) · [Yuan and Wang, *Phase retrieval for sparse binary signal*](https://doi.org/10.1080/17415977.2017.1336551)

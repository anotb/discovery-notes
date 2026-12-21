# Erdős #687 and Jacobsthal’s function (#970)

On a row of consecutive integers, cross out one number in every two, one in every three, one in every five, and so on. For each prime you choose where to start, then repeat at that spacing. How few numbers can you leave?

For example, on the row from 1 to 12, cross out the multiples of 2, 3 and 5. That leaves 1, 7 and 11. Change just the choice for 5. Cross out 1, 6 and 11 instead of 5 and 10. Now only 5 and 7 survive.

## Counting the survivors

[Banks, Ford and Tao](https://arxiv.org/pdf/1908.08613#page=8) asked how small the count can get. Let $W_y$ be the fewest integers left from 0 through $y$ after choosing a remainder for each prime up to $\sqrt{y/\log y}$. For all sufficiently large $y$ we proved

$$W_y \gg y\,\frac{(\log\log y)^2}{(\log y)^2}.$$

This improves their [lower bound](https://arxiv.org/pdf/1908.08613#page=5) by a factor of order $\log\log y$. The new factor grows slowly, but it eventually exceeds any constant. The exact order of $W_y$ remains open.

You can even choose **any** $k$ primes, however large. There is an absolute constant $c>0$ such that for all sufficiently large $k$, in every interval of $m$ consecutive integers with

$$m\ge k^2\exp\big(-c(\log\log k)^2\big),$$

at least $cm(\log\log m)^2/(\log m)^2$ numbers survive. The same constant works for every set of primes and every choice of remainders.

## How long a stretch can the sieve cover?

Write $Y(x)$ for the longest interval one remainder per prime up to $x$ can cover completely. Jacobsthal’s function $h(k)$ asks how long an interval must be to guarantee an integer coprime to any given positive integer with at most $k$ distinct prime factors. For example, finding a number coprime to 30 means escaping the multiples of 2, 3 and 5.

Our count gives, for some $b>0$ and sufficiently large arguments,

$$Y(x)\le x^2\exp\big(-b(\log\log x)^2\big),\qquad h(k)\le k^2\exp\big(-b(\log\log k)^2\big).$$

These bounds eventually beat division by **any fixed power of the logarithm**. The next milestone is a bound with any fixed exponent below two. [Erdős #687(iii)](https://www.erdosproblems.com/687) asks for an upper bound by a constant times $x^{1+\varepsilon}$ for every $\varepsilon>0$. That question remains open.

## Where the count comes from

The [earlier Jacobsthal proof by xiao-qiu-qiu](https://github.com/xiao-qiu-qiu/jacobsthal-superlogarithmic-lean/releases/tag/v2.0.0) already gives this bound on the length of an interval with no survivors. We kept track of how many points are left in its argument. If too few survive, most of the chosen remainders have to agree with a single rational number, with the discrepancies weighted by the reciprocals of the primes. Counting the remaining points then forces a zero ruled out by [OpenAI’s theorem on Dirichlet L-functions](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/lean/OAI/NumberTheory/DirichletL/Nonvanishing.lean).

[Hoonseok Yoon](https://zenodo.org/records/25373124) also proved a uniform count and every fixed logarithmic saving. We used his sieve in a second proof that the ratio of $W_y$ to the Banks, Ford and Tao lower bound tends to infinity. This proof avoids the extra nonvanishing theorem.

[Quantitative paper](https://github.com/anotb/erdos-687-log-gain/blob/v0.3.0/survivors/quantitative/paper/rate.pdf) · [Direct proof](https://github.com/anotb/erdos-687-log-gain/blob/v0.3.0/survivors/direct/paper/survivors.pdf) · [Lean proofs](https://github.com/anotb/erdos-687-log-gain/releases/tag/v0.3.0) · [Palomar](https://palomar-registry.org/entry.html?id=PALOMAR-2026-12-21-000097&version=1) · [Formal Conjectures PR](https://github.com/google-deepmind/formal-conjectures/pull/11070)

## The earlier logarithmic gain

In September 2026, [OpenAI](https://github.com/openai/math/blob/fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb/preprints/A-quadratic-bound-for-Jacobsthals-function-September-25-2026/paper.pdf) broke past the quadratic barrier on Jacobsthal's function with $h(k) \ll k^2 / (\log\log 3k)^2$. [H. J. van Veen](https://github.com/30k30/scholia/tree/b072c89c3edac06521868e32cc15b2bc91bd8533/erdos-687) then used the Chinese remainder theorem to deduce $Y(x) \ll x^2 / ((\log x)^2 (\log\log x)^2)$ and formalized $Y(x) = o(x^2)$ in Lean.

Our first proof gave

$$Y(x)\ll \frac{x^2}{(\log x)^{2+1/8}},\qquad h(k)\ll \frac{k^2}{(\log k)^{1/8}}.$$

The idea was to extend the sieve from primes up to $z$ to primes up to $z(\log z)^{1/16}$, bounding how many survivors each added remainder could remove. The research note bounds each added residue class with the progression sieve of [Banks, Ford and Tao](https://doi.org/10.1007/s00222-023-01199-0), while the Lean formalization uses [Arend Mellendijk's adjustable Selberg sieve](https://github.com/AlexKontorovich/PrimeNumberTheoremAnd/blob/c39a751132c88b6e8080b74c74023fd95b3d8be0/PrimeNumberTheoremAnd/BrunTitchmarsh.lean) from `PrimeNumberTheoremAnd`. The paper and Lean proofs use different intermediate numerical margins and establish the same $1/8$ exponent. A second transfer carries the primorial bound to arbitrary moduli with at most $k$ prime factors.

Formal Conjectures records both bounds as [`erdos_687.variants.logarithmic_gain`](https://github.com/google-deepmind/formal-conjectures/blob/1395422585c3a28bde1474d7229bac59fa253b0c/FormalConjectures/ErdosProblems/687.lean#L204-L211) and [`erdos_970.variants.logarithmic_gain`](https://github.com/google-deepmind/formal-conjectures/blob/1395422585c3a28bde1474d7229bac59fa253b0c/FormalConjectures/ErdosProblems/970.lean#L77-L85), with the formal proof linked to the Palomar entry.

[Original paper and Lean proof](https://github.com/anotb/erdos-687-log-gain/releases/tag/v0.2.1) · [First Palomar registration](https://palomar-registry.org/entry.html?id=PALOMAR-2026-12-04-000091&version=1)

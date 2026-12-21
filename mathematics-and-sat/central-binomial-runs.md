# Erdős #730 (1975) · Arbitrarily long runs in Pascal’s triangle with the same prime divisors

Take the middle number in every even row of Pascal’s triangle, starting with row 2.

| Row | Middle number | Prime divisors |
| ---: | ---: | --- |
| 2 | 2 | 2 |
| 4 | 6 | 2, 3 |
| 6 | 20 | 2, 5 |
| 8 | 70 | 2, 5, 7 |
| 10 | 252 | 2, 3, 7 |

The primes change at every step here. Yet the middle numbers in rows 174 and 176 have exactly the same 28 prime divisors. How long can a list stay unchanged?

**There is no limit.** We proved that a hundred consecutive terms can share exactly the same primes. So can a million. Pick any fixed length and a positive fraction of starting positions work, even if you insist that the starting index end in 7.

## From pairs to runs

In [1975, Erdős, Graham, Ruzsa and Straus](https://www.renyi.hu/~p_erdos/1975-27.pdf#page=9) gave examples of matching pairs and asked whether there were infinitely many. [Liam Price with GPT Pro](https://www.erdosproblems.com/730) proved that infinitely many consecutive pairs match. [Will Blair](https://palomar-registry.org/entry.html?id=PALOMAR-2026-08-22-000001&version=1) formalized the proof.

Write $B(n)=\binom{2n}{n}$ for the middle number in row $2n$ and $P(n)$ for its set of prime divisors. Our theorem says that for every fixed $k$,

$$P(n)=P(n+1)=\cdots=P(n+k)$$

for at least $cX$ starting indices $n$ up to $X$, once $X$ is large enough. We can restrict $n$ to any arithmetic progression in advance. The positive constant $c$ can depend on the length and the progression.

This also answers [Moritz Firsching’s question](https://www.erdosproblems.com/forum/thread/730#post-423) about prescribing the distance between a matching pair. Every term in between can match too.

## How can two different numbers keep all the same primes?

For the pair in rows 174 and 176, the ratio is

$$\frac{B(88)}{B(87)}=\frac{175}{44}=\frac{5^2\cdot 7}{2^2\cdot 11}.$$

Only four primes can change their exponents. Here is what happens to each.

| Prime | Exponent in $B(87)$ | Exponent in $B(88)$ |
| ---: | ---: | ---: |
| 2 | 5 | 3 |
| 11 | 2 | 1 |
| 5 | 1 | 3 |
| 7 | 1 | 2 |

Dividing by 44 leaves at least one copy of both 2 and 11. Multiplying by 175 adds copies of 5 and 7, which were already present. Every other prime keeps its exponent.

The same idea works for a longer run. At the step from $s-1$ to $s$ the ratio is $2(2s-1)/s$. We have to make sure the primes in the numerator are already present and those in the denominator never disappear. Kummer’s theorem lets us count copies of a prime $p$ by counting carries when we add $n+n$ in base $p$. We combine a count of those carries with [Brice Pouly’s theorem on large prime factors](https://palomar-registry.org/entry.html?id=PALOMAR-2026-12-19-000126&version=1) to meet the conditions at every step at once.

We found a run of **exactly seven** starting at $n=1{,}436{,}102{,}056{,}791$. Neither neighbor belongs to the run. Checking the six ratios takes just 48 primes. You can [check it in Python](https://github.com/anotb/central-binomial-runs/blob/v1.0.0/examples/seven.py) without writing down a single one of these enormous numbers.

## Which other patterns occur?

At each step you can ask to keep the same primes, gain some, lose some, or both gain and lose primes. We proved that **every finite sequence of those instructions** occurs with positive lower density in every arithmetic progression.

If you also compare terms that are farther apart, there are restrictions. For example, at $n=2{,}381{,}725$ [a computation by Firsching](https://github.com/mo271/kummer/tree/41b44a210a0623df260d577ef38abb04dc6c4765) shows that 3 enters the list for just one step and then disappears, leaving the original list. We proved that starts where the first and third lists agree but the middle one differs have density zero. The paper gives the full classification and bounds how often the exceptions can occur.

## Paper and proof

[Paper](https://github.com/anotb/central-binomial-runs/releases/download/v1.0.0/runs.pdf) · [Lean statements and proofs](https://github.com/anotb/central-binomial-runs/blob/v1.0.0/Runs/Main.lean) · [Palomar](https://palomar-registry.org/entry.html?id=PALOMAR-2026-12-21-000124&version=1) · [Seven-term certificate](https://github.com/anotb/central-binomial-runs/releases/download/v1.0.0/Seven.lean)

The same argument counts solutions to three divisibility problems, [#389, #396 and #727](https://github.com/google-deepmind/formal-conjectures/pull/11083), in every fixed progression. Elias had solved #389 and #396. Johan Land proved two cases of #727 and Tianyue Dai solved the general case. The [source notes](https://github.com/anotb/central-binomial-runs/tree/v1.0.0#earlier-work-and-credits) give the history and credits.

The proof in Lean covers the runs, the pattern classification, the divisibility results and the example of seven. The paper also treats a more general family of linear expressions and growing intervals in Theorem 3. That extension is on paper only.

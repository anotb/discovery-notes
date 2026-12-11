# Collatz: an explicit fraction of integers that reach 1 quickly

Start with a positive integer. Halve it if it is even; otherwise multiply by 3 and add 1. The Collatz conjecture says every starting value eventually reaches 1. Nobody can prove that, but we can ask a weaker question: how large a fraction of integers can we *prove* reach 1, and how fast?

Lech Mazur proved that a positive proportion of integers reach 1 within 10.46 log n steps. Kenny Lau sharpened this into a clean explicit statement, and Axiom Math formalized his theorem in Lean: at least 1 in every 2^2^2^163 odd integers reach 1 within that many steps. The number is absurdly small, a tower of three 2s with 163 on top, but it is a real, checkable lower bound.

## What changed

We bring the top of the tower down from 163 to 72. For every N, at least ⌊N / 2^2^2^72⌋ odd integers below N reach 1 within ⌊10.46 log n⌋ steps, with Lau's step counts unchanged.

The best bound with a complete Lean 4 proof is 1 in 2^2^2^87. The bound of 72 rests on a written proof and an exact GPU computation that is published with checksums. Lean 4 proofs also cover 116 and 156, and every bound is unconditional.

[![The exponent comes down in steps: 163 (Lau), 156, 116 and 87 in Lean 4, then 72 from a paper proof and a GPU certificate.](collatz-bounds.png)](https://github.com/anotb/collatz-density)

## How the proof works

Lau's argument pushes a density of good residues backward along Collatz trajectories, 3-adically. To get started, it needs a *seed*: an odd number in a prescribed residue class modulo 3^q that is already known to reach 1. Three quantities stack up into the tower. They are the conductor q, the height of the seed, and the length of the exponential sums the seed construction has to control. Each improvement shrinks one of them.

The first step replaces Lau's one-step seed with a multi-step backward seed, following Section 7 of Cinna Davis's notes. The seed is built by walking backward from 1 through many steps, and a Fourier covering argument shows that every residue class modulo 3^q is reached at a much smaller height. On Lau's own conductor, that gives 156.

The second step lowers the conductor. Running the chain on binary words in blocks of fixed length makes its statistics depend only on how many odd steps occur. That takes q from about 2^162 to about 2^121.6 and the exponent to 116. A separate hybrid profile goes further, to about 2^98.4. It closes the base case of Lau's Fourier induction by computing the relevant tables exactly, through level 26, on a GPU. Davis's small-height tables prompted that idea.

The last step attacks the exponential sums. We worked out the classical Vinogradov mean-value method with every constant explicit: Linnik–Karatsuba lifting, Korobov's double-sum inequality, and Bertrand's postulate as the only outside input. It controls the sums over much shorter windows than the elementary van der Corput differencing used before. On the fixed-length chain that gives 87, which is formalized in Lean. On the hybrid profile it gives 72.

Davis has also been hill-climbing the exponent in parallel, along a somewhat different route. His notes report smaller exponents.

## Scope

These bounds concern a tiny but explicit fraction of integers. They say nothing about whether every integer reaches 1. A triple exponential seems built into this whole line of argument. Removing one level of the tower would need a covering estimate that is currently open.

## Primary sources

- [collatz-density](https://github.com/anotb/collatz-density): the paper, every verification script, and the Lean packages in one place
- [Paper (PDF)](https://github.com/anotb/collatz-density/blob/main/collatz-density.pdf)
- [Lean 4 proof of 1 in 2^2^2^87](https://github.com/anotb/collatz-density-87) (Palomar review in progress; [verified build](https://github.com/anotb/collatz-density-87/actions/runs/48803514182))
- [Lean 4 proof of 1 in 2^2^2^116](https://github.com/anotb/collatz-density-116) · [Palomar entry](https://palomar-registry.org/entry.html?id=PALOMAR-2026-12-11-000043&version=1)
- [Lean 4 proof of 1 in 2^2^2^156](https://github.com/anotb/collatz-density-156) · [Palomar entry](https://palomar-registry.org/entry.html?id=PALOMAR-2026-12-11-000024&version=1)
- [Level-26 GPU certificate](https://github.com/anotb/collatz-hybrid-certificate)
- [Axiom Math's Lean formalization of Lau's theorem](https://github.com/AxiomMath/CollatzPositiveDensity)
- [Cinna Davis's notes](https://github.com/1337isnot1337/collatz)

# A restricted exclusion at Hadamard order 2396

**A cyclic Goethals–Seidel construction of order 2396 with one fixed Paley row can contain at most one additional polynomial-character row of degree at most five.** This remains true even when the fourth binary row is completely arbitrary. The existence of an order-2396 Hadamard matrix is open. [Open-order survey](https://arxiv.org/abs/2610.27175) · [Computational results](results/final_audit.json)

A generating row has 599 signs. In the tested family, its entry at x is +1 or −1 according to whether f(x) is a nonzero square or nonsquare in the field of 599 elements. Either sign may be assigned independently at every zero of f. The polynomial must be nonzero. Each row can use its own polynomial, translation, dilation and global sign. A Paley row is the degree-one case with a filled origin.

## Why the remaining row cannot work

The four cyclic generating rows must have periodic autocorrelations summing to zero at every nonzero shift. Consequently their squared row sums total 2396. A Paley row has absolute sum 1, leaving just four possible triples of absolute partner sums: **(3,19,45), (9,17,45), (9,33,35), or (21,27,35)**.

The completed character search gave only **absolute sum 3** for a viable low-degree partner. Two such partners would require the last row sum to square to 2396−1−9−9 = **2377**, between 48² and 49². No relative alignment can repair this arithmetic failure. The exact companion join therefore had zero admissible pairings to test.

| Quintic search | Count |
|---|---:|
| Affine-normalized monic models | 215,281,801 |
| Sign fillings across those models | 584,373,048 |
| Excluded by row sums | 372,638,165 |
| Excluded by certified Fourier-power bounds | 211,734,134 |
| Remaining sign fillings | 749 |
| Models producing the remaining fillings | 301 |
| Distinct remaining autocorrelation profiles up to dilation | 150 |

All 749 survivors have the form f=(x−α)g² with a quadratic g. Their rows differ from a shifted, zero-completed Paley word at no more than two noncentral signs. A separate algebraic count predicted the **exact set** of 749 fillings and all 150 profiles. A root-subset count independently predicted the total of 584,373,048. The lower-degree catalogues added one cubic filling with an already represented profile and no quartic partner. [Counting argument](coverage.md) · [Analytic audit code](search/final_audit.py) · [Scope of the separate two-symmetric-row result](symmetric-pairs/)

## Verification

The full search used an RTX 5080. FFTs nominated frequencies; each rejection used an integer bound. Independent controls recovered a published order-44 quadruple’s profiles and produced actual order-44 matrices. A CPU audit of 7,800 sampled quintic models used a different integer quadratic-form certificate. In a separate degree-four test that allowed all four rows to vary, independently implemented GPU and CPU filters agreed on 63,939,356 relative pairings. A second independent full quintic search has not been run. The public package provides regeneration code and a compact per-shard manifest. [Reproduction commands](reproduce.md) · [11,981 shard hashes and counts](results/shard-manifest.tsv.gz) · [CPU audit](results/cpu_spectral_audit.json)

Earlier efforts established other structural reductions for order 2396, including multiplier obstructions and searches for complementary binary sequences. This result concerns this specific fixed-Paley polynomial family. Publication priority and external expert review remain unverified. [Kumar’s search log](https://github.com/vatskishan03/Hadamard/blob/main/search/NOTES.md) · [Davis’s partial results](https://itsdavis.com/solved-conjectures/results/hadamard-2396/)

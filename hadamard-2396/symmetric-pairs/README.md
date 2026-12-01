# A symmetry obstruction for 150 near-Paley profiles at order 2396

**None of the 150 profiles defined below admits two reflection-symmetric binary rows completing the cyclic Goethals–Seidel construction of order 2396.** Each free row may have its own center of reflection. For 37 profiles a second certificate excludes symmetry of the *cross-correlation* even when both rows are asymmetric. The existence of a completion with unrestricted rows remains open. [Background on the construction and open orders](https://arxiv.org/abs/2610.27175)

## Inputs

Work in the additive group of integers modulo 599. Represent a sign row by the set of its negative positions and normalize it to have positive sum. Let `Q` and `N` be the sets of nonzero quadratic residues and nonresidues. The first fixed row is the Paley row with negative set `N`. The second fixed row has negative set `B` from one of these classes.

- **`one`** uses `B = N \ {−1}`.
- **`two-t`** uses `B = (Z/599) \ (N ∪ {1,t})` for a square `t ≠ 1`. Use the smaller integer representative from each pair `{t,t⁻¹}`, which gives 149 profiles.

Negating a sign row or changing its cyclic origin preserves its autocorrelation. Simultaneous dilation permutes the shifts. The checker verifies that the 150 autocorrelations are inequivalent under dilation. The two remaining row sums must have absolute values 19 and 45 in this family. Their normalized negative sets `C,D` have sizes 290 and 277, respectively.

For any set `S`, write `n_S(j) = |S ∩ (S+j)|`. The four sign autocorrelations must sum to zero at every nonzero shift. The four negative sets must therefore contribute 565 ordered differences at each such shift. The Paley set contributes 149, so the target `T(j) = n_C(j) + n_D(j)` is `416 − n_B(j)` for every `j ≠ 0`. Its value at zero is 567.

## Why a small exhaustive calculation suffices

Translate each free row to its own reflection center. Write its binary indicator as a polynomial in the cyclic group ring, where `x⁵⁹⁹ = 1`. The translated rows satisfy `C(x⁻¹) = C(x)` and `D(x⁻¹) = D(x)`, so the autocorrelation equation is `C² + D² = T`. Multiplication here is cyclic convolution.

Let `E` be the pointwise exclusive-or of the two binary rows. In characteristic two, squaring doubles each index, so `E_i = T(2i) mod 2` at every position. As integer vectors, `D = C + E − 2(C pointwise E)`. Substitution into `C²+D² = T` modulo four gives

```text
C² + C E = (T − E²)/2   mod 2.
```

The right-hand side is known. The left-hand side is linear in the binary coefficients of `C`, since squaring is linear in characteristic two. Gaussian elimination on the 300 reflection-symmetric coordinates gives kernel dimension two for each profile. Exactly 76 of the 150 systems are consistent. These yield 304 ordered binary pairs. **None has the two required weights.** An independent implementation uses a finite-field half-trace and enforces even parity for `C` from the outset. It recovers 152 candidates from the same 76 systems and again finds zero weight matches. [Binary elimination](check.py) · [Independent half-trace calculation](half_trace.py)

For each profile the only multipliers preserving the required combined autocorrelation are `+1` and `−1`, as verified by enumerating the 299 distinct actions on nonzero shifts modulo reflection. Hence a completion also cannot have a nonidentity common affine multiplier, even if the two rows translate independently. The only possible nonidentity multiplier would be `−1`, precisely the case excluded above.

## Cross-correlation certificates

Let `ζ` be a primitive 599th root of unity and use lower-case `b,c,d` for the indicator polynomials evaluated at `ζ`. A star denotes conjugation. The target at a nontrivial frequency is `cc* + dd* = F`, where `F = 449 − bb*`. Each certificate gives a prime `q ≡ 3 mod 4`, `q ≡ −1 mod 599`, and a root `r` of the real cyclotomic polynomial modulo `q²` at which `F` is a nonzero multiple of `q`. For instance, `one` uses `q = 86663271109619` and `r = 892869178988349223557287328`. The checker uses trial division to prove primality and integer arithmetic to verify both substitutions. [All 37 certificates](phase-certificates.json)

The rational prime splits in the real cyclotomic field and is inert from there to the full cyclotomic field. Its residue extension is quadratic, with Frobenius acting by conjugation. At the prime selected by `r`, `F` has valuation one. In any integral solution, both `c` and `d` reduce to nonzero elements. If either reduced to zero, both would, and their norms would be divisible by `q²`. Their ratio must therefore have norm `−1` in the residue field. Multiplication by a power of `ζ` leaves that norm unchanged.

If the cyclic cross-correlation of the two free sets were reflection-symmetric about any center, some `ζʲcd*` would be real. Then `ζʲc/d` would reduce to an element of the base field of size `q`, where its quadratic-extension norm is its square. Since `−1` is a nonsquare there, this is impossible. This test establishes the stronger exclusion separately for each of the 37 profiles listed in the certificate file.

## Reproduce

From this directory, run the standard-library checker with Python 3.10 or newer. The independent reconstruction uses `python-flint`.

```sh
python check.py
uv run --no-project --with python-flint python half_trace.py
```

The standard-library checker also enumerates every centered pair for the corresponding length-7, length-11 and length-23 control profiles and compares the results to direct difference counting. For two positive controls it constructs every entry of the full Goethals–Seidel array and checks the full integer Gram matrix. The negative positions in those examples are listed below.

| Matrix order | Paley row | Second row | Third row | Fourth row |
|---|---|---|---|---|
| 28 | 3, 5, 6 | 3, 5 | 2, 5 | 3, 4 |
| 44 | 2, 6, 7, 8, 10 | 2, 6, 7, 8 | 3, 5, 6, 8 | 0, 4, 7 |

# Independent distance audit of all fixed-base, two-sheet IBM bicycle covers

A meet-in-the-middle base-code enumeration and a linear fibre calculation independently reproduce the two sector distances of each of the 21 representatives of the Tanner-graph census. The input is the list of Tanner graph isomorphism representatives with fixed CSS colors in [classes.json](../classes.json). Each representative gives its two sector matrices on 144 qubits, ordered by sheet, with check rows alternating sheet. The count and isomorphism enumeration are separate from this audit. Independent witnesses and exploration counts are in `fibre-results.json`.

| Encoded qubits | Distance | Graph classes | Fixed-base covers in these classes |
| ---: | ---: | ---: | ---: |
| 12 | 6 | 5 | 174 |
| 12 | 8 | 7 | 228 |
| 12 | 12 | 1 | 6 |
| 14 | 6 | 1 | 36 |
| 16 | 6 | 4 | 31 |
| 16 | 8 | 1 | 27 |
| 18 | 6 | 1 | 9 |
| 24 | 6 | 1 | 1 (two disconnected copies) |

## Why the calculation covers every error through weight eleven

Write a two-sheet error as `(v+y, y)`, where addition is binary. Its projection is v. Write an upper copy of an opposite-type check as `[L,R]`, hence its lower copy is `[R,L]`. If H = L+R denotes the base matrix, the necessary and sufficient conditions for zero syndrome are

    Hv = 0,     Hy = Lv.

The weight is |v| + 2|supp(y) outside supp(v)|. All weights are even because each single-sector check matrix has column weight three. For v equal to zero a nonzero lift weighs at least 12, since any nonzero base kernel word weighs at least six.

For a nonzero v of weight at most ten, the choices outside its support cost at least two each. There are at most two to try. After those are fixed, Gaussian elimination solves Hy = Lv for coefficients inside the support. This yields a particular solution and the complete nullspace of the restricted matrix. A point of this affine space is logical exactly when the particular lift or one obtained by adding one nullspace generator lies outside the stabilizer row space. This also detects nontrivial operators whose projection happens to be a stabilizer. Assuming every transferred logical stays nontrivial would be wrong in characteristic two. The program tests nonmembership explicitly.

Base columns use the published six-by-six torus and polynomials A = x^3+y+y^2, B = y^3+x+x^2. For projected weight 2h, sort the nonzero coordinates and split them into two consecutive groups of h. Their binary syndromes must match. `base_words.cpp` indexes all possible upper halves and looks up every anchored lower half, ensuring that the smallest upper coordinate exceeds the largest lower coordinate. Any word containing a qubit in the left block has a translate containing qubit 0. Words confined to the right block have a translate containing qubit 36. Restoring all translations gives 120 base words of weight six, 990 of weight eight and 13,464 of weight ten, per sector. The other sector exchanges the two qubit blocks and negates both torus coordinates. Each enumerated word is checked against the projected matrix before use.

The exceptional distance-12 class (representative 59) excludes all errors through weight eleven. A nontrivial doubled weight-six base word gives a weight-12 witness in each sector. The other 20 classes have explicit weight-six or weight-eight witnesses. All reported witnesses commute with every opposite-type check and fail an exact stabilizer row-space test.

## Replay

```sh
c++ -O3 -std=c++17 base_words.cpp -o base_words
./base_words base-words.txt 10
python fibres.py
```

For a quick replay of the fibre calculation, run `python fibres.py` on the included base-word list. The first two commands independently regenerate that list. The Python checker uses only the standard library. The C++ stage includes roughly ten million upper-half entries at weight ten.

## Relevant earlier constructions

- [Guemard, *Lifts of quantum CSS codes*](https://arxiv.org/abs/2404.16736) defines lifts through the Tanner cone complex and classifies important structured cases.
- [Symons, Rajput & Browne, *Sequences of Bivariate Bicycle Codes from Covering Graphs*](https://arxiv.org/abs/2511.13560) show Gross as a double cover. Their weight-eight [[144,14,14]] construction uses a different base.
- [Nourozi, Mitchell & Koike-Akino, Table I](https://www.merl.com/publications/docs/TR2026-129.pdf) includes a structured affine [[144,12,6]] lift from these exact base polynomials. Their [[144,8,12]] uses a different polynomial base. Degree six and the same torus dimensions alone do not identify a common base.

[Guillaume Lessard’s fold-and-lift method](https://zenodo.org/records/23466098) previously gave an exact low-weight enumeration for quasi-cyclic block codes with an even cyclic factor. The fibre reconstruction here uses the two-sheet block form directly, including for edge assignments that need not preserve translations.

# Independent checks on the quintic search

These identities predict the total number of scanned words and the entire family of structured survivors before reading the final checkpoints. All polynomials are over the field with p = 599 elements. At a root, either sign is permitted independently. [Audit code](search/final_audit.py)

## Why these normalized models cover the claimed families

Translations of a sign word preserve the autocorrelation. Multiplication of its input by a nonzero field element permutes the shifts, and negating the word preserves every correlation. Normalize a nonzero polynomial to monic, permitting an overall change of sign and all fillings of zeros, then translate to remove its next-to-leading coefficient. In the field of order 599, cubing and raising to the fifth power permute all nonzero elements. The nonzero squares and fourth powers coincide, and −1 is a nonsquare.

* For a depressed cubic x³+ax+b, normalize nonzero b to 1. If b=0, the three possible representatives for a are 0, 1 and −1. This gives 602 models.
* For a depressed quartic x⁴+ax²+bx+c, normalize nonzero b to 1. When b=0 and a is nonzero, take a=±1 and leave c free. If a=b=0, take c in {0,1,−1}. This gives 360,002 models.
* For a depressed quintic x⁵+ax³+bx²+cx+d, normalize nonzero d to 1. If d=0, apply cube normalization to nonzero b, then square normalization to nonzero a if b also vanishes, then fourth-power normalization to c if all earlier coefficients vanish. This gives 215,281,801 models.

The term "degree at most five" excludes the zero polynomial. Every lower-degree sign word is included: multiplication by a polynomial square preserves the signs off the added roots, whose signs may be filled to match the original word. A spectral violation found at one frequency also eliminates every affine copy, because the powers are permuted by dilation. Distinct normalized models can yield identical words.

## Counting every zero filling

A monic degree-5 polynomial with r distinct field roots contributes 2ʳ possible sign words, one for each subset of roots. Choose a set of k distinct field elements first. Exactly p^(5−k) monic quintics vanish on that set. The total number of word fillings, counting the polynomial that generated each word, is therefore

$$\sum_{k=0}^5 {p\choose k}p^{5-k}.$$

Exactly one translate of each quintic has zero coefficient of x⁴ because 5 is invertible modulo p. Root counts are translation invariant. Dividing this total by p gives **349,452,487,386** fillings across the monic depressed quintics.

Scaling the variable by u and renormalizing to monic sends (a,b,c,d) in x⁵+ax³+bx²+cx+d to (a/u²,b/u³,c/u⁴,d/u⁵). The only scaled orbits of exceptional length have d=b=0. The origin x⁵ has stabilizer size 598 and contributes two fillings. Every other exceptional representative has stabilizer size 2. Their normalized representatives are a=±1 with arbitrary c, or a=0 and c=±1, giving **1,200** models. Each word has one root at zero and two more for every nonzero quadratic residue y satisfying y²+ay+c=0. Applying that formula gives a total of 8,676 sign choices across the 1,200 representatives.

Divide the depressed total by 598, add half of 8,676 to correct the short orbits, and add 2(1−1/598) for x⁵. The exact total is **584,373,048 fully signed rows** for **215,281,801** affine-normalized polynomial models. The count permits duplicate sign words from different polynomials.

## Predicting the surviving degenerate polynomials

Factor f into monic irreducibles. Discard all even multiplicities and keep one copy of each factor of odd multiplicity. Call the resulting polynomial the parity kernel. If it is linear, f=(x−α)g², with g a monic quadratic. Away from roots of g and the center α, its signs equal the quadratic character of x−α. Choose the center sign to match a Paley row. Then only the signs at the at most two noncentral roots of g can differ. Its absolute row sum is consequently one of 1, 3, or 5, and the fixed-Paley row-sum equation permits only 3 from this set. At all nonzero frequencies the Fourier magnitude is at most √600+4 because a single flipped sign changes any Fourier coefficient by magnitude 2. This lies strictly below √1796, so **every such word of absolute sum 3 passes the nonzero spectral bound**.

Write g=x²+tx+u in depressed coordinates. Vanishing of the x⁴ coefficient gives α=2t. For nonzero constant term the normalization −2tu²=1 leaves 598 choices of u. The families t=0 or u=0 give four additional normalized models. Thus there are 602 parity-linear representatives, whose complete filling pool can be generated directly. [Explicit construction](search/final_audit.py)

There is a short count of the ones that yield absolute row sum 3. Translate α to zero and examine the roots of g up to dilation.

* With two distinct nonzero roots, their ratio t runs over the 597 nonidentity elements of the multiplicative group, identified under t↔t⁻¹. Only −1 is its own inverse, yielding 299 classes. In each class there are two sum-three fillings from changing one noncentral sign, with the center sign determined. When t is a square, changing both noncentral signs and choosing the center sign supplies one more filling. There are 149 such square-ratio classes.
* A double nonzero root gives one class and one sum-three filling. A root at zero and a distinct nonzero root give another class and one filling.
* The other quadratic factors have no noncentral root. They cannot produce absolute row sum 3.

The direct predictions are **301 models** and **749 fillings**, with 2×299+149+2=749. Distinct words can have the same autocorrelation type. The [local inverse theorem](../paley-recovery/proof.md) proves there are exactly **150 distinct types** after relabeling shifts by a common multiplier: one type with one changed sign, and 149 types with two. This proof and count concern the degenerate universe; the full search tests for any additional admissible word.

## Row sums constrain an entirely free partner

In a cyclic Goethals–Seidel construction the squared row sums must total 4p. With one fixed Paley row, whose sum is ±1, the only three absolute partner sums are (3,19,45), (9,17,45), (9,33,35), and (21,27,35). The final degree-≤5 pool contains only the absolute-sum-three types above. Therefore **two low-degree polynomial partners are already impossible**, even with the last sign row free. Its squared sum would have to be 2396−1−9−9 = 2377, strictly between 48² and 49².

An unconditional consequence for any degrees or sign-row origins is that a successful fixed-Paley quartet needs at least two further rows at distance at least 8 from every translated, dilated, signed and zero-completed Paley word. It needs one at distance at least 17. This follows because each flip changes the row sum by at most 2, the middle partner sum is at least 17, and the largest is at least 35.

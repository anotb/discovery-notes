# Recovering sparse sign changes in a Paley row

For a prime \(p\equiv3\bmod4\), the quadratic character \(\chi\) has \(\chi(0)=0\) and \(\chi(-x)=-\chi(x)\). Assume a binary word \(f:\mathbf F_p\to\{\pm1\}\) agrees with \(\chi\) off the origin except at at most \(R\) positions. The central sign is arbitrary. If \(4R^2<p\), its full labeled cyclic autocorrelation determines the word *within that class* up to \(f(x)\mapsto -f(-x)\). The center and orientation are fixed. An unknown shift cannot be recovered from an autocorrelation.

## Using the decoder

Install NumPy. From this directory, pass every integer correlation value in lag order from 0 through \(p-1\). Bit \(i\) of a returned Python integer is one exactly when the sign at \(i\) is −1. For example, the perfect 599-entry profile has two centered reference words.

~~~python
from decoder import recover

words = recover([599] + [-1] * 598, radius=12)
assert len(words) == 2
~~~

The decoder checks the exact integer profile and the edit radius for each candidate. It returns an empty set when an integer profile fails these tests. Each returned word is tested at every lag. The implementation accepts prime lengths congruent to three modulo four. Only the subgroup condition below guarantees a one-dimensional binary kernel.

## Proof of local uniqueness

Write \(f=\chi+d\), \(x^*(i)=x(-i)\), and use juxtaposition for cyclic convolution. For \(r\) actual sign changes, \(d\) has central entry \(\pm1\) and \(r\) further entries \(\pm2\). With \(H=d^*-d\) and \(C=ff^*\),

\[
C-\chi\chi^*=\chi H+dd^*,\qquad
\chi^*\chi=p\delta_0-\mathbf 1,\qquad\sum_i H(i)=0 .
\]

Subtract \((1+4R)\delta_0\) from the first residual and convolve with \(\chi^*\). The result is \(pH\) plus coordinatewise error at most \(4r^2+4(R-r)\leq4R^2\). Indeed \(dd^*(0)=1+4r\) and its off-origin absolute sum is bounded by \((1+2r)^2-(1+4r)=4r^2\). At each coordinate \(H\) is even, so division by \(2p\) and nearest-integer rounding recovers \(H/2\). The odd part \(O=(f-f^*)/2=\chi-H/2\) and the support \(S\) of the even part \(E=(f+f^*)/2\) follow. That support consists of the origin and pairs with exactly one edit.

The identity \(E^2=C+O^2\) then determines \(E\) up to sign. If \(E'\) is another solution, evaluation at a primitive \(p\)-th root of unity in the complex cyclotomic field gives \(E'=\pm E\) there. The corresponding polynomial difference over the rationals has degree at most \(p-1\) and is a multiple of \(1+X+\cdots+X^{p-1}\). Its coefficients are constant, and one is zero because both even parts vanish outside \(S\), which has size at most \(1+2R<p\). This gives \(E'=\pm E\) coefficient by coefficient and the stated signed-reversal ambiguity.

## A binary linear decoder at length 599

The even part takes values \(\pm1\) on \(S\). Represent it as \(E=P-2Q\), where \(P=1_S\), and \(Q\) is an even binary indicator supported on \(S\). From the known \(K=E^2\),

\[
(K-P^2)/4\bmod2 \ =\ Q(X^2)+P Q
\quad\text{in }\mathbf F_2[X]/(X^p-1).
\]

The right side is linear in \(Q\), since squaring doubles exponents in characteristic two. Solve for one binary variable per antipodal pair and one for the origin. For ordinary odd primes a larger nullspace can be enumerated and checked against the exact integer input.

For \(p=599\), \(2^{299}=1\), \(2^{13}=405\) and \(2^{23}=212\) modulo \(p\). Hence the order is 299 and adjoining \(-1\) to the powers of 2 covers all 598 nonzero residues. In the subring of reversal-invariant elements, evaluation at a primitive \(p\)-th root and at 1 identifies this algebra with \(\mathbf F_{2^{299}}\times\mathbf F_2\). Equivalently, vanishing at any nontrivial root propagates to every nontrivial root by doubling and inversion. Since \(P\) has odd mass and proper nonempty support, it is nonzero in both field factors. Thus \(P\) is a unit.

For a homogeneous solution put \(D=Q/P\). Then \(D^2=D\). Reversal symmetry gives \(D_i=D_{-i}\), and the equation gives \(D_i=D_{2i}\). Transitivity makes the coefficients constant on nonzero positions, giving exactly four idempotents: \(0,\delta_0,\mathbf1,\mathbf1+\delta_0\). Consequently \(Q\) is one of \(0,P,\mathbf1,\mathbf1+P\), since \(P\mathbf1=\mathbf1\). Only \(0,P\) are supported on \(S\). This proves that the linear system has exactly two solutions for any valid input; they complement one another on \(S\). A final integer autocorrelation check rejects invalid targets. The same argument applies whenever \(\langle2,-1\rangle=\mathbf F_p^\times\).

## Verification and scope

~~~sh
python test_inverse.py
~~~

Only NumPy and the standard library are required. The tests group all centered words within the guaranteed radii for \(p=3,7,11,19,23,31,43\) and verify that each profile is shared by precisely the two signed reversals. At lengths up to 23 they also exercise the decoder on every such word. At 599 the tests reconstruct 256 held-out words with 0–12 edits, including antipodal double flips. Every linear system had nullity one and both returned words gave the complete integer profile. The script tests an inconsistent symmetric profile, asymmetric data and invalid parameter types. See `checks.json` for a recorded run.

The radius is sufficient. Global uniqueness would be false even after allowing every affine relabeling and global sign: at \(p=31\) the maximal-length binary word `1000010010110011111000110111010` and the standard signed Paley word both have every off-peak correlation equal to −1. Their minimum distance under all affine relabelings and both signs is 10. The test regenerates this example from its recurrence and verifies all claims.

Elser already gives explicit Frobenius-based recovery for an *everywhere binary*, reflection-symmetric word (equations 12–15). The known sparse support here adds a \(P Q\) term, which needs the preceding kernel analysis. Crystallographic and finite-alphabet phase retrieval already connect equal cyclic autocorrelations with homometry. Reference-assisted holography also predates this work, typically using a spatially separate known reference. The sources checked did not establish whether the exact Paley-neighborhood radius or this known-support binary decoder appeared earlier. Priority and practical use with noisy observations remain unverified. [Elser, *The complexity of bit retrieval*](https://arxiv.org/abs/1601.03428) · [Bendory and Edidin, *Toward a mathematical theory of the crystallographic phase retrieval problem*](https://epubs.siam.org/doi/10.1137/20M132136X) · [Finite alphabet phase retrieval](https://www.sciencedirect.com/science/article/pii/S1063520323000325) · [Barmherzig et al., holographic reference design](https://arxiv.org/abs/1901.06453).

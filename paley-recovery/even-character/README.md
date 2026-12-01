# Recovery when the quadratic character is even

For every prime $p\equiv1\pmod 4$, fix the center and orientation of the quadratic character $\chi$, with $\chi(0)=0$. A binary sign word $f$ differs from $\chi$ at most $R$ times away from zero and takes either sign at zero. Its exact cyclic autocorrelation is $C$. The reference here is even, so reversing a word about its center leaves it in the same neighborhood.

* If $4R^2+2|\sum f|<p$, then $C$ determines the word up to reversal among all words in this neighborhood. The sum magnitude is observable as $\sqrt{\sum C}$. A uniform sufficient condition, independent of the word, is $4R^2+4R+2<p$.
* With the **signed** row sum known, $4R^2<p$ suffices. At the same radius without that sign, the data determine at most two reversal classes, hence at most four words.

The possible second class is necessary. At $p=5$ and $R=1$, consider the two rows $(+,+,-,-,+)$ and $(+,-,-,-,+)$, indexed starting at zero. The first has no noncentral flips from the reference and the second has one. Both give autocorrelation $(5,1,-3,-3,1)$, yet their row sums are $+1$ and $-1$. Reversal preserves the sum. Including the reversal of the second row gives exactly three compatible words.

## Proof

Write $*$ for cyclic convolution and $a^\vee(x)=a(-x)$. The quadratic-character identity $\chi^\vee*\chi=p\delta-\mathbf1$ also holds for these primes. Here $\chi^\vee=\chi$. Put $d=f-\chi$, $h=d+d^\vee$, and define

$$
T=\chi^\vee*\left[C-\chi*\chi^\vee-(1+4R)\delta\right].
$$

Expanding $C$ and using $\sum\chi=0$ gives $T=p h-2(\sum f)\mathbf1+e$. The error satisfies $\|e\|_\infty\le4R^2$. Indeed, if the word uses $r\le R$ flips, $d*d^\vee$ has center $1+4r$ and off-center absolute sum at most $4r^2$. Therefore convolving its difference from $(1+4R)\delta$ with $\chi^\vee$ contributes at most $4r^2+4(R-r)\le4R^2$ per entry.

Every entry of $h$ is even. Under the first condition, nearest-even rounding of $T/p$ recovers $h$. If the signed row sum is known, add $2\sum f$ before dividing, and use the weaker radius condition. Without the sign, try both possible offsets. Each offset permits at most one even sequence $h$.

Once $h$ is fixed, $u=h/2$ and $d*d^\vee=C-\chi*\chi^\vee-\chi*h$ are known. The odd part $v=(d-d^\vee)/2$ obeys $v*v=u*u-d*d^\vee$. If two candidates have the same convolution square, evaluation at a primitive $p$th root of unity gives equal or opposite values in the cyclotomic field. The difference or sum of their coefficient polynomials is therefore divisible by $1+X+\dots+X^{p-1}$. Its degree is at most $p-1$, so its coefficients are constant. Both candidates are odd and have sum zero. The constant vanishes. The only choices for $v$ are thus $v$ and $-v$, giving $f$ and its ordinary reversal.

## Check

Run `python check.py` with the Python standard library. It exhausts the sign words in three small prime neighborhoods, compares every full autocorrelation and tests both recovery regimes on 601-entry rows. The decoder reconstructs antipodal flip counts before verifying the surviving words at every lag. It accepts a signed row sum when supplied. The claims are for exact data and a specified Paley center and orientation. [Companion result for odd characters and related work](../proof.md)

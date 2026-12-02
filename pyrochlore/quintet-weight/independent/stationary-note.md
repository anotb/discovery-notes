## An absolute lower bound at any energy

Every stationary state of the same infinite magnet has average quintet probability greater than **1 in 6,000,000**. The statement includes excited eigenstates and equilibrium mixtures. It concerns the probability averaged over tetrahedra.

Let $R_{b,i}$ be the spin-three-halves projector on the face opposite site $i$ of tetrahedron $b$. For a central tetrahedron $t$, let $r_t$ count how many of its four outer triples have spin three-halves. The four terms commute. Averaging $r_t$ over centers gives the sum of the four face projector expectations per tetrahedron. On four spin halves the sum is $4P_1/3+4P_2$, as follows by summing the four triple Casimirs. Here $P_1$ and $P_2$ are the single tetrahedron triplet and quintet projectors. Hence $\overline r=4p_1/3+4q$. Equivalently, $\overline r=2+8e/3$, so $\overline{V+3-3r/2}=0$.

Write $d=\overline{\langle(r_t-1)^2\rangle}$. A second family of positive star matrices establishes

$$
V+3-\frac32r-\frac74(r-1)^2+\frac1{256}
+4096(P+\sum_i P_i)+78[V,P]^\dagger[V,P]\succeq0 .
$$

After spatial averaging, stationarity and the same ninth-moment bound as above give

$$
\tfrac74 d\le\tfrac1{256}+20480q+78 C^{2/9}q^{8/9}.
$$

Now fix a tetrahedron $b$. Its four neighbors $t_i$ have counts $r_{t_i}=R_{b,i}+k_i$, where $k_i$ adds the three other outer face projectors near $t_i$. All twelve outside tetrahedra have the same orientation as $b$. None coincide, since the diamond lattice has no four-cycle, and same-orientation tetrahedra have no spin sites in common. Thus the $k_i$ commute with one another and with every spin of $b$ and have eigenvalues in $\{0,1,2,3\}$. A count 2 or 3 can only increase $(R_{b,i}+k_i-1)^2$ over the value for count 1.

It remains to check sixteen patterns of binary values for the $k_i$. For each one,

$$
\sum_{i=1}^4 (R_{b,i}+k_i-1)^2\succeq P_{1,b}/3.
$$

The bit-basis checker constructs each face projector as the average of the six permutations of three spins. It proves positive semidefiniteness using the integer coefficients of the characteristic polynomial of a symmetric $16\times16$ matrix. Averaging this inequality over $b$, each neighboring center is counted four times, so $p_1\le12d$. Also $|\overline r-1|\le\sqrt{d}$ by Cauchy–Schwarz. The face identity now gives $p_1\ge(3/4)(1-\sqrt d)-3q$.

At $q\le1/6000000$ the certified upper bound on $d$ is strictly below $1/21$. Then $\sqrt d<7/32$, and the last lower bound on $p_1$ exceeds $12/21$. The two triplet bounds disagree. The verifier checks these comparisons using rational arithmetic. [Independent all-energy calculation](stationary.py) · [Sixteen face patterns](faces.py)

# Measuring the conditional HCl energy at fixed total charge

Suppose the 20-qubit hydrogen chloride state has 18 electrons, but its two spin populations may be uncertain. The target is its energy **conditional on nine electrons of each spin**. The minimum number of fixed product measurement settings depends on whether different spin populations can interfere.

| Possible inputs, all with 18 electrons | Arbitrary single-qubit axes | Local X, Y or Z axes |
| --- | ---: | ---: |
| Mixtures with no coherence between spin populations | 1 | 4 |
| Arbitrary coherent superpositions or mixtures | 3 | 5 |

All four numbers are exact for the archived Hamiltonian. They permit arbitrary classical processing of the full outcome probabilities and assume positive target-sector weight. The same settings yield both the numerator and denominator. A ratio of finite-shot estimates can be noisy, particularly when the sector is rare. [Original Hamiltonian](https://arxiv.org/abs/1701.08213) · [One-hole energy measurement](../../)

Let $P$ select nine electrons of each spin and write $K=PHP$. On the 190-dimensional two-hole space, 100 basis states have one hole per spin block and 45 have both holes up or both down for each of those two possibilities. The quantity of interest is $\operatorname{Tr}(\rho K)/\operatorname{Tr}(\rho P)$. On any open set of full-rank allowed states, exact identifiability of this ratio implies identifiability of both observables. Indeed, an invisible traceless perturbation $B$ must satisfy $\operatorname{Tr}(BK)\operatorname{Tr}(\rho P)=\operatorname{Tr}(BP)\operatorname{Tr}(\rho K)$ throughout the open set. The ratio takes different values there, so both traces involving $B$ vanish. Linear algebra then places both observables in the real span of the measured effects, restricted to the allowed state space. This argument also covers promises that the unwanted population is positive but arbitrarily small.

## Measuring both quantities

Take the single tilted axis $A=cZ+sX$ with $c=3/5$, $s=4/5$. For outcomes $u_i=\pm1$ set $d_i=(u_i+c)/(2c)$ and $f_{ij}=(u_i+c)(u_j+c)/s^2$. These scores give populations and real coherences of a hole in a one-hole block. Use the products across blocks with the original molecular coefficients for the numerator, and use $\sum_{a,c}d_a d_c$ for the denominator.

When both holes sit in one spin block the other is the unique fully occupied state. The mean of every $d_i$ and $f_{ij}$ in that vacuum of holes is zero, so this block's entire contribution vanishes. Thus the one setting already recovers the target for mixtures over spin populations. For coherent inputs repeat the setting with a common azimuth added to **all up-spin readout axes** at $0,2\pi/3,4\pi/3$, and average the scores. Coherences between different up-hole counts acquire phases $e^{\mathrm{i}h\Delta 2\pi/3}$, where $\Delta$ is one of $-2,-1,1,2$. Their sum vanishes. The within-sector matrix elements stay fixed.

The four Pauli settings for incoherent inputs are $ZZ,ZX,XZ,XX$, with one axis specified for each spin block. A Z readout tests for a hole at $i$ and an X-pair parity reads the real transfer on $i,j$. For coherent inputs add $YX$. Only terms containing an X-pair in each block use the new basis. For these terms average the $XX$ and $YX$ scores. In the up block this replaces $X_iX_j$ by $(X_iX_j+Y_iY_j)/2$, which exchanges two unlike bits and annihilates equal bits. Fixed total charge then forces the down-block flip to conserve its hole number as well. Terms with an entire block measured in Z already preserve the other block's hole number on the fixed-charge subspace.

## Why four Pauli settings fail on a coherent input

Restrict both holes to orbitals 0 and 1 of either spin block. In the four target states one hole in each pair encodes two logical qubits. A physical Pauli setting detects at most one two-body logical Pauli direction: a pair containing a Z axis sees only the hole-position diagonal, and a transverse pair sees only one of logical X or Y. The source has nonzero logical $XX,XZ,ZX,ZZ$ coefficients. Any four-setting proposal must dedicate one setting to each. [Four-Pauli lower bound](../../four-pauli.md)

Only the logical $XX$ setting is transverse on all four physical sites. A four-bit complement coherence is read entirely by that setting, through its unique four-site parity; all its complement matrix elements have equal absolute value. The energy swaps complementary pairs of target hole positions with a nonzero amplitude, but the same setting then inevitably couples the state with both holes up to the state with both holes down. The conditional numerator vanishes between those excluded states. The other three settings cannot cancel this matrix element, since each has a physical Z on at least one changed site. This proves five are necessary. The four logical directions already give the lower bound in the incoherent case.

## Why two arbitrary bases also fail

Write $a,b$ for distinct up orbitals and $c,d$ for distinct down orbitals. Consider four changed sites on which the source coefficient of the double transfer is nonzero. The complementary matrix elements $K_{ac,bd}$ and $K_{ad,bc}$ are both nonzero. The third one, $K_{ab,cd}$, is zero: both endpoints are outside the target. Think of the remaining sites as filled spectators. The source has 593 such rectangles. Together they cover each of the 100 up-down pairs at least five times. [Exact source counts](receipt.json)

In a fixed product setting, all three complement transitions have a common real amplitude times an orientation-dependent phase. Each local off-diagonal factor changes sign when its outcome is reversed, for either flip orientation. All three transitions therefore have the same outcome-sign dependence and the same product of transverse magnitudes. A zero transverse magnitude or a zero amplitude would suppress all three for that setting. To cancel the unwanted element while producing the other two, both settings must have nonzero amplitudes and must be transverse on all four sites. The covering property makes every site transverse in both putative settings.

Let $\delta_i$ be the change of azimuth at site $i$ between these two bases. The phase change for $ab\leftrightarrow cd$ is $\delta_a+\delta_b-\delta_c-\delta_d$ in one orientation. For $ac\leftrightarrow bd$ the change differs from this by $2(\delta_c-\delta_b)$. If $\delta_c-\delta_b$ were zero modulo $\pi$, cancellation of the unwanted element would cancel this wanted element too. Taking both orientations of both wanted coherences gives the same conclusion for the four cross pairs. Thus the two settings see **linearly independent real quadratures** of every up-down single transfer.

For each of the two settings, choose the filled state as the local reference. After removing the site azimuth, the ratio of the hole to the filled amplitude in a readout is a real binary variable $x_i$. Under the filled-state readout distribution it has mean zero and second moment one. Thus $x_i^2=1+b_i x_i$ for a real $b_i$, possibly zero. For the real-valued outcome score $g$ of this setting put $t_L=\mathbb{E}_{\mathrm{filled}}[g\prod_{i\in L}x_i]$. The constant is $t_\varnothing$. The site variables are independent under this reference distribution, although the scores need not factor.

The unwanted matrix element for transferring a hole between up $a$ and down $c$ with a common hole at any other site $j$ is the site's transfer phase times $t_{ac}+b_j t_{acj}$. One endpoint of that transfer is outside the target. The two phases are linearly independent over the reals, so the coefficient must vanish separately in each setting. Using $j=b$ for the pair $a,c$ and $j=a$ for the pair $b,c$ gives $b_a t_{ac}=b_b t_{bc}$. Exchanging two down indices gives $b_c t_{ac}=b_d t_{ad}$. Consequently $b_a b_c t_{ac}$ is constant over all cross pairs. This used no division by $b_i$ and includes equatorial axes.

The diagonal for holes at $a,c$ in this setting is

$$
\mathbb{E}_{\mathrm{filled}}[g x_a^2 x_c^2]
=t_\varnothing+b_a t_a+b_c t_c+b_a b_c t_{ac}.
$$

It is the sum of a constant, a term depending only on $a$, and one depending only on $c$. The sum of the two proposed scores therefore has zero diagonal contrast on every up-down rectangle. The diagonal of the source has logical $ZZ$ coefficient **1.79945150754639917 hartree** on orbitals 0 and 1 of each spin. This excludes two settings and proves the three-setting protocol optimal.

## Replay

Run `python check.py` here with the Python standard library. The program reads the source Hamiltonian and reconstructs both measured operators on all 190 two-hole configurations. It checks all 36,100 matrix entries for the coherent protocols, the appropriate diagonal blocks for the incoherent protocols, and the lower-bound witnesses. [Verifier](check.py) · [Recorded output](receipt.json)

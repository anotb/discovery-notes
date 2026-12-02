# Four currents for an unknown mix of cooling times

Apply 1.086, 1.042, 0.989 and 0.883 times the required mean current, each for a quarter of the charging window. These currents deliver the required charge exactly.

For **every positive mixture of exponential cooling kernels**, the peak temperature rise stays within **23.4833%** of the lowest peak attainable by any current waveform that knows the mixture. Constant current has a worst-case excess of at least **24.4094%**. These are guarantees for the ambient-start linear model with power proportional to current squared. The comparison allows arbitrary nonnegative current without a current or slew limit. The four-stage waveform need not improve on constant current for a particular thermal network.

The temperature response to a current \(I\) is \(T_K[I](t)=\int_0^t K(t-s)I(s)^2ds\). Time and charge both equal one. Write \(K(u)=\int e^{-\lambda u}\mu(d\lambda)\), with positive spectral weights, nonzero finite integrated response \(\int_0^1 K(u)du\), and \(H_K=\inf_{\int J=1}\max_s T_K[J](s)\). The check covers continuous distributions of time constants and arbitrary finite or countable positive sums.

A second calculation using Arb, exact rational two-bin mixture weights and a different cooling-rate grid sharpens the upper bound to **23.4222%**. [Independent replay](../../audit/mixture/universal_four.py)

## From all times to four stage ends

Let \(P_i=I_i^2\) and \(t_i\) be the end of stage \(i\). During stage \(j\), a mode's temperature derivative has the sign of

\[
A_j(\lambda)=P_1-\sum_{i<j}(P_i-P_{i+1})e^{\lambda t_i}.
\]

Precisely, its derivative is \(e^{-\lambda t} A_j(\lambda)\). Since powers decrease, \(A_j\) decreases with cooling rate. All faster modes with negative derivative decay faster than slower modes with positive derivative. If the mixture derivative is positive at an interior time it stays positive for the rest of the stage: compare the extra factor \(e^{-\lambda h}\) with its value at the sign-change rate. Thus a stage's maximum occurs at an endpoint. This also holds for a general positive spectrum by integration, or by approximation with finite mixtures and convergence of the endpoint and every fixed-time response.

## Lower bounding the informed comparator

At a fixed challenge endpoint \(t\), write \(N_\lambda=T_\lambda[I](t)>0\), \(N=\int N_\lambda\,d\mu\), and normalize the spectrum to the probability \(p(d\lambda)=N_\lambda\mu(d\lambda)/N\). Take a probability measure \(\nu\) on reversed test time \(r=1-s\). For \(v=1-u\), define

\[
W_\lambda(v)=\int_0^v e^{-\lambda(v-r)}\nu(dr),\qquad
W(v)=\int\frac{W_\lambda(v)}{N_\lambda}\,p(d\lambda).
\]

Since the peak of an informed current \(J\) dominates its \(\nu\)-averaged temperature, changing integration order gives \(\max_s T_K[J](s)\ge N\int_0^1 W(v)J(1-v)^2dv\). Cauchy–Schwarz and the charge constraint now give

\[
\frac{N}{H_K}\le\int_0^1\frac{dv}{W(v)}.
\]

## Why checking pairs covers every positive spectrum

Group spectra according to the moment \(z=\int \phi(\lambda)p(d\lambda)\) with \(\phi(\lambda)=1/(1+e^{-\lambda/2})\). Divide \([1/2,1]\) into 64 equal bins. Each endpoint and moment bin has one test measure \(\nu\), stored as eight masses on equal intervals of reversed time and a mass at zero. Normalize the nine positive integers by their sum.

The verifier partitions the rate axis into bounded intervals and one infinite tail. In rate bin \(i\) it bounds \(\phi\) inside \([l_i,h_i]\), and bounds \(W_\lambda(v)/N_\lambda\) from below in each of 512 time cells. If \(z\) belongs to \([a,b]\), the unknown bin probabilities \(p_i\) obey

\[
\sum p_i l_i\le b,\qquad \sum p_i h_i\ge a,\qquad
p_i\ge0,\quad\sum p_i=1.
\]

Both moment inequalities cannot be equalities because \(a<b\) and \(l_i\le h_i\). A vertex of this polytope therefore uses at most two nonzero bin probabilities. The upper sum of reciprocals is convex in the probabilities; its maximum is attained at a vertex. Enumerating all single bins and all bin pairs at both end weights covers the polytope. This reduction applies to the bound, without assuming a two-pole worst thermal network.

## Interval arithmetic in the checker

Internally divide both \(W_\lambda\) and \(N_\lambda\) by \(F_\lambda=(1-e^{-\lambda})/\lambda\). Over a time step of width \(d\) with test density \(c\), the normalized state becomes

\[
e^{-\lambda d}W_{\rm old}+c\frac{1-e^{-\lambda d}}{1-e^{-\lambda}}.
\]

The decay decreases with rate. The normalized mass fraction increases with rate for \(0<d\le1\), since the exponential density conditioned on \([0,1]\) shifts toward zero. The initial atom contributes its mass times \(1/F_\lambda\), also increasing. These monotonicities bound each increment on closed rate intervals, including limits zero and infinity. The verifier also uses the equivalent convex blend with the local equilibrium \(c/(1-e^{-\lambda})\); the stronger of the two lower bounds is valid. The normalized state between two step endpoints is monotone. Lower endpoint enclosures consequently bound every time within that step. For the candidate denominator the checker bounds each stage contribution from above. Decimal exponential enclosures, directed conversion to integers, integer sums, and rounded-outward interval weights complete the calculation.

## The constant-current counterexample

For \(K(u)=F e^{-Fu}+k e^{-Bu}\), unit current peaks at \(1-e^{-F}+k(1-e^{-B})/B\). Compare it with \(J(t)=e^{-kt/2}/Q\), where \(Q=2(1-e^{-k/2})/k\). Set \(U=QJ\). Then \(U^2+k\int_0^t U^2=1\), \(F T_F[U](t)\le F U(t)^2/(F-k)\) for \(F>k\), and \(T_B[U](t)\le\int_0^t U^2\). Hence the informed optimum is at most \(F/((F-k)Q^2)\). With \(k=1.226\), \(F=500,B=0.01\) already force constant-current regret above 1.237656, strictly greater than the four-stage upper bound. With \(F=100000,B=0.00001\) the lower bound rises to 1.244094.

The separation also holds with \(F=100\), \(B=0.02\), and \(k=1.245\). For a ten-minute window these are time constants of six seconds and eight hours twenty minutes. Using \(J(t)\) proportional to \(e^{-1.2054t/2}\), the checker encloses its exact two-exponential response on 16,384 time cells and gets a constant-current ratio above 1.235518.

```sh
python -m pip install numpy
python certify.py
python constant_witness.py
```

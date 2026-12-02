# A lower bound for two cooling times

Fix a dimensionless charging horizon of one and charge one. For rate λ and current I, write Tλ(t) for the convolution of I² with exp(−λt). The search uses single-rate responses and two-rate responses F T_F(t) + k T_B(t), with positive finite F, B, k. Scaling an entire thermal kernel leaves its ratio to its own oracle unchanged.

## A feasible comparator for each two-rate model

Let a = max(0, 1 − 2 ln(2)/k), c = 1/sqrt(1+ka), and u(t) = c exp(−k max(0,t−a)/2). For every t,

    u(t)² + k ∫₀ᵗ u(s)² ds ≤ 1.

For t ≤ a this follows from c²(1+kt) ≤ 1. After a the left side is constant. The charge carried by u is Q = 2(1−exp(−k/2))/k for k ≤ 2 ln(2) and Q = sqrt(k+1−2 ln(2))/k otherwise.

For s ≤ t, u(s)² ≤ exp(k(t−s))u(t)². Hence F T_F[u](t) ≤ F u(t)²/(F−k) when F>k. Also T_B[u](t) ≤ ∫₀ᵗ u². The unit-charge comparator u/Q therefore peaks no higher than U = F/((F−k)Q²) on this finite two-pole system. Using U as the comparison denominator is conservative, even if another current charges more efficiently.

## Dual certificate

Suppose a unit-charge waveform attains competitive ratio R. At any observation time its temperature divided by a feasible comparator's peak is at most R. Sum these inequalities against a positive measure on pairs (response, observation time), of total mass M. Fubini gives ∫ W(s) I(s)² ds ≤ M R, where W is the sum of the normalized response kernels integrated over future observation times. Weighted Cauchy–Schwarz gives 1 ≤ (∫ W I²)(∫1/W). Thus any valid upper bound on ∫1/W gives a lower bound on R.

The witness splits the unit interval at t_j=(j/512)² and stores source kinds, rates and weights as exact integers. Each entry has its observation time uniform in its interval except the entry marked atom, whose time is the right endpoint. s means a single finite rate. m chooses the two-rate response above with the listed k. The historical label inf is a single finite rate F in this verifier. With cap_scalar, every s entry above F also uses the finite F. The programs use ordinary single-rate oracle peaks H=(λ/(λ+1−ln2)²) on the λ>ln2 branch.

For a two-rate source of weight v supported on [a,b], the slow exponential is at least exp(−B), because the horizon is one. Its dual contribution is bounded below by (v k exp(−B)/U) times the proportion of the observation interval lying after s. The fast contribution within [a,b] is C(1−exp(−F(b−s))) with C=v/((b−a)U). A fast-only source yields the same inequality with C=v/(b−a) because F H_*(F)<1.

Let C_j denote this local constant, taken to be zero in a purely scalar interval whose kernel is evaluated directly. At each right endpoint add a single-rate F observation atom of mass max(0,C_j−C_{j+1})/F, with C_{n+1}=0. By backward induction on intervals the fast contribution from all future sources and added atoms is at least C_j throughout interval j. The extra masses are included in M. This proof uses finite positive cooling times everywhere.

The single-rate uniform terms are growing exponentials before their observation interval and concave inside it. A single-rate point mass contributes a growing exponential up to its observation. For each subinterval of length h bound the positive part of the second derivative above by the sum of λ² times right-endpoint values of the growing exponentials. If the resulting bound is D, the computed weight minorant is above its endpoint chord minus Dh²/8. The reciprocal of that positive affine minorant is convex, so a trapezoid bounds the reciprocal integral above. Discontinuities use the one-sided values in each interval. All decimals and exponentials in the final test are outward-enclosed by Arb.

    uv run --with python-flint python verify_mixture.py

This gives R ≥ 1.11209120312087572 with F=10⁸ and B=10⁻⁶. For an ordinary range of dimensionless rates, verify(fast=1000, slow_denominator=50, cap_scalar=True) gives R ≥ 1.10488013318897313 using only rates in [0.02,1000]. On a ten-minute horizon that corresponds to time constants from 0.6 seconds to 8 h 20 min. These lower bounds concern an ideal linear heat model with constant resistance and collocated readout. They do not establish a particular charging policy's performance in a battery.

A separate interval calculation integrates the finite mass contributions explicitly. For rates from 0.02 to 1,000, it strengthens the bound to **1.10799435644**. [Independent kernel calculation](../audit/mixture/finite_dual.py)

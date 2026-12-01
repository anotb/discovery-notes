# Fewer silent logical failures across three physical noise rates

![Which of three schedule families has the smallest leading silent-error coefficient as idle and reset/readout noise change relative to CNOT noise. The marked points give each family a strict win.](noise-map.png)

[Recreate the map from the integer coefficients](plot_noise_map.py).

In a single round of the [[90,8,10]] bicycle memory, every minimum silent failure of the selected gate schedule requires **at least two faulty CNOTs**. The reference schedule admits minimum failures from idle noise alone. Both circuits have distance nine. The two gate orders, circuit and memory bases are specified in the [main comparison](README.md).

Let the CNOT depolarizing rate be `t·g`, the idle depolarizing rate `t·i`, and the reset/readout flip rate `t·s`. All locations are independent. The three relative rates are arbitrary nonnegative constants, and `t` approaches zero. Average an X-memory experiment and a Z-memory experiment with equal weight. Write the probability that every detector is silent and some logical bit flips as

$$
P_{\rm silent}(t;g,i,s)=\frac{t^9}{2\cdot15^9} F(g,i,s)+O(t^{10}).
$$

For these two schedules, at every such noise ratio,

$$
F_{\rm selected}(g,i,s)\ \le\ \frac{35,044}{59,707} F_{\rm reference}(g,i,s).
$$

Where the reference's ninth-order coefficient is positive, this guarantees a reduction exceeding **41.30%**. Equal rates give **69.0766%**. The bound comes from comparing polynomial coefficients individually. It is conservative for mixtures of channels and does not assert a noise ratio that attains it. If only reset/readout noise remains, both ninth-order coefficients vanish. The comparison concerns the leading term of the silent event. The decoded-error comparison in the main report and finite operating error rates require separate calculations.

## Counting the coefficients

A physical fault has a signature consisting of its detector flips and logical flips. For each nonzero signature $j$, count all physical Pauli outcomes that realize it. Write its linear rate in units of $t/15$ as $a_jg+b_ji+c_js$. At each CNOT, each of the 15 nonidentity two-qubit Paulis contributes one unit to $a_j$. At each idle, each of three single-qubit Paulis contributes five units to $b_j$. Each modeled reset or readout flip contributes 15 units to $c_j$.

For each of the two memory bases, enumerate every set of nine different signatures whose detector masks cancel and whose logical mask is nonzero. Two signatures in a minimum set cannot come from the same physical location. Otherwise composing their local Paulis gives a single allowed Pauli or identity with the same combined flips, yielding a shorter logical fault. Consequently the contribution of a minimum set is the product of its nine linear rates. Summing these products over both memory bases produces $F$. The factor of two in the probability formula averages the bases.

Among the 55 monomials of total degree nine, 52 occur in the reference polynomial and 35 in the selected one. All 52 coefficients decrease strictly, including the 17 that become zero. Every other coefficient is zero in both. With nonnegative rates, the largest ratio between corresponding nonzero-reference coefficients bounds the ratio of the polynomials. [All integer coefficients](noise_channels.json)

| Monomial | Reference coefficient | Selected coefficient |
|---|---:|---:|
| $i^9$ | 225,000,000,000 | 0 |
| $g^9$ | 1,092,542,791,680 | 406,648,258,560 |
| $g^6s^3$, the largest coefficient ratio | 74,285,061,120,000 | 43,600,343,040,000 |
| Sum over all monomials, evaluated at $(1,1,1)$ | 5,945,449,908,799,080 | 1,838,534,810,060,160 |

## Choosing a uniform schedule

For **strictly positive** CNOT, idle and reset/readout error rates, the best leading silent-error probability among the 8,496 legal uniform schedules can be found by evaluating three polynomials and choosing the smallest. Each row below gives one representative; exchanging it for any of the other seven members of its class gives the same polynomial.

| Class | X-check slots | Z-check slots | A relative rate vector $(g,i,s)$ where this class is uniquely best |
|---|---|---|---|
| A | 2, 1, 4, 6, 0, 3 | 0, 6, 3, 4, 5, 2 | (1, 1, 1) |
| B | 2, 1, 4, 0, 3, 6 | 6, 3, 0, 4, 5, 2 | (1, 2, 1) |
| C | 3, 1, 5, 0, 4, 6 | 6, 2, 0, 3, 5, 1 | (8, 1, 50) |

The complete one-round search gives a silent logical witness with at most eight faults for 8,336 schedules. With every physical channel active, that witness has positive probability and lowers the leading exponent in at least one of the two bases. All remaining 160 schedules have distance nine in both bases. Expanding the two-basis polynomials for these schedules gives 13 distinct polynomials. For each of the other ten polynomials, at least one of A, B and C has every coefficient less than or equal to the corresponding coefficient, with at least one strict inequality. This proves that one of the three wins for all strictly positive rate triples. The three examples in the table verify that each can win strictly; other ratios can give ties. On a coordinate plane a fault class disappears and the excluded schedules' exponents may change. The finite classification applies in the interior.

The certificate contains the 13 integer coefficient vectors and the list of all 160 schedule-to-class assignments. A coefficient key such as `6,0,3` denotes the powers of CNOT, idle, and reset/readout error rates in that order. Every listed polynomial sums the X and Z memory bases and uses the common probability denominator $2\cdot15^9$. [Coefficient tables and schedules](noise_channels.json)

## Replay

From this directory, use the pinned upstream checkout and Python environment in the [setup instructions](README.md#reproduce).

```sh
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 .venv/bin/python noise_channels.py ./tropidist
```

The default run reconstructs the reference and class A examples in both bases and compares them to the certificate. It checks Stim's list of individual physical Pauli outcomes against an independent forward propagation for each channel. The two weight calculations share the upstream fault-set enumerator.

- `python3 noise_channels.py --certificate` uses only the Python standard library to check the 13-way coefficient comparison, the 160 distinct schedule assignments, all three winning examples, and the fraction above.
- `python3 noise_channels.py --rates 1 2 1` evaluates the certificate for a chosen strictly positive CNOT, idle and reset/readout ratio and prints the winning class, an example gate schedule and the exact basis-averaged coefficient. Integers, decimals and fractions are accepted.
- Add `--qualifiers` to the full environment's replay command to reconstruct all 160 distance-nine polynomials in both bases.
- Add `--all` to reconstruct those polynomials and then generate and screen every remaining valid schedule for a weight-eight-or-lighter logical witness.

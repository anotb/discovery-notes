# Independent verification of 62-setting readout

Run `python verify.py` from this directory with Python 3.10+ and NumPy. The verifier reads the adjacent packet and imports none of the construction code. Its default run checks all operator identities and simulates every measurement outcome for two complex-state controls. [Recorded output](results.json)

## Operator test

Orbitals 0–5 carry spin up and orbitals 6–11 carry spin down. Fixing two electrons of each spin leaves 225 determinants. For each pair of occupied orbitals, delete its members in ascending order. If the members occupy zero-indexed positions \(u<v\) in the determinant's ordered occupied list, deletion contributes the fermionic sign \((-1)^{u+v-1}\). Taking Gram products of these signed deletion maps gives the ordered convention

\[
D_{(i,j),(k,l)}=\langle a_i^\dagger a_j^\dagger a_l a_k\rangle,\quad i<j,\ k<l .
\]

The verifier builds the corresponding Hermitian real- and imaginary-part operators, clears each readout denominator, and compares every matrix entry by integer arithmetic. It checks 1,746 two-body coordinates and 72 one-body coordinates, including zero entries, for 92,036,250 sector-matrix entries in total. This establishes the identities for mixed and pure states supported in the specified sector.

## Born probabilities and phases

The second check applies the local basis changes to all 4,096 amplitudes and evaluates the complete outcome distribution of every setting. On a seeded complex state, the maximum absolute discrepancy against direct fermion expectations was \(6.64\times10^{-15}\) for the reconstructed two-body matrix and \(1.17\times10^{-15}\) for the one-body matrix. In the state \((|195\rangle+i|197\rangle)/\sqrt 2\), where orbital 0 is the least significant bit, the expected coherence \(D_{(0,1),(0,2)}=+i/2\) was reproduced to within \(6\times10^{-16}\).

The reconstructed pair matrix is Hermitian and positive semidefinite up to numerical precision. The up-up, up-down and down-down blocks have traces 1, 4 and 1. With both pair indices extended antisymmetrically, the one-body contraction obeys \(\sum_q D_{(p,q),(r,q)}=3\gamma_{pr}\). The maximum discrepancy in the simulated contraction was \(3.89\times10^{-16}\). Spin-changing entries vanish because their annihilated determinants have different spin counts.

## Counting the observables

The three Hermitian blocks have sizes 15, 36 and 15, giving \(15^2+36^2+15^2=1,746\) real coordinates. The **linear span of projected observables** has dimension 1,674, including the identity. To see the reduction, write the sector as the tensor product of two copies of \(V=\wedge^2\mathbb C^6\). On either 15-dimensional factor, the same-spin pair operators span all 225 matrix units. Local one-body operators have dimension 36. Independence follows by using a common spectator orbital to isolate any off-diagonal entry, and observing that all distinct diagonal pair sums determine the six diagonal entries. This space includes the identity, since each spin has exactly two electrons.

The opposite-spin block spans the tensor product of the two local one-body spaces. Adding the two same-spin spaces therefore gives \(36^2+2(225-36)=1,674\). Equivalently, the real symmetric part has dimension \(21^2+15^2+2(120-21)=864\), and the imaginary antisymmetric part has dimension \(2(21)(15)+2(105-15)=810\). Normalization fixes the identity expectation.

Tilly et al. studied a spin-traced target with time-reversal structure in Eqs. 5–7 and report 227 general-commuting groups at six spatial orbitals in Table I. Their grouping permits joint readout beyond product bases. The 62 settings here address a complex, spin-resolved target with fixed occupations. The counts answer different measurement questions. [Tilly et al., Physical Review Research (2021)](https://doi.org/10.1103/PhysRevResearch.3.033230)

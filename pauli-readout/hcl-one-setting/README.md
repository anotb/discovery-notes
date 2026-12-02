# Reading the energy of hydrogen chloride in one basis

Measure all 20 qubits along the same tilted axis. With one vacant orbital in each spin block, the resulting bit strings suffice to recover the energy of any state of Bravyi and colleagues’ hydrogen chloride Hamiltonian. The measurement uses only single-qubit rotations. The identity holds for complex and mixed states, including states entangled across the spin blocks. It requires the input to be in the specified electron sector. [Original Hamiltonian](https://arxiv.org/abs/1701.08213) · [Independent integer check of every matrix element](independent/)

For a comparison, Hamamura and Imamichi listed **906** settings for directly measuring the original Pauli terms on the full space. For the energy in the neutral sector, the exact minimum with fixed X, Y or Z measurements is **four**. Allowing a tilted local axis brings it to **one**. Each setting is repeated on fresh preparations. The number of preparations still matters. [Published comparison, Table I](https://arxiv.org/abs/1909.09119) · [Four-setting proof](four-pauli.md) · [Full-space grouping bounds](../larger/)

## How the bit strings give the energy

The measurement count changes if the spin populations can leak. With total charge fixed at 18, three tilted settings are necessary and sufficient for the conditional neutral-sector energy under arbitrary spin coherences. With unknown charge, we constructed two near-ground preparations with less than 10 ppm leakage that give identical 15° and Z readouts but differ by 3.541 millihartree. [Readout counts under leakage and exact near-ground example](leakage/)

Neutral HCl has nine electrons in each ten-orbital spin block. Label a computational basis state in one block by its vacant orbital $i$. Its population is $D_i=|i\rangle\langle i|$. Write $F_{ij}=|i\rangle\langle j|+|j\rangle\langle i|$ for the real coherence between different hole positions. Products of these operators across blocks reproduce every entry of the archived 100-by-100 energy matrix. This last property matters: a general two-block Hamiltonian can also contain products of imaginary coherences.

Choose $A=cZ+sX$ with $c^2+s^2=1$ and $cs\ne0$. An outcome $u_i$ is either +1 or −1. On the promised sector the following single-shot scores have expectation values $\langle D_i\rangle$ and $\langle F_{ij}\rangle$:

$$
d_i=\frac{u_i+c}{2c},\qquad
f_{ij}=\frac{(u_i+c)(u_j+c)}{s^2}\quad(i\ne j).
$$

For a single orbital, an X flip takes a hole state out of its sector. For a pair of orbitals, two X flips exchange the two hole positions. The diagonal contribution to that pair measurement follows from $Z_iZ_j=I-2D_i-2D_j$ on the sector. Multiplying the appropriate scores from the two spin blocks and summing them with the molecular coefficients gives one energy score per shot. Averaging estimates the energy. The integer check uses $(c,s)=(3/5,4/5)$ and all 1,024 possible outcomes per block. [Score a readout](score.py) · [Source coefficients](../larger/inputs/HClJW.txt)

## What it costs in shots

We enumerated all 1,048,576 ideal readout probabilities on the sector ground state, whose energy in the source convention is −464.0169418365 hartree. Other unbiased scores give the same energy and quite different noise. For the tilted design we trained the scores on a near-minimum-energy computational determinant mixed with a uniform reference in each spin block. We chose 15° from a grid using the determinant alone. The ground state was reserved for evaluation.

| Settings and scoring rule | Ground-state variance coefficient (hartree²) |
| --- | ---: |
| One, 53.13°, direct score above with a separately carried constant | 60,744.44 |
| One, 15°, fitted score | 573.65 |
| Four, ZZ / ZX / XZ / XX block scores | 1,421.96 |
| 863, direct Pauli grouping with first-compatible term assignment | 3,264.78 |

Divide by the total number of shots to get the variance of the energy estimate. At a million shots, the fitted single-setting design has a standard error of about **0.024 hartree**, compared with **0.038** for the four-setting design. The two grouped rows use their best continuous allocation for these fixed scores, given the ground-state variances. Other score choices and group assignments can change these comparisons. The calculations assume ideal gates, ideal readout and exact spin occupations. [Born-probability replay](noise.py) · [Frozen 863-setting schedule and replay](literal_groups.py) · [Numerical results](noise.json)

## Full state reconstruction

The same shots recover the energy. Reconstructing every complex coherence takes more settings. Two tilted settings suffice for the entire density matrix of a single one-hole register, of any size. The second uses a different transverse phase on each orbital. Taking all four combinations on two registers reconstructs the full HCl sector density matrix, with 10,000 real operator coordinates. Four is optimal for fixed local projective measurements. The proof includes the conditioning of the two-setting design. [One-hole tomography and lower bound](tomography/)

When a register has two particles in four or more orbitals, the corresponding minimum is six settings. Two such spin registers require exactly 36. This recovers the full 225-dimensional state of the lithium hydride example, including coherences between determinants. [Two-particle proof, schedules and reconstruction](../two-particle-tomography/)

Řeháček and colleagues studied how ordinary measurements become informationally complete on a known subspace. Shapira and colleagues used local populations and transverse rotations for single-excitation tomography on trapped ions. Their analysis also treats populations outside the target sector. [Subspace measurements](https://doi.org/10.1103/PhysRevLett.103.250402) · [Trapped-ion experiment](https://doi.org/10.1103/PhysRevX.13.021021)

## Replay

From this directory, the first four commands use the Python standard library. The example readout illustrates the scoring convention: 0 denotes +1 and 1 denotes −1 along the tilted axis, with orbitals in the order printed in the source.

```sh
python four_pauli.py
python independent/verify_four.py ../larger/inputs/HClJW.txt
python tomography/tomography.py
python score.py 00000000000000000000
python -m pip install numpy scipy
python noise.py ../larger/inputs/HClJW.txt
python literal_groups.py ../larger/inputs/HClJW.txt ../larger/certificates/HClJW.json
python independent/noise_check.py
```

Rahil Banthia

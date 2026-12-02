# Independent check of the HCl energy readout

The source is the 20-qubit Jordan–Wigner HCl Hamiltonian of Bravyi, Gambetta, Mezzacapo and Temme. Neutral HCl has eighteen electrons. In the sector with nine electrons in each of its two ten-orbital spin blocks, basis states are indexed by two hole positions. All calculations below use every decimal digit in the released file. [Original Hamiltonians](https://arxiv.org/abs/1701.08213) · [Hamamura and Imamichi, Table I](https://arxiv.org/abs/1909.09119)

## One tilted basis

On one spin block write $D_i=|i\rangle\langle i|$ for a hole at $i$, and $F_{ij}=|i\rangle\langle j|+|j\rangle\langle i|$ for $i<j$. The verifier forms the 100-by-100 restricted matrix from the bitwise action of all 4,427 input Pauli words, including identity. Expanding it in products of $D$ and $F$ reproduces every entry exactly. There are 100 nonzero $D\otimes D$ coefficients, 170 of each mixed type, and 593 $F\otimes F$ coefficients. This is stronger than requiring the Hamiltonian to be a real symmetric matrix. A product of two imaginary antisymmetric Hermitian matrices, such as logical $Y\otimes Y$, would fall outside this span.

Measure the same axis $A=cZ+sX$ on every qubit with $c^2+s^2=1$ and $cs\ne0$. Let $u_i=\pm1$ denote its measured outcome on orbital $i$. The following scores yield $D_i$ and $F_{ij}$ when averaged over repeated shots.

$$
d_i=(u_i+c)/(2c), \qquad f_{ij}=(u_i+c)(u_j+c)/s^2.
$$

On this sector $Z_i=2D_i-I$ after projection, while $Z_iZ_j= I-2D_i-2D_j$. Terms with a single $X$ change the number of holes. Only $X_iX_j$ survives in the transverse part of $A_iA_j$ and gives $F_{ij}$. The factors in different spin blocks can be scored jointly, including on entangled input states. For an independent check at $c=3/5$, the code constructs all 1,024 product outcomes in a spin block directly from the integer eigenvectors $(2,1)$ and $(-1,2)$. It sums their weighted effects with integer arithmetic and obtains all 55 target matrices.

## Why the Pauli minimum is four

Using physical Pauli axes only, $D$ can be read with all $Z$ in the block, and $F$ with all $X$. Their four joint settings suffice.

For the converse, restrict each hole to positions 0 and 1. Every other orbital is then fixed. A physical measurement on the fixed orbitals contributes only scalar factors to the outcome effects, even if the score uses all outcomes. On each two-orbital logical qubit the outcome effects from a fixed physical setting are spanned by $I,A_0,A_1,A_0A_1$ after projection. If either physical axis is $Z$, all four operators are diagonal in the hole position. If both axes are transverse, a product of equal axes gives logical $X$ and a product of unequal axes gives logical $Y$ up to sign. Either way a single Pauli setting can address at most one traceless logical direction in each block. On this restriction $X\otimes X$, $X\otimes Z$, $Z\otimes X$ and $Z\otimes Z$ all have nonzero coefficients in the supplied HCl energy. They require four distinct Pauli settings, including when classical outcome scores are arbitrary.

The earlier unrestricted direct Pauli-grouping comparison used 906 settings in Hamamura and Imamichi’s Table I. That protocol covers the individual input terms on the full space. Here the target is the energy on a 100-dimensional electron sector. None of these setting counts fixes the number of shots for a given precision.

## Context and replay

Řeháček and colleagues used restriction to a known subspace to extract information from a single projective configuration. A trapped-ion ring experiment used separate occupation and correlation measurements in a single-excitation sector. The one-hole scores here exploit the same subspace structure. [Full tomography from compatible measurements](https://doi.org/10.1103/PhysRevLett.103.250402) · [Quantum simulations of interacting systems with broken time-reversal symmetry, Fig. 4](https://doi.org/10.1103/PhysRevX.13.021021)

Run `python verify_four.py path/to/HClJW.txt` with ordinary Python. The checker verifies the input hash, reconstructs the Hamiltonian, tests the single tilted measurement and prints the rational logical witness. It uses only the standard library.

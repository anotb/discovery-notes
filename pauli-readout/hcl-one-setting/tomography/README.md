# Four local settings for the full two-hole quantum state

On the neutral 20-qubit HCl spin sector, **four fixed product measurements recover the entire complex density matrix**. The sector has dimension 100, so a normalized state has 9,999 independent real parameters. The four measurements suffice for mixed states with arbitrary correlations between spins. Three fixed settings cannot distinguish every pair of such states, even with freely chosen single-qubit projective axes and exact probabilities.

The construction applies to any number of modes. For a register with exactly one hole, two settings suffice and are necessary. For $b$ distinct registers with one hole each and at least two modes per register, the exact number is $2^b$. A particle in place of a hole simply reverses all computational bits in its register. These counts describe distinct bases. A full density matrix still requires enough copies to resolve its many coordinates, and the score weights below depend on the orbital count.

## The two settings on one register

Use hole-position states $|i\rangle$, with bit $i$ equal to zero and all other bits equal to one. Let $n$ be the number of modes, numbered from zero. Choose the rational tilt $c=3/5, s=4/5$. On site $i$ measure

$$ A_i(\phi)=cZ_i+s(\cos\phi\,X_i+\sin\phi\,Y_i). $$

In setting zero, every azimuth is zero. In setting one, choose $\phi_i=2\arctan(i/n)$. All measurement axes have rational Cartesian coordinates. The phases are distinct and lie in $[0,\pi/2)$.

Define three types of Hermitian matrix:

$$ D_i=|i\rangle\langle i|,\quad
R_{ij}=|i\rangle\langle j|+|j\rangle\langle i|,\quad
V_{ij}=i(|i\rangle\langle j|-|j\rangle\langle i|),\quad i<j. $$

Here the scalar $i$ in the last formula is the imaginary unit. These $n^2$ matrices span all Hermitian operators on the register. Write $o_i=\pm1$ for a shot outcome and average over repeated shots in the specified setting. The score $(1+o_i/c)/2$ in setting zero recovers $D_i$. In either setting form the pair score

$$ B_{ij}=(o_i+c)(o_j+c)/s^2. $$

Its projected observable is $\cos(\phi_j-\phi_i)R_{ij}+\sin(\phi_j-\phi_i)V_{ij}$. To see this, the only off-diagonal matrix elements of $A_i A_j$ that survive are the two transitions between holes $i$ and $j$. On the diagonal, the terms $cA_i+cA_j+c^2 I$ in the numerator of $B_{ij}$ cancel the product of the Z components. Thus setting zero gives $R_{ij}$. The setting-one mean minus $\cos(\phi_j-\phi_i)$ times the setting-zero mean, divided by $\sin(\phi_j-\phi_i)$, gives $V_{ij}$. Each divisor is nonzero. Small phase differences increase the statistical cost of the imaginary coordinates.

For several registers take all combinations of the two local settings. In each joint shot multiply its local score contributions, then sum the means from the joint settings. This reconstructs every tensor product of local Hermitian basis matrices. These products span the full joint Hermitian operator space, including coherences between registers.

## Conditioning the imaginary coordinates

The phases that maximize the smallest absolute sine divisor with two settings are equally spaced modulo $\pi$. For arbitrary azimuths $\alpha_i,\beta_i$ in the two settings, the two transverse directions for pair $i,j$ differ by $\delta_j-\delta_i$, where $\delta_i=\beta_i-\alpha_i$. Place these $n$ offsets on a circle of circumference $\pi$. The shortest gap is at most $\pi/n$, and the equally spaced choice attains it. Thus the largest possible worst-pair divisor is $\sin(\pi/n)$. One may use $\phi_i=i\pi/n$ in the second setting; the verifier uses rational axes for exact replay. This optimizes the phase separation, one contribution to the variance.

A few more settings remove this particular penalty. Keep the all-zero azimuth setting, then use one setting per bit of the binary orbital index, with azimuth zero for bit zero and $\pi/2$ for bit one. For every distinct pair of orbitals there is a differing bit, so at least one of these settings reads $V_{ij}$ directly up to a sign. This takes $1+\lceil\log_2 n\rceil$ settings per register and gives every pair an orthogonal transverse measurement.

## Why fewer settings fail

In each register, restrict the hole to two possible sites. These two basis states form a logical qubit. For any fixed physical product measurement, the off-diagonal part of each compressed outcome effect lies on one line in the logical X–Y plane. In fact its off-diagonal element is the product of the two physical qubit projectors’ transverse entries, times a real factor from the fixed spectators. Changing a local outcome can change the sign and magnitude, but leaves this phase fixed modulo $\pi$. If either physical axis is longitudinal, every off-diagonal entry vanishes.

For $b$ registers, project the joint outcome effects onto the $2^b$-dimensional span of tensor products that have logical X or Y on every register. One physical setting contributes at most one direction there: the tensor product of its $b$ local lines. With fewer than $2^b$ settings there is a nonzero Hermitian matrix $W$ in this span orthogonal to every measured effect. $W$ is traceless. The two logical states $I/2^b\pm\epsilon W$ are valid for sufficiently small positive $\epsilon$ and give the same outcome distributions. This proves the lower bound even for nonlinear reconstruction.

The claim is for fixed collections of simultaneous single-qubit projective measurements on the original qubits. Generalized measurements with more than two outcomes per physical qubit are a different measurement model. The result makes use of the Hilbert space outside the known sector when implementing a measurement. Using an embedding to realize generalized measurements has also been studied for logical qubits in qudits. [Implementation of generalized measurements in an embedding](https://doi.org/10.1103/PhysRevResearch.4.033027)

## Replay

```sh
python tomography.py
python tomography.py 6 8 10
```

The standard-library checker reconstructs every Hermitian coordinate directly from every physical outcome on two-, three- and four-mode registers. It also verifies the rational measurement axes, diagonal cancellations and inverse for every orbital pair at the requested sizes. The default is two registers of ten modes each. The `single_shot` function returns the score contribution of each local coordinate for a recorded shot. It uses the hole convention above.

# Reading hydrogen chloride when the electron count can leak

One tilted measurement basis gives the energy of the neutral HCl model when the register has nine electrons of each spin. It still works if the preparation has exactly 18 electrons and is an incoherent mixture of spin populations. Let those populations interfere and the minimum rises to **three** tilted settings. If the total charge can also fluctuate coherently, **at least 162** product settings are required for the same exact conditional energy. The corresponding minimum using only Pauli axes is **2,441**. [Original one-basis result](../) · [Bravyi et al. Hamiltonian](https://arxiv.org/abs/1701.08213)

The target in every row is the energy **conditional on finding the register in the nine-up, nine-down sector**. If $P$ is its projector and $p=\mathrm{Tr}(P\rho)>0$, this is $\mathrm{Tr}(PHP\rho)/p$. We estimate it from repeated single-qubit product measurements on the prepared states. The protocol receives no separate occupation flag on each shot.

| What is known about the preparation | Arbitrary fixed single-qubit bases | Fixed local Pauli bases |
| --- | ---: | ---: |
| Nine electrons of each spin | 1 | 4 |
| Exactly 18 electrons, incoherent spin populations | 1 | 4 |
| Exactly 18 electrons, arbitrary spin coherences | 3 | 5 |
| Unknown total, incoherent in both spin counts | 46 to 628 | 628 |
| Unknown total and arbitrary coherences | 162 to 2,441 | 2,441 |

Single numbers are proven minima. Ranges give lower bounds and explicit constructions. The last two rows hold even if the allowed leakage $1-p$ is guaranteed smaller than an arbitrarily small positive number, when the conditional energy must be exact for every allowed input. The numerical example below tests what this distinction can mean at chemical accuracy.

## Keeping the total charge fixed

Eighteen electrons leave two holes across twenty orbitals. Outside the target sector both holes sit in the same spin block. The other spin block is fully occupied. Its direct single-hole scores have expectation zero there. For a mixture of the three spin populations, the one-basis signal therefore reads the unnormalized target energy. Products of population scores give the target probability in the same measurements.

If spin populations interfere, repeat the tilted readout with three common azimuths on the up-spin sites, spaced by 120°. Averaging removes both possible changes in up-spin hole number, one and two. The source has 593 nonzero pair-transfer coefficients. Their phases, together with a nonadditive diagonal energy, rule out any two fixed local bases. For the five-setting Pauli protocol a second transverse readout cancels simultaneous transfers of both holes. The checker reconstructs the numerator and denominator on the entire 190-dimensional two-hole sector. [Constructions and matching lower bounds](fixed-charge/)

## Without a total-charge promise

In one ten-orbital spin block the full-space operator selecting hole $i$ is the projector onto the bit string with only site $i$ unoccupied. Exchanging holes $i$ and $j$ within that sector gives

$$
F_{ij}=\frac{X_iX_j+Y_iY_j}{2}\prod_{h\ne i,j}\frac{I-Z_h}{2}.
$$

The spectator factors check that every other site is occupied. For inputs dephased in particle number, measuring XX alone has the same sector-preserving action. The archived energy uses 17 different single-block pairs on each side and 593 pairs of transfers across the two blocks. They give $1+34+593=628$ Pauli settings in the dephased case, and $1+2(34)+4(593)=2441$ otherwise. The all-Z setting also measures $p$.

These counts are necessary. On the full Hilbert space one Pauli basis can see only one Pauli word acting nontrivially at all 20 sites. The projected Hamiltonian has 2,441 nonzero words of that kind. After independent dephasing, a basis can only contribute to one pattern of transverse sites; the target has 628 such patterns. An arbitrary product basis also has only one full-support component, a rank-one tensor of local Bloch axes. A matrix formed by splitting the sites into two groups has rank at least 162 for the target. Splitting the two spin blocks gives rank at least 46 even after dephasing, since the two spin rotations act independently across that cut. [Template counts and rank certificates](verify.py) · [Independent reconstruction and identifiability argument](independent/)

## A near-ground example with less than 10 ppm leakage

Two preparations give **identical complete outcome distributions** in the 15° basis used in the shot-noise comparison. Their distributions in the ordinary all-Z basis are also identical, so an additional occupation measurement sees the same leakage in both.

| | First preparation | Second preparation |
| --- | ---: | ---: |
| Probability outside the target sector | 0.00099358% | 0.00099358% |
| Conditional energy (hartree) | −464.0135561861 | −464.0100153941 |

Both conditional energies are within **7 millihartree of the sector ground energy**. They differ by 3.540792 millihartree. Even with exact probabilities in both bases, any common estimate misses by at least **1.770395 millihartree** on one of these preparations. This is an explicit coherent error on one qubit. Its prevalence on a particular device would require hardware data.

To construct the pair, start with the same sector state $\psi$ and apply $\exp(\pm\mathrm{i}t A)$ on orbital 9, with $A=Z\cos15^\circ+X\sin15^\circ$. The rotations change only phases in the tilted readout basis. In the computational basis, the flipped component has different particle number from the original state, giving identical probabilities for the two signs. Conditional on the target sector, the rotations are $\exp(\pm\mathrm{i}\phi Z)$ with $\tan\phi=1/85$. The leakage odds are $(7-4\sqrt3)/(85^2+1)$. The verifier computes both Rayleigh quotients by integer arithmetic and certifies $E_0>-464.017$ hartree from the characteristic polynomial. [State amplitudes](two-states.json) · [Exact replay](verify_near_ground.py)

## Replay

Run from this directory with Python and python-flint installed.

```sh
python verify.py
python fixed-charge/check.py
python verify_near_ground.py
python independent/verify.py
```

Rahil Banthia

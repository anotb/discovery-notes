# Independent reconstruction of the crown bound

For the spin-½ nearest-neighbor pyrochlore antiferromagnet, this calculation verifies the lower bound **−1144709/2097152 J per spin**. Its only numerical input is a list of 28 rational coefficients and the proposed bound. It starts with seven physical spin-½ sites and uses a separate assembly of the eighteen-site crown Hamiltonian.

## Why the auxiliary interactions disappear

Realize each pyrochlore spin as a diamond-lattice edge and each tetrahedron as the four edges incident on one diamond vertex. The four edge directions carry four colors. Around an elementary diamond hexagon, three distinct colors repeat in order. Fix two incident edges at a vertex. Either of the two remaining colors completes them to a hexagon, so each nearest-neighbor bond occurs twice. Giving the six ring bonds of each crown weight one-half reconstructs the original Hamiltonian. There is one crown per spin.

Fix a diamond edge of color c. The hexagons through it choose an incoming color a at one end and an outgoing color b at the other. For every ordered pair of distinct colors other than c there is exactly one such hexagon. Each color therefore occurs twice at either end. The three tetrahedron counterterms vanish when summed over all choices of ring bond. Each of the nine scalar hourglass counterterms contains one factor invariant under the three neighbor choices at one end and a factor summing to zero over the three choices at the other.

The sixteen additional terms use the total neighbor spin on one end and a vector contrast on the other. If a neighbor spin is singled out, its contrast is that spin minus one-half of each of the two others. The three possible contrasts add to zero. Both scalar dressings are invariant under the choice. Nested anticommutators are linear in the contrast, so the fully symmetrized contribution also vanishes. This reasoning applies to the infinite lattice and to sufficiently large periodic cubic supercells. The geometry checker additionally enumerates all elementary hexagons on 256- and 500-spin tori and checks the null operators as integer matrices.

## Why the energy certificate covers the full spin space

The local operator commutes with the total spin-raising operator and is Hermitian. Each spin multiplet of eighteen spin-½ sites has integer spin and contains a zero-magnetization state. Local exchanges also preserve all six exterior pair spins. Rotations and reflections of the hexagon reduce the 64 singlet/triplet choices to 13 cases. These account for all 48,620 zero-magnetization states with multiplicity.

In each case the verifier forms the integer Hamiltonian in an unnormalized pair basis and its diagonal Gram matrix G. For the proposed bound t, it tests positivity of the symmetric form GH − tG. It first subtracts δI with δ = 2⁻¹⁹. A floating-point Cholesky factor of this shifted matrix proposes a factor L, rounded to multiples of 2⁻³⁸. The verifier bounds the largest absolute row sum of the residual between the shifted matrix and LLᵀ. The measured maximum upper bound across the 13 cases was 90,775 units of 2⁻⁴⁰, against an allowance of 2,097,152 units. Adding back δI gives a positive definite form in every case.

The independent residual checker assumes classical binary64 matrix products with IEEE rounding to nearest. A product-error allowance of 4n·2⁻⁵³ times the product of the largest absolute row and column sums of L applies to n-term dot products. The stored entries are dyadic, all nonzero intermediates are normal, the norm factors are computed with integers, and a separate allowance covers subtraction and rounding of the residual. The primary verifier uses an independent integer-limb Gram calculation. The approximate eigenvalues in spectra.json are diagnostics; the residual certificate supplies the inequality.

## Run

From this directory, with NumPy and SciPy installed:

```sh
python geometry_check.py
python independent_proof.py candidate.json
python spectrum.py candidate.json
```

The previous exact 18-site result is Aditya Reddy Pullagurla’s November 28, 2026 bound of −0.545990. Kránitz and Penc reported −0.549832(8) in their earlier crown construction. This result improves the former by 0.000150213470458984375 J per spin. It bounds the energy and leaves the ground-state phase open. [Pullagurla’s certificate](https://doi.org/10.5281/zenodo.24618644) · [Kránitz and Penc’s paper](https://doi.org/10.1515/zna-2026-0009)

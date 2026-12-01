# 36 local readout settings for every six-orbital spin occupation

**The same 36 product-Pauli bases suffice for all 49 spin sectors of six spatial orbitals.** In each sector they recover the energy of every real, spin-independent one- and two-electron Hamiltonian with the usual eightfold two-electron-integral symmetry. The spin-up and spin-down occupations can independently take any value from zero through six. The measurement bases stay fixed; the classical score uses the known pair of occupations. [Settings](settings.json) · [Sector-specific score recipes](recipes.zip)

The Hamiltonian family has 21 symmetric one-electron integrals and 231 independent two-electron integrals, with no point-group zeroes imposed. Qubits 0 through 5 encode spin up and qubits 6 through 11 encode spin down in Jordan–Wigner order. The state within its specified sector may be mixed and may have complex coherences. The certificate recovers the real spin-free energy contractions. Full spin-resolved two-particle density matrices contain additional quantities. Thirty-six is a sufficient count; optimality and finite-shot variance are open. [Integral conventions and prior work](../README.md)

## What was checked

For every sector and every one of the 252 independent integral parameters, the score packet gives a rational linear combination of functions of the local measurement outcomes. The verifier constructs the physical operator for a unit integral through spin-summed excitations and compares its entire projected matrix with the score operator. All **12,348 generator matrices** pass, covering **215,151,552 complex matrix entries** including both directions of off-diagonal transitions. The half-filled (3,3) sector alone has 400 occupation basis states. The check treats every sector explicitly, including imbalanced fillings, vacuum and full occupation. [Verifier](verify.py)

Construction used ordered products of fermionic creation and annihilation operators to generate the integral matrices. The search first extended the smaller schedule to 48 bases that covered all occupations, then searched a finite palette of local axes for a shorter schedule. Exact rational solves supplied distinct scores for all 49 sectors. The final 36-base schedule shares two bases with the earlier 25-base schedule, which remains useful for the fillings it certifies.

## Replay and score a shot

From this directory run

```sh
python verify.py
python verify.py --sector 3 3
python verify.py --sector 3 3 --shot v,0,3,2,4 0 0x45
```

The full check takes about six seconds on the tested workstation and uses only the Python standard library. The final command returns −1 for the indicated shot contribution to the unit integral (03|24).

An outcome bit of 1 denotes a measured eigenvalue of −1. The leftmost character of a basis string is qubit zero, the least significant bit of the outcome integer. Average the shot scores separately within each basis, then sum those averages. To score an entire electronic Hamiltonian, pass its nonzero integrals in a JSON dictionary with keys such as `h,0,1` and `v,0,3,2,4`. Use `python verify.py --sector 3 3 --energy-shot integrals.json 0 0x45` for one recorded outcome. The [parent readme](../README.md) gives the conventions for symmetry-related coefficient permutations and known additive constants.

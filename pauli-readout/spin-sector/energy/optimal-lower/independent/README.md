# Independent replay of the 11-setting lower bound

This verifier reads the shared certificate and proves that ten local Pauli settings cannot reproduce the archived LiH Hamiltonian throughout its two-up, two-down spin sector. Together with the eleven-setting energy recipe, this gives the exact minimum under arbitrary real scoring of the outcomes of a fixed collection of local X/Y/Z settings. [Certificate and primary checker](../README.md) · [Eleven-setting measurement recipe](../../README.md)

From this directory, run the following command with Python 3.10 or newer and NumPy.

```sh
python verify.py
```

The checker recomputes the 1,177 nonzero signed sums of transitions by factoring the sign of each Pauli word over disjoint occupation swaps. It checks the ten additional requirements by exact rational elimination. At each of the two special flip masks, it enumerates every subset of the four possible directions of a real readout vector. Only subsets spanning the source Hamiltonian’s three transition amplitudes can contribute an exact reconstruction.

It then constructs the eligibility of all 531,441 settings for each requirement and checks the supplied assignment to 1,596 dominating columns. Finally, it verifies 3,583 integer pricing steps over all 3,249 nodes beneath 36 root alternatives. It preserves residual demands of two or three and permits repeated choices of a dominating column. [Independent checker](verify.py) · [Shared compressed witness](../certificate.zip)

The default command reconstructs the coefficient-bearing input from the archived words and decimals bundled with the parent package and verifies its SHA-256. To check an extracted copy directly, use the following command.

```sh
python verify.py --source /path/to/TaperingPaperHamiltonians/LiH/LiHJW.txt
```

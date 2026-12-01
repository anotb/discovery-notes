# 21 native readout settings for all 42 PennyLane LiH geometries

For any state with two spin-up and two spin-down electrons, **21 local Pauli settings are necessary and sufficient** to recover all 630 nonconstant terms of PennyLane’s untapered LiH Hamiltonian in its native qubit order. The same settings work at all 42 archived STO-3G bond lengths, 0.90 through 2.10 Å. Each term is read as the parity of selected outcomes in one setting, with a possible sign change. The minimum applies to this single-Pauli substitution rule. The proof allows arbitrary mixed or pure states in the full 225-dimensional sector. [PennyLane dataset](https://pennylane.ai/datasets/lih-molecule) · [Geometry survey](../../pennylane/geometry/)

| Encoding and state assumption | Settings | What the count measures |
| --- | ---: | --- |
| Native interleaved orbitals, arbitrary state | 144 | Direct coverage of every source Pauli word. [Proof](../../pennylane/) |
| Native interleaved orbitals, two electrons per spin | 21 | Exact minimum under single signed Pauli substitution. |
| Spin-up block followed by spin-down block, two electrons per spin | 14 | Same readout rule after changing the fermionic encoding. [Block-order minimum](../lih-optimum/) |

PennyLane wire 0 is the first character in each supplied word. Even wires carry spin up and odd wires carry spin down. The 1.57 Å source file contains four occupied Hartree–Fock wires, neutral charge, multiplicity one, the particle-number operator, and the alternating coefficients of the spin-projection operator. The claimed sector has any two of six even wires and any two of six odd wires occupied. [PennyLane spin convention](https://docs.pennylane.ai/en/stable/code/api/pennylane.qchem.spinz.html) · [Reference HDF5](https://datasets.cloud.pennylane.ai/user/85eefbd8-16b0-4364-8281-fcc38f601999)

## Read an observable

In `recipes.json`, `native_settings` lists the 21 complete measurement bases. Look up the source word under `native`. Its entry is `[setting index, measured word, sign]`, with a zero-based index. Multiply the ±1 outcomes on every nonidentity wire in the measured word and multiply by the sign. The expected result equals the original term’s expectation in the specified sector. For a Hamiltonian expectation, multiply the recovered term means by the coefficients at the chosen bond length. The number of shots needed for a desired energy precision is a separate question. [Recipes](recipes.json)

## Why 20 settings cannot suffice

Restricting all source terms to the sector gives 285 nonconstant matrices up to sign. The checker enumerates every Pauli representative with each required bit-flip pattern and computes its action on the sector. It records which classes can be measured by each of the 531,441 settings. They produce 68,844 distinct nonempty coverage patterns. Keeping the 10,700 inclusion-maximal choices leaves the optimum unchanged.

A finite search rules out covers with 20 settings. At each branch the certificate chooses a required class and includes every viable choice that covers it. A nonnegative integer weight on each residual class gives a lower bound: if the total weight exceeds the remaining budget times the largest weight any available setting covers, that branch is impossible. The checker also applies this inequality after a candidate setting is fixed, discarding choices that cannot leave a feasible remainder. It verifies all 31 nodes, including 8 branch nodes and 23 leaves. The explicit 21-setting schedule supplies the matching upper bound. [Certificate](certificate.json.gz) · [Verifier](verify.py)

## What changes in block order

The old-to-native wire permutation is `[0,2,4,6,8,10,1,3,5,7,9,11]`. Permuting fermionic creation operators introduces a minus sign for each inverted pair of occupied modes. Applying that signed permutation maps the complete Bravyi et al. LiH Pauli support bijectively onto PennyLane’s support. The check compares the action of all 631 words, including the identity, on all 4,096 occupation vectors. Coefficients in the different molecular datasets can differ. The transferred result concerns the list of observables. [Bravyi et al. source](https://arxiv.org/abs/1701.08213) · [Ancillary Hamiltonians](https://arxiv.org/src/1701.08213/anc)

To use the 14 block-order settings, prepare the state in that Jordan–Wigner encoding or convert the native state to it. A sequence of 15 adjacent fermionic swaps implements the conversion. The entries under `reencoded` refer to `block_settings`, include the permutation sign, and take PennyLane source labels as keys. For a state already prepared on native wires, the 21-setting schedule avoids that conversion.

## Replay

Run the following command here with Python and NumPy. It checks the 42 support hashes against the frozen geometry survey, regenerates the full coverage table, verifies the infeasibility tree and tests all native and re-encoded readout recipes. A local replay took about three seconds.

```sh
python verify.py
```

To check the spin convention against the original 1.57 Å HDF5 with `h5py` installed, run `python actions.py lithium-hydride.h5`. The checker verifies the source file’s SHA-256 before reading its operators.

Utkarsh Azad and Stepan Fomichev supplied the PennyLane Quantum Chemistry Datasets. The support and the derived schedules and recipes are distributed under CC BY-SA 4.0. [Data credit and license](../../pennylane/README.md#data-credit)

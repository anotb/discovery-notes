# Exact local Pauli settings for three PennyLane molecules

The 144-setting LiH certificate applies to all 42 deposited STO-3G bond lengths from 0.90 to 2.10 Å. It was transferred only after checking the nonzero Pauli support at each length. Water and borane have several support classes across their series. [Geometry-by-geometry results, omissions and source hashes](geometry/)

The minimum number of local Pauli measurement settings is **800 for borane**, **314 for water** and **144 for lithium hydride** on the PennyLane instances below. One setting chooses X, Y or Z independently on each qubit. The table counts settings needed to cover every nonconstant Pauli term of the deposited, untapered STO-3G Jordan–Wigner Hamiltonian in its original wire order. Borane has a 1.19 Å B–H bond and 120° H–B–H angle. Water has a 0.958 Å O–H bond and 104.5° H–O–H angle. The Li–H distance is 1.57 Å. [Borane](https://pennylane.ai/datasets/bh3-molecule) · [Water](https://pennylane.ai/datasets/h2o-molecule) · [Lithium hydride](https://pennylane.ai/datasets/lih-molecule)

| Molecule | Qubits | Nonconstant terms | Deposited settings needed | Exact minimum | Saved |
| --- | ---: | ---: | ---: | ---: | ---: |
| Borane | 16 | 2,496 | 816 | 800 | 16 |
| Water | 14 | 1,085 | 320 | 314 | 6 |
| Lithium hydride | 12 | 630 | 154 | 144 | 10 |

PennyLane stores 817, 321 and 155 grouping rows respectively. In each file one row contains only the identity, whose expectation is already known. We decoded all rows from their diagonal observables and per-wire readout rotations. The reconstructed terms and coefficients match the original Hamiltonians exactly, with each term appearing once. Each remaining setting is the sole choice among the deposited settings for at least one term. The savings therefore require changing the bases.

For water, the certificate lists 314 terms. No setting covers two of them. For lithium hydride, 239 terms carry positive integer weights totaling 1,288. Any setting covers weight at most 9, so 143 settings can cover at most 1,287. The basis lists cover every term using 314 and 144 settings respectively. These are results for the listed inputs and local Pauli readout. Shot counts for an energy estimate also depend on the state, coefficients and shot allocation. [Water certificate](certificates/H2O.json) · [Lithium hydride certificate](certificates/LiH.json)

## Why borane needs 800

The certificate gives 800 complete settings. For the lower bound, take its 832 witness terms. Of these, 768 cannot share a setting with any other witness. The remaining 64 require at least 32 more settings. [Borane certificate](certificates/BH3.json)

To check the last step, join two of the 64 terms when a basis can cover both. There are eight compatible triples and no compatible quadruple. Assigning each term to one setting partitions the terms into triples, pairs and singletons. There are only 81 ways to choose disjoint triples, including the empty choice. For each choice, the verifier removes the selected triples and checks how many remaining terms can be paired. It uses the same fixed list of 16 vertices each time. Every disjoint pair that touches this list consumes one of its remaining vertices. Each component outside the list contains at most half its size in disjoint pairs, rounded down. These bounds give at least 32 groups in every case.

Even the best fractional cover falls short of proving 800 by rounding. Giving a basis a fractional weight lets it contribute that much toward each term's required coverage of 1. The supplied fractional cover uses 784 bases at weight 1, 12 at weight ⅔ and 20 at weight ⅓, for a total of **798⅔**. The matching lower bound puts integer weights totaling 2,396 on the witness terms and shows that every basis covers weight at most 3. Thus 798⅔ is the exact fractional optimum, and its ceiling is 799.

## Verify

Run the following command in this directory. It needs only Python 3, checks every cover against the supplied term lists, then checks the borane argument and scores every one of the 4,782,969 possible water settings and 531,441 lithium hydride settings with integer arithmetic. Each character in a basis string is the readout axis for the corresponding wire, starting at wire 0.

```sh
python check.py
```

To reproduce the inputs and check the deposited schedules directly, download the original HDF5 files and run the commands below with `h5py` installed. The source checker verifies the full file hashes, extracts the untapered Hamiltonian, reconstructs each measured observable from the stored grouping, and checks the optional identity row and indispensable settings. [Borane HDF5](https://datasets.cloud.pennylane.ai/user/4c43d19b-7b8b-436b-856f-b1765dd049c6) · [Water HDF5](https://datasets.cloud.pennylane.ai/user/cb352b2f-9d07-43f4-86ba-afc96a74ad32) · [Lithium hydride HDF5](https://datasets.cloud.pennylane.ai/user/85eefbd8-16b0-4364-8281-fcc38f601999) · [File hashes](sources.json)

```sh
python source.py BH3 bh3.h5
python source.py H2O water.h5
python source.py LiH lih.h5
```

## Data credit

Utkarsh Azad and Stepan Fomichev, *PennyLane Quantum Chemistry Datasets* (2023), supplied the molecular Hamiltonians and original grouping data. The extracted Pauli-label lists omit the coefficients and preserve the original order. The inputs and the derived schedules and certificates in this directory are available under CC BY-SA 4.0. [Source collection](https://pennylane.ai/datasets/collection/qchem) · [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/)

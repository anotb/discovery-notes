# Where the same measurement schedule works

All **42 lithium hydride bond lengths** in PennyLane's STO-3G catalog on December 1, 2026 have the same 630 nonconstant Pauli words in the same wire order. The same schedule and lower bound prove **144 settings** at each of these discrete bond lengths, from 0.90 to 2.10 Å. [Lithium hydride proof](../README.md) · [PennyLane collection](https://pennylane.ai/datasets/collection/qchem)

| Molecule | Catalog records | Full support checked | Same as certified instance | Different support | Unverified |
| --- | ---: | ---: | ---: | ---: | ---: |
| LiH | 42 | 42 | 42 | 0 | 0 |
| H₂O | 42 | 6 | 5 | 1 | 36 |
| BH₃ | 46 | 39 | 14 | 25 | 7 |

The 314-setting water proof applies at 0.50, 0.54, 0.66, 0.958 and 1.26 Å, all at an H–O–H angle of 104.5°. Water at 2.06 Å has the same count of 1,085 words but a different set of words.

The 800-setting borane proof applies at 0.50, 0.53, 1.07, 1.10, 1.16, 1.189, 1.19, 1.22, 1.25, 1.28, 1.34, 1.37, 1.40 and 1.58 Å, all at 120°. The other 25 verified borane records contain ten further distinct supports, with 2,368 to 2,496 nonconstant words. The exact settings counts on these different supports remain open in this survey. [All records and support hashes](manifest.json)

We queried the PennyLane Data catalog for each molecule and STO-3G. For each checked record we decoded the untapered `hamiltonian` field, read every coefficient, and verified that all listed words were distinct and nonzero and that the identity appeared once. We omitted the identity, sorted the other words in their original wire coordinates, and hashed the ASCII sequence with a newline after every word. The remaining 43 records use a nested HDF5 encoding for which we reached the range-download budget. Their molecule and bond length alone do not establish which certificate applies.

Identical support transfers both the explicit cover and its lower bound. The coefficients, energies and measurement statistics can still change with geometry. Deposited setting counts were checked on the three reference instances; the geometry survey reads the Hamiltonians. [Original source and baseline checks](../README.md)

## Replay

Run `python check.py` in this directory to count matches against the support hashes of the three certified inputs. Run `python check.py --catalog` to compare the IDs in the frozen manifest with the current provider catalog. The manifest identifies each original object and records its observed ETag or, for the three complete reference downloads, its SHA-256.

To reconstruct one surveyed support from the provider with HTTP range reads, use Python with `h5py`, `fsspec` and `aiohttp`. The following example reconstructs the differing water support at 2.06 Å.

```sh
python check.py H2O 2.06
```

For any locally available original HDF5, including the older layout, use `--file` with `h5py` installed.

```sh
python check.py LiH 1.57 --file lithium-hydride.h5
```

The source data are the *PennyLane Quantum Chemistry Datasets* by Utkarsh Azad and Stepan Fomichev. The manifest contains derived support hashes and survey results and is distributed under CC BY-SA 4.0. [Data credit and license](../README.md#data-credit)

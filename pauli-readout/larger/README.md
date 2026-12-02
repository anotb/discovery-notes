# Local Pauli measurement bounds for ammonia and hydrogen chloride

The exact minimum number of local Pauli measurement settings remains unresolved for these two Jordan–Wigner Hamiltonians. The supplied schedules use 46 fewer settings for ammonia and 43 fewer for hydrogen chloride than the corresponding tensor-product-basis schedules in Hamamura and Imamichi’s Table I. The ammonia certificate also raises the lower bound by one. [Published comparison, Table I](https://arxiv.org/pdf/1909.09119)

| Hamiltonian | Qubits | Nonidentity terms | Published lower–upper | Certified lower–upper |
|---|---:|---:|---:|---:|
| Ammonia | 16 | 4,972 | 994–1,052 | **995–1,006** |
| Hydrogen chloride | 20 | 4,426 | 844–906 | **844–863** |

A setting measures one chosen X, Y or Z axis on each qubit. It covers a Pauli word whenever all of its nonidentity letters agree with those axes. The identity term needs no measurement. These counts describe distinct local measurement settings for the two supplied operators. Estimating energy to a given precision also requires choosing how many times to repeat each setting.

## Verify both results

The hydrogen chloride energy can also be measured directly by exploiting the known numbers of up- and down-spin electrons. In the neutral nine-plus-nine sector, one tilted basis or four local Pauli bases suffice. [Sector-specific energy measurement](../hcl-one-setting/)

From this directory, run Python 3 with the standard library. Both Hamiltonians and both certificates are included.

```sh
python verify.py
```

Expected output:

```text
NH3JW: 4972 nonidentity words; 995 <= minimum settings <= 1006
HClJW: 4426 nonidentity words; 844 <= minimum settings <= 863
```

Each JSON in `certificates/` lists one complete setting per measurement basis and one positive integer weight per weighted term. Unlisted terms have weight zero. The checker verifies every nonidentity word directly against the schedule, then checks how much weight any one setting can cover.

* **Ammonia.** There are 709 terms of weight two and 572 of weight one. The checker rules out every compatible pair of combined weight greater than two and every mutually compatible triple. Each setting can therefore cover at most two of the 1,990 units of weight, so at least 995 settings are required.
* **Hydrogen chloride.** The 844 weighted terms all have weight one. Every pair disagrees at a position where neither letter is the identity, so one setting can cover at most one of them.

These checks suffice because pairwise-compatible words can all be measured in the same setting. At each position the nonidentity letters, if any, prescribe a single common axis.

## Source files

The two inputs are byte-for-byte copies of the corresponding members of Bravyi, Gambetta, Mezzacapo and Temme’s ancillary archive for arXiv:1701.08213v1. The checker pins the individual file digests. [Original paper](https://arxiv.org/abs/1701.08213) · [Ancillary RAR archive](https://arxiv.org/src/1701.08213v1/anc/TaperingPaperHamiltonians.rar)

| File or archive member | SHA-256 |
|---|---|
| `TaperingPaperHamiltonians.rar` | `b4c3e42e462b8218c563ca5ea824b2a33efcb2d81be0f21ea80319bf9d0fb47e` |
| `TaperingPaperHamiltonians/NH3/NH3JW.txt` | `db91f43b7d9c95c7ea607e3cbd8eca9984e4ccd1afff3d093e27c66534ca5867` |
| `TaperingPaperHamiltonians/HCl/HClJW.txt` | `4838fec26d461f8fb082d4b031480f6ac65c84d75c88799cb8b46061cfb26b2c` |

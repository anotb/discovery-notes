# HCl and ammonia with local Pauli readout

The 20-qubit binary-tree encoding of HCl needs **exactly 1,413 local measurement settings**. We give both a schedule of 1,413 settings and 1,413 mutually incompatible Hamiltonian terms. Hamamura and Imamichi reported the same clique size and a schedule of 1,434 settings. For the parity encoding of ammonia, the two published endpoints were 955 and 1,091. The explicit certificates here narrow that interval to **1,027–1,045**. [Hamamura and Imamichi, Table I](https://arxiv.org/html/1909.09119#Sx2.T1) · [Original Hamiltonian archive](https://arxiv.org/abs/1701.08213)

| Original Hamiltonian | Qubits | Nonidentity terms | Published clique | Published TPB settings | Certified lower | Certified upper |
|---|---:|---:|---:|---:|---:|---:|
| HCl, binary tree (BK) | 20 | 4,426 | 1,413 | 1,434 | **1,413** | **1,413** |
| HCl, parity | 20 | 4,426 | 1,047 | 1,098 | 1,047 | 1,066 |
| NH₃, binary tree (BK) | 16 | 4,972 | 1,040 | 1,086 | 1,044 | 1,054 |
| NH₃, parity | 16 | 4,972 | 955 | 1,091 | 1,027 | 1,045 |

The paper marks both HCl clique sizes as proven maxima. Its two ammonia clique searches reached their time limit. Our checker reads the original `*Parity.txt` or `*BinaryTree.txt` from the ancillary files supplied by Sergey Bravyi, Jay Gambetta, Antonio Mezzacapo and Kristan Temme. The identity has known expectation one and adds no setting. Each setting assigns one local X, Y or Z basis to every qubit. These results count distinct settings; the number of shots needed for a given precision depends on the state, coefficients and allocation. [Data and methods](https://arxiv.org/html/1701.08213#S8)

## How to check the bounds

Each lower certificate lists actual terms in the source Hamiltonian. Every pair differs on a qubit where both require a nonidentity axis, so a local setting can read at most one of them. Each upper certificate is a complete list of settings. Every source term matches at least one setting on every nonidentity letter. The checker performs both tests and verifies the original archive or source file hashes. [Certificates](certificates/) · [Source hashes](instances.json)

For HCl BK we first improved the cover by removing small groups of settings, enumerating compatible groups among the newly uncovered terms, and re-solving those local cover problems. Once the schedule reached 1,413, we used it to recover a clique of the same size. Every clique term must belong to exactly one of the 1,413 chosen settings and every setting must contain one clique term. Removing terms that fit two settings and propagating forced choices fixed 1,342 groups. A Boolean feasibility solve selected representatives from the 156 remaining candidates. The final proof only needs the two lists. The other three minimum setting counts remain open between the bounds above.

Run from this directory with Python 3.10 or newer. The optional negative control prevents a known source term from being measured by any setting and verifies that the checker catches it in every instance. [Checker](verify.py) · [Download original RAR](https://arxiv.org/src/1701.08213v1/anc/TaperingPaperHamiltonians.rar)

```sh
python verify.py /path/to/TaperingPaperHamiltonians.rar --negative-test
```

Reading a RAR requires `bsdtar`, a RAR-capable `tar`, or `7z`. The checker also accepts an already-extracted directory containing the molecule folders.

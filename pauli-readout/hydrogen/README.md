# Exact local Pauli measurement counts for five hydrogen encodings

The molecular-hydrogen benchmark accompanying Gokhale and colleagues’ VQE term-grouping work reports a qubit-wise commuting (QWC) grouping for each of five named encodings. The minimum is **67 settings for Jordan–Wigner, 54 for Bravyi–Kitaev, 54 for Bravyi–Kitaev tree, 56 for parity and 25 for Bravyi–Kitaev superfast**. The original BK and BKT input files are byte-identical, giving four distinct Hamiltonian files by content. [Paper](https://arxiv.org/abs/1907.13623) · [Archived counts from 100 trials per encoding](https://github.com/teaguetomesh/vqe-term-grouping/blob/de68daeda4c34151eac27d8f16dd4fc87591dd1a/Data/vqe_termgrouping_benchmarks.txt)

| Encoding | Qubits | Nonidentity terms | Archived settings | Proved minimum | Lower-bound calculation |
| --- | ---: | ---: | ---: | ---: | ---: |
| [Jordan–Wigner (JW)](certificates/JW.json) | 8 | 184 | 69 | **67** | ⌈200 / 3⌉ |
| [Bravyi–Kitaev (BK)](certificates/BK.json) | 8 | 184 | 57 | **54** | 54 / 1 |
| [Bravyi–Kitaev tree (BKT)](certificates/BKT.json) | 8 | 184 | 57 | **54** | 54 / 1 |
| [Parity (PC)](certificates/PC.json) | 8 | 184 | 59 | **56** | 56 / 1 |
| [Bravyi–Kitaev superfast (BKSF)](certificates/BKSF.json) | 28 | 460 | 27 | **25** | ⌈73 / 3⌉ |

One setting chooses X, Y or Z on each qubit. A measured bit string can supply the product for any term whose nonidentity axes agree with that setting. Each minimum is the number of distinct product bases required to cover every term in the corresponding source file. The identity contributes a known constant. Shot count for a target precision also depends on the state, covariances and shot allocation. These certificates establish the setting counts only.

## Replay

From this directory, run the following command with Python 3.10 or newer. It uses the standard library and bundled inputs, and works offline.

```sh
python verify.py
```

Each certificate supplies an explicit list of settings and a positive integer weight for selected Hamiltonian terms. The checker rebuilds the terms from the source coefficients and full qubit indices, confirms that every nonidentity term is covered, and computes the greatest total weight any single setting can cover. [Checker](verify.py) · [Original input files](inputs/)

Two weighted terms can share a setting exactly when they never demand different nonidentity axes on the same qubit. Pairwise agreement in a set of terms gives a consistent axis choice on every qubit, so the checker enumerates all maximal compatible subsets of the weighted terms. Dividing the total weight by that maximum and rounding up gives a lower bound on the number of settings. The calculation for BKSF uses 70 terms. Of these, 67 have weight one and three have weight two. Every setting covers weight at most three, so 24 settings can cover at most 72 of the required 73 units. The 25 listed settings cover all 460 terms.

## Source and comparison

The five unmodified `H2_6-31g_*_0.7_AS4.txt` files come from commit `de68daeda4c34151eac27d8f16dd4fc87591dd1a` of the authors’ repository. Each certificate pins its source file by SHA-256. The inputs retain the original MIT notice. [Upstream Hamiltonians](https://github.com/teaguetomesh/vqe-term-grouping/tree/de68daeda4c34151eac27d8f16dd4fc87591dd1a/hamiltonians) · [License](LICENSE-upstream.txt)

The archived trial driver repeats the grouping heuristic 100 times in one Python process. The heuristic’s tie-breaking iterates over sets and can change with the process hash seed. In a replay of the original BKSF grouping functions, seeds 3 and 5 reproduced 27 settings, while seed 0 gave 29. Each partition covered all 460 source terms, including those on qubits 10 through 27. The table above uses the counts in the authors’ archived results. [Trial driver](https://github.com/teaguetomesh/vqe-term-grouping/blob/de68daeda4c34151eac27d8f16dd4fc87591dd1a/multiple_trials.py) · [Grouping code](https://github.com/teaguetomesh/vqe-term-grouping/blob/de68daeda4c34151eac27d8f16dd4fc87591dd1a/term_grouping.py)

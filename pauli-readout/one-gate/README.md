# Where to place one readout CNOT for lithium hydride

For this 12-qubit Jordan–Wigner LiH Hamiltonian, product measurements require **131 settings**. Give the readout circuit one fixed two-qubit link and allow at most one CNOT per setting. The optimum falls to **100 settings** on source qubits **3 and 9**, a 23.7% reduction. This link is uniquely best among the 66 possible placements. The next best, qubits 1 and 7, requires 106. Qubit numbers are positions in the archived Pauli strings, starting at zero on the left. [Hamiltonian terms](../inputs/LiHJW.txt) · [Product-only certificate](../certificates/LiHJW.json)

One optimal cover uses 64 product measurements, 18 ordinary Bell measurements and 18 Bell measurements with a single-qubit phase rotation on the second qubit. Across one circuit for each of the 100 settings, this uses 36 readout CNOTs, all on the same link. Single-qubit Clifford gates may change with the setting. The optimization counts distinct measurement settings for all terms; the number of shots needed for an energy estimate depends on the state, coefficients, noise and shot allocation.

## All fixed placements

Each entry is the exact minimum for the pair specified by its row and column. For a device restricted to nearest neighbors in source-string order, the best pairs are (2,3) and (8,9), both at 122. Thirty-two of the 66 placements leave the minimum at 131. No routing or orbital reordering is included.

| First / second | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 130 | 128 | 123 | 123 | 123 | 131 | 131 | 131 | 131 | 131 | 131 |
| 1 | | 126 | 117 | 115 | 122 | 131 | 106 | 109 | 131 | 131 | 131 |
| 2 | | | 122 | 122 | 130 | 131 | 109 | 107 | 128 | 128 | 131 |
| 3 | | | | 131 | 131 | 131 | 131 | 128 | **100** | 131 | 131 |
| 4 | | | | | 131 | 131 | 131 | 128 | 131 | 122 | 131 |
| 5 | | | | | | 131 | 131 | 131 | 131 | 131 | 131 |
| 6 | | | | | | | 130 | 128 | 123 | 123 | 123 |
| 7 | | | | | | | | 126 | 117 | 115 | 122 |
| 8 | | | | | | | | | 122 | 122 | 130 |
| 9 | | | | | | | | | | 131 | 131 |
| 10 | | | | | | | | | | | 131 |

## Why the certificates suffice

There are nine product-axis choices on the designated pair. An entangled stabilizer readout has three nonidentity diagonal Pauli words on the pair, of the form $X\pi(X),Y\pi(Y),Z\pi(Z)$ for one of the six permutations of the axes. Here the two letters denote a tensor product. All other qubits have an ordinary X, Y or Z readout. Readout signs are known relabelings of the outcomes.

A two-qubit stabilizer basis containing a weight-one Pauli is a product basis. To see this, choose a second independent commuting Pauli and multiply it by the first if needed to obtain a single-qubit Pauli on the other site. If there is no weight-one Pauli, the three nonidentity words act on both sites. Every two of the three must have different axes on both sites, so they form one of the six permutations. Each of these bases is realizable by rotating the local axes, applying CNOT from the first site to the second, applying Hadamard on the first, and measuring both in Z. For the ordinary Bell basis the generators are XX and ZZ. A local Clifford permutes the axes on the second site to reach each of the other five bases. The checker also verifies all 15 classes by explicit Clifford conjugation.

For each fixed pair the certificate gives both a cover of the 631 input Pauli words, including identity, and nonnegative integer weights on a subset of the words. At (3,9), the witness gives weight one to 116 words and weight two to another 42. No allowed setting covers more than two units. The total is 200, which proves the lower bound of 100. A matching upper cover attains it. Each of the other 65 placements has its own matching witnesses. [Complete certificates](fixed-pairs.json)

The verifier checks every term of every proposed cover directly. To check the lower bound, it enumerates $3^{12}$ product choices and $6\cdot3^{10}$ entangled choices for the fixed link, using integer arrays. A one-body operator on either member of a Bell pair is excluded even if a longer two-body word on that pair is measurable. This distinction matters when checking the source's shorter words.

## Allowing the pair to change between settings

If readout can select any pair on each circuit while still using at most one CNOT in that circuit, the certified lower bound is **61**, and a public cover uses **65** settings. The fixed-link result above is exact; the variable-link optimum remains open within this interval. The verifier checks the lower certificate over all 23,914,845 elementary settings. [Variable-link certificate](variable-pair.json)

Hamamura and Imamichi's Table 1 reports 136 product settings for these 631 terms, 42 with product and conventional Bell measurements, 42 with their broader two-qubit readout family, and 35 with general commuting measurements. Their two-qubit family can use several disjoint entangling gates in parallel in a single setting. The fixed-link and variable-link results here impose a budget of one entangling gate in total per setting. [Hamamura and Imamichi, npj Quantum Information (2020)](https://www.nature.com/articles/s41534-020-0284-2)

## Replay

Run from this directory with Python and NumPy.

```sh
python verify.py
```

The default uses the included ordered Pauli list. To use the original alternating word/coefficient file, pass it with `--source`. Both modes verify the input hash. The integer check takes about two seconds on the original host. Reproducing it requires no optimization software.

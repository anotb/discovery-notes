# The best orbital ordering for local Pauli readout of LiH

The archived 12-qubit lithium hydride Hamiltonian needs 131 product-Pauli readout settings in its original Jordan–Wigner ordering. Exchanging the third and fifth spatial orbitals in both spin blocks reduces that count to **100**, a drop of **23.7%**. All 630 nonconstant terms are covered. Among **all 12! = 479,001,600 orderings of the fermionic modes**, none can do it with 99 settings. The change reorders the fermionic modes before encoding the Hamiltonian and preparing its state. Every final readout uses only single-qubit Pauli measurements. [Global proof](global/) · [Original Hamiltonian and spin convention, Sec. VII](https://arxiv.org/abs/1701.08213) · [100 readout settings](settings.json)

With the leftmost letter numbered zero, the new mode positions hold old modes `0,1,4,3,2,5,6,7,10,9,8,11`. Each adjacent exchange of two fermionic modes swaps their occupation bits and gives a minus sign when both are occupied. Its qubit implementation is a SWAP and a controlled-Z. Conjugation by this operation changes the Pauli axes, so a simple relabeling of qubit wires would give the wrong comparison. Both the Hamiltonian and the target state must use the new encoding.

The cover gives the upper bound. A lower witness is a list of 100 source terms which, after the chosen permutation, disagree on a nonidentity Pauli axis in pairs. A measurement setting can cover at most one member of that list. Symmetries of the term support and reversal reduce the full calculation to 104,520 representatives. Every representative has its own lower witness. For a smaller self-contained check, this folder also includes separate witnesses for all 720 spatial-orbital permutations applied in common to both spin blocks. [Full-space certificates and checkers](global/) · [720-witness subset](incompatibilities.bin.gz)

## Verify

```sh
python verify.py
```

The standard-library checker reads the original ordered term support, transforms each witness by adjacent fermionic swaps, and verifies every pair and the winning cover. The gzip payload contains 720 records. Each record starts with six one-byte old spatial indices in the new order, followed by 100 little-endian unsigned 16-bit indices into the source list after removing the identity.

A setting specifies the axes on all 12 qubits. The number of state preparations needed for an energy estimate also depends on the state, coefficients, allocation and estimator.

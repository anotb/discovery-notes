# Independent replay of water's prefix tree

This verifier checks how the prefix witnesses and local Pauli-axis equivalences reduce all **87,178,291,200** fermionic mode orderings to **267 terminal cases**. The companion terminal verifier checks the lower bounds on those remaining cases. [Terminal verifier](../independent-terminal/) · [Original Hamiltonians](https://arxiv.org/abs/1701.08213)

From this directory, with Python, NumPy and a C++17 compiler installed, run

```sh
python replay.py
```

The command compiles its own decoder in a temporary directory and uses two single-threaded workers. It reads the compressed data in the parent directory. The C++ decoder uses AVX2 where the build supports it and has a portable scalar path. A prebuilt copy of `decode.cpp` can be supplied with `--decoder PATH`. Use `--smoke` to replay the first of 211 roots and reject a deliberately malformed transcript. The complete run performs that negative control as well.

## What is checked

- The decoder derives legal canonical prefixes by selecting the first remaining label in each interchangeable group. For each nonempty prefix its number of labeled completions is the remaining factorial multiplied by the prefix orbit size. The latter is 288 divided by the factorials of the unused interchangeable labels in their respective groups. The decoder verifies that child masses sum exactly to each branching node.
- Each positive byte identifies a reproducible priority order over the Pauli words. A separate implementation strips and restores Jordan–Wigner parity strings, and a stable bucket sort reconstructs the indicated order. Every pair in the selected 322-word clique must be incompatible for every suffix. Across 2,647,765 accepted cliques this verifies 136,839,142,965 pairs.
- An adjacent swap of two free modes changes both affected conflict bits by the same bit. A conflict on a prefix site persists, as does an odd total conflict count. If either word has an empty suffix X/Y mask or the two masks are equal, none of their conflict bits changes. These are the three sufficient tests the decoder uses.
- The replay decodes all 3,563,452 nodes and lists the 9,767 unresolved canonical leaves. The primary witnesses cover 87,175,478,304 labeled orders. The remaining 2,812,896 are accounted for in the transport table.
- For those leaves, the Python checker reconstructs the complete binary parity kernel from all source X/Y endpoint masks. It decodes each supplied switch as a symmetric matrix over GF(2), verifies that it produces a total order, and checks on every wire that its phase correction is either zero or its own X bit on the source. This is precisely a local exchange of X and Y, up to signs. It also verifies the source support under seven explicit fermionic generators and minimizes candidate orders over all 288 generated permutations.
- Exactly 7,751 open leaves transport to a primary-certified branch. The remaining 2,016 canonical leaves, representing 580,608 labeled orders, map onto all 267 terminal cases.

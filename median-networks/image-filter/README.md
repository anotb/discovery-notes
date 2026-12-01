# The median of 25 values in 88 comparisons and 13 layers

This fixed network returns the middle value of a 5×5 image window. It uses **88 compare-exchange gates in 13 parallel layers**, one gate fewer than the 89-gate network at the same depth in Bert Dobbelaere’s catalog on December 1, 2026. The catalog also lists an 85-gate network that takes 16 layers. The improvement is at depth 13. [Network JSON](Median_25_88_13.json) · [Dobbelaere’s median network catalog](https://bertdobbelaere.github.io/median_networks.html#N25L89D13)

Number the inputs from 0 to 24. At each comparator `[a,b]`, put the smaller value on wire `a` and the larger on `b`. The median comes out on wire 12. Comparators on disjoint wires in the same layer can run together.

## Construction and credit

Alexander Lehmann (`@MimoAlexer`) supplied the 89-comparator, 13-layer parent. His construction started from the catalog’s 87-comparator, 14-layer network. We searched for a comparator that could be removed by reconnecting the wires feeding the remaining gates. The file in Lehmann’s PR and Dobbelaere’s archived copy have the same Git blob `8db34c8d1e74a2f3cb5b68fc0fb73ed5775ca202`. [Lehmann’s original submission](https://github.com/bertdobbelaere/SorterHunter/pull/18) · [Pinned parent file](https://github.com/bertdobbelaere/SorterHunter/blob/9f1aaca09e9f95630b825372d7b6cd3ec30c31ee/Networks/Median/Median_25_89_13.json) · [Upstream MIT license](../licenses/SorterHunter-MIT.txt)

Using zero-based indices in the parent’s original comparator list, remove comparator 71, `[13,18]`. Starting at original comparator 77, relabel wire 13 as 16, wire 16 as 18, and wire 18 as 13. Normalize the resulting directed gates by exchanging outgoing wire names wherever the maximum would otherwise go to the lower index. Packing the gates by wire dependency gives the published circuit. The reconstruction script reproduces all 88 pairs exactly. [Reconstruction](reconstruct.py)

## Verification

The checker evaluates all **33,554,432** binary inputs and finds zero errors on wire 12. It computes the expected output independently by counting whether at least 13 inputs are one. A separate 64-at-a-time C++ checker found the same result. Thresholding commutes with minimum and maximum, so a failure on totally ordered values would also fail on the binary inputs obtained by thresholding between the correct and incorrect answers. [Exhaustive Python checker](verify.py)

Run from this directory with Python 3.10 or newer. The second command uses a local copy of the linked parent file.

```sh
python verify.py
python reconstruct.py path/to/Median_25_89_13.json
```

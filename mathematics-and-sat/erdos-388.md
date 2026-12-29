# Erdős #388 · Equal products of consecutive integers

Here are two ways to get 17,297,280.

$$8\cdot9\cdots14 = 63\cdot64\cdot65\cdot66$$

Seven consecutive numbers on one side, four on the other. In [1976](https://users.renyi.hu/~p_erdos/1976-39.pdf#page=4), Paul Erdős asked whether infinitely many pairs of disjoint runs of at least four consecutive positive integers could have equal products.

**We proved that there are only finitely many pairs, even when both lengths vary.** We also settled Erdős’s more general question. Fix any positive rational ratio between the products and the result still holds for runs as short as three.

## Is this the only one?

For seven against four, yes. [MacLeod and Barrodale](https://doi.org/10.4153/CMB-1970-052-8) recorded the example in 1970 and [Ákos Pintér](https://arxiv.org/abs/2612.14536v2) proved it’s the only disjoint one for those lengths.

For any two fixed lengths of at least three, finiteness follows from work of [Beukers, Shorey and Tijdeman](https://doi.org/10.1515/9783110285581.11). That still leaves room for infinitely many pairs of lengths with one match each. Our proof rules that out. [Finding the full list](https://www.erdosproblems.com/388) remains open.

## Where do the factors go?

Multiply across a row to get the number on its left. Multiply down a column to get the number at the top. Dots count as ones.

| × | 8 | 9 | 10 | 11 | 12 | 13 | 14 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **63** | · | 9 | · | · | · | · | 7 |
| **64** | 8 | · | 2 | · | 4 | · | · |
| **65** | · | · | 5 | · | · | **13** | · |
| **66** | · | · | · | **11** | 3 | · | 2 |

The 2s can move around. The 11 has to go with 66 and the 13 with 65. Any prime larger than both lengths can divide at most one number in each run, so it has only one possible cell.

Double both lengths and there are four times as many cells to fill. Bounding each cell separately leaves too much room for a match. When the numbers are very large relative to the lengths, we use [OpenAI’s arithmetic tensor comparison](https://github.com/openai/math/tree/25d68c071b4859f800ddbe07a3d51f37830104d2) to bound how much of the product all the cells can account for together.

If one length stays fixed while the other grows, we take a different approach. Dividing the longer product by the factorial of its length turns it into a binomial coefficient. In the example, $17{,}297{,}280/7!=\binom{14}{7}=3432$.

## Why stop at three?

Allow one run to have just two terms and the ratio 4 works infinitely often.

$$3\cdot4\cdot5\cdot6 = 4\cdot(9\cdot10)$$

Multiply the outside two numbers on the left and you get 18. Multiply the inside two and you get 20. For any four consecutive integers starting at 3 or higher, the outside product is even, say $2m$, and the inside product is always $2m+2$. Their product is $4m(m+1)$, and the pair $m,m+1$ lies beyond the original four.

## Paper and proofs

[Paper](https://github.com/anotb/equal-products/blob/v1.0.0/paper/equal-products.pdf) · [Both finiteness theorems in Lean](https://github.com/anotb/equal-products/blob/v1.0.0/Solution.lean) · [Verification](https://github.com/anotb/equal-products/blob/v1.0.0/verification/README.md)

Two estimates from the paper also tell us [how often the same number can turn up in Pascal’s triangle](erdos-849.md).

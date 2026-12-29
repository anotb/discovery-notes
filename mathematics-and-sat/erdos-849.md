# Singmaster’s conjecture and Erdős #849 · Repeated entries in Pascal’s triangle

In row 14 of Pascal’s triangle, 1001, 2002 and 3003 sit side by side. The first two add up to the third, so 3003 turns up again one row down.

It appears **eight times** in all. Counting rows and columns from zero, here’s the whole list.

| Row | Left column | Right column |
| ---: | ---: | ---: |
| 14 | 6 | 8 |
| 15 | 5 | 10 |
| 78 | 2 | 76 |
| 3003 | 1 | 3002 |

[David Singmaster](https://www.fq.math.ca/Scanned/13-4/singmaster.pdf) conjectured that one bound limits how often any integer greater than one can appear. The [Singmaster Lean project](https://github.com/famininoo/singmaster-lean/releases/tag/v1.0.0) proved this and showed that eight suffices for all sufficiently large integers.

We found a different proof of boundedness using two estimates from [Erdős #388](erdos-388.md).

[Erdős and Gordon’s question (#849)](https://www.erdosproblems.com/849) counts rows. Fold the triangle in half and leave out the 1s along the edge. Now 3003 counts as four. Can we get every positive integer as a count by picking different numbers? **No.** A number can’t occupy more rows than it has copies.

## What does this have to do with consecutive integers?

[Terence Tao pointed out the resemblance](https://www.erdosproblems.com/forum/thread/388#post-3059) between the two problems. Take the first two left-hand copies of 3003. Write out the factorials in $\binom{14}{6}=\binom{15}{5}$ and cancel. All that’s left is

$$9\cdot10=6\cdot15.$$

Do the same for rows 15 and 78 and you get

$$11\cdot12\cdots15=(3\cdot4\cdot5)(77\cdot78).$$

In both cases there are three disjoint runs of consecutive integers. The middle run has the same product as the two outer runs together. Multiply all three and you get a square.

This happens for any two copies in the left half. A prime dividing the combined product exactly once would spoil the square. Two estimates from #388 tell us when we can find such a prime.

Plot each copy by its column $k$ and row $n$. If the copies are far enough apart in both directions and far enough from the left edge, the only way to avoid such a prime is for the earlier copy to lie below the curve $n=k^B$ and the later one above it. The same exponent $B$ works for the whole triangle.

Now try to place three such copies. The first pair puts the middle copy above the curve. The last pair puts it below. As the row numbers go up, the column numbers strictly decrease, so with enough copies we could always pick three that far apart.

## Looking for another eight

In 1975, [Singmaster wrote](https://www.fq.math.ca/Scanned/13-4/singmaster.pdf#page=4) that he’d searched for repetitions up to $2^{48}$ and hoped someone would try $2^{59}$.

We looked for numbers with at least seven appearances. **From 2 through $10^{120}$, the only one is 3003.**

Seven copies need at least four rows. Every integer $t$ greater than one gets a row for free since $\binom{t}{1}=t$. Each column on the left increases strictly, so we need a match in three other columns. For 3003 they’re columns 2, 5 and 6.

We start with the largest column index, where there are the fewest rows to check. A single prime can rule out a whole smaller column. For instance, divide the numbers in column 2 by 3 and the only possible remainders are 0 and 1. The 1001 we started with leaves a remainder of 2, so it never appears in that column.

The proof works independently of the search. Whether eight is the maximum for the entire triangle remains open.

## Paper and proofs

[Paper](https://github.com/anotb/pascal-multiplicity/blob/v1.0.0/paper/pascal.pdf) · [Both theorems in Lean](https://github.com/anotb/pascal-multiplicity/blob/v1.0.0/Solution.lean) · [Verification](https://github.com/anotb/pascal-multiplicity/blob/v1.0.0/verification/README.md) · [Search and results](https://github.com/anotb/pascal-multiplicity/tree/v1.0.0/search)

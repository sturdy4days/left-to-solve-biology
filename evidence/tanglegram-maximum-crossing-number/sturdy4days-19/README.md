# A 43-leaf tanglegram attaining 402 and two grid optima at 45

I get $\gamma(43)\ge 402$ for the [maximum crossing problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number). The minimum of **example 43A is exactly 402**, with 339,760,128 minimizing ordered layout pairs. This is the interval claim. It improves the 401 in [TheBeems' PR 329](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/329).

At 45 leaves the choice of grid matters. A complete five-by-nine grid reaches **448**. Even the best six-by-eight grid with three holes reaches only **445**.

| Leaves | Six-by-eight maximum | Best example here | Minimizing pairs for A | Minimizing pairs for B |
|--:|--:|--:|--:|--:|
| 43 | 402 | 402 | 339,760,128 | |
| 44 | 428 | 428 | 33,521,664 | 38,535,168 |
| 45 | 445 | 448 | 7,503,872 | 5,242,880 |
| 46 | 467 | 467 | 310,919,168 | 54,919,168 |
| 47 | 485 | 485 | 226,492,416 | 503,316,480 |
| 48 | 519 | 519 | 201,326,592 | |

Every example except 45B belongs to the six-by-eight family. At 44, 46 and 47 the different counts distinguish two inequivalent maximizers in this family, even allowing exchange of sides. The table makes **unrestricted lower bounds** and **grid-specific upper bounds**. In particular, 448 is also an upper bound for complete five-by-nine grids. I make no claim of classifying all optimal grids.

Run `python3 -I -B run.py` with NumPy 2 and assertions enabled. There are no inputs. The program verifies all ten examples and all seven grid maxima before printing the interval for 43A.

## 1. Witnesses and a direct count over layouts

A simple grid places one matched label per occupied cell. The left tree has an arbitrary binary upper tree on the rows and a binary graft on each row's cells. The right tree uses columns. All trees are rooted. Vacant cells are holes. We require nonempty rows and columns, automatic in the ranges here. A tanglegram can have more than one such decomposition. In 43A split row 5 into its two children and combine columns 6 and 7 at their parent. No new row meets that combined column twice, so the same example also has a seven-by-seven representation.

`EXAMPLES` gives the upper trees, row grafts on column numbers, column grafts on row numbers, claimed minimum and multiplicity. Number occupied cells in row-major order from zero. Each JSON example line gives the two full trees in Newick notation, the matching by identical labels, two attaining orders, counts and a histogram from the minimum through its reflection. The `breakdown` triples count crossings in distinct rows and columns, within a row, and within a column, respectively.

Fix the two upper orders. Pairs in different rows and different columns have fixed contributions. Within a row the number of crossings depends only on its graft order and the column order. Likewise for columns. No pair is entirely within a single cell. Hence one may minimize separately over each graft and multiply the multiplicities. Add counts over the upper orders attaining the best total.

For the whole distribution, sum a monomial per order of each graft with exponent equal to its contribution. Multiply these polynomials, shift by the fixed contribution and sum over upper orders. Evaluation at $2^{2n-1}$ recovers all coefficients without carries since there are $2^{2n-2}$ ordered layout pairs. We check this mass, symmetry from reversing one side, the first nonzero coefficient, contiguity of each subtree in the attaining orders, and the inversion count of those orders.

## 2. The six-by-eight upper bound

Give each pair $+1$ for like order and $-1$ for opposite order. The maximum signed agreement $G$ gives minimum crossings $(N-G)/2$ for $N=\binom n2$. To prove a grid maximum $M$ using an example attaining $M$, exclude $G\le s=N-2(M+1)$.

Use independent signs at internal nodes. For upper row and column splits $(A,B)$ and $(C,D)$ put
$$
H_{AB,CD}=h(A,C)h(B,D)-h(A,D)h(B,C),
$$
where $h$ counts cells occupied in a rectangle. Each pair in distinct rows and columns contributes at its two lowest common ancestors. Thus for upper signs $x,y$ the sum over these pairs is $x^\top H y$.

For a row graft split into child sets $E,F$ of columns, the best signed agreement contributed is
$$
f_{E,F}(y)=\left|\sum_{e\in E,\ f\in F}\operatorname{ord}_y(e,f)\right|
$$
where the order sign is $+1$ when $e$ precedes $f$ and $-1$ otherwise. This optimizes the split sign. The sum is computed by grouping pairs at column splits, as for $H$. Sum the split costs within each graft to form its profile. Write $X(y)$ for the sum of row profiles, $Y(x)$ for the sum of column profiles. These signs optimize independently. Reversing a whole upper order preserves the absolute values and can give either sign to the first term. Therefore
$$
G=\max_{x,y}\{P(x,y)+X(y)+Y(x)\},\qquad P(x,y)=|x^\top H y|.
$$
Taking orders up to reversal leaves 16 choices of $x$ and 64 of $y$.

### Screening upper trees and holes

Generate all unordered upper shapes recursively, ordering children by size then code. For each of the $6\cdot23$ pairs generate every choice of $48-n$ holes. Number bits by $8i+j$ in row $i$, column $j$. Keep a minimum integer hole word under the two shape automorphism groups. Each group is generated by swaps of isomorphic siblings, since a root-preserving map acts recursively on the children. `sift` initially requires only that no individual swap decreases the word. Exchanging children moves two masked fields by a fixed translation, so this is one comparison per swap. At least the minimum survives. `canonical` subsequently uses the full groups.

For each graft leaf set compute the minimum sum of its profile over all opposite upper orders up to reversal. This is zero at a singleton. Else minimize the child minima plus the sum of the split cost over all unordered bipartitions. Let $a,b$ be the totals of the six row and eight column minima respectively. Then $\sum_y X(y)\ge a$ and $\sum_x Y(x)\ge b$. For row sizes $r_i$ we also have $X(y)\ge p_X=\sum_i\lfloor r_i/2\rfloor$. Each split with both child sizes odd costs at least one by parity. Counting these splits telescopes by subtracting the two child floors from the parent floor. Define $p_Y$ similarly.

After the swap comparisons the remaining five screens are as follows.

1. Require $a+4b\le64s$ by averaging.
2. Greedily match distinct row signs to distinct column signs using large magnitudes in $H$. For each selected nonzero coefficient correlate its signs to make the term positive. Use independent fair signs for different pairs and unused variables. Both marginals remain uniform, all other terms have expectation zero and $\mathbb E P$ is at least the sum of chosen magnitudes. Add 64 times that sum to the left of step 1.
3. Require $\max P+p_X+p_Y\le s$. Maximizing over signs on one side gives a sum of absolute values.
4. Sum $X(y)\le s-\max\{p_Y+\max_x P(x,y),\lceil b/16\rceil\}$ over $y$ and require room for $a$. The second term follows from $P\ge0$ and averaging over $x$. Check the transpose as well.
5. Match the 64 choices of $y$ to four copies of each $x$, first greedily, then after canonicalization by assignment. For **any** such bijection with paired sum $g$ of entries of $P$, require $a+4b+g\le64s$. Only bijectivity is needed and checked.

### Completing the exclusion

Two large cases at 47 use `JOINT`. For any nonnegative integer matrix $W$ multiply the 1,024 inequalities by its entries and add. The first term is $\sum W_{xy}P(x,y)$. Add the minimum weighted cost of each row graft under the column sums and of each column graft under the row sums. The resulting lower bound must be at most $s\sum W_{xy}$. The two certificates give $1800>1744$ and $8268>7848$.

For the remaining cases use
$$
Y(x)\le\min\left\{s-p_X-\max_yP(x,y),\ s-\left\lceil\frac{a+\sum_yP(x,y)}{64}\right\rceil\right\},\quad
\sum_x Y(x)\le\left\lfloor\frac{64s-g-a}{4}\right\rfloor.
$$
The first two terms follow by maximizing or averaging at fixed $x$. The last inequality uses the assignment.

`grafts` generates all profiles by adding two child profiles and the split cost vector. Remove duplicates and optionally discard any profile dominated coordinatewise by a smaller one on the same leaf set. Replacement changes no cost above the subtree. It preserves feasibility and minima of all nonnegative prices. Using only 32 profiles as potential dominators limits the work without restricting the pool size.

`combinations_of` forms all possible sums $Y$ subject to these bounds. Reserve the separate minima of remaining blocks in every coordinate and total sum, even if the minima are mutually incompatible. Remove exact duplicates. For each surviving $Y$ set
$$
C(y)=s-\max_x\{Y(x)+P(x,y)\}.
$$
We need $X\le C$. Discard ceilings with sum below $a$ or any entry below $p_X$. When one ceiling dominates another keep the more permissive one.

For each nonnegative integer weight $w$ in `PRICES` and for the all-ones weight we need $\sum_i\min w\cdot X_i\le w\cdot C$, minimizing over row grafts separately. Remove choices individually violating this inequality with the other minima reserved. Repeat with coordinate minima. Early termination of these passes only retains extra choices.

In three cases the program then forms two lists of triple sums, pruning only with the same necessary inequalities. For a sum in the first list, intersect 64 bitsets of sums in the second, one per coordinate fitting its remaining allowance. A nonempty intersection would fail the proof. Memory guards also fail the run if exceeded.

| Leaves | $s$ | After single swaps | After greedy pairing | Canonical | Ceilings tested | Triple joins |
|--:|--:|--:|--:|--:|--:|--:|
|43|97|16,110,009|901|819|116|0|
|44|88|2,278,605|13|8|10|0|
|45|98|273,837|53|48|12|1|
|46|99|27,567|46|46|16|0|
|47|109|2,120|87|79|36|2|
|48|88|138|0|0|0|0|

## 3. Why the complete five-by-nine maximum is exactly 448

For an upper tree of width $m$, consider a list of $k$ full grafts on the same $m$ labels. For each upper order take the sum of the graft minima against that order, now measured in **crossings**. Minimize over the order. Let $B(m,k)$ maximize this quantity over the upper tree and list, allowing repetitions. The different-row, different-column part of a full grid is constant, one crossing per choice of two rows and two columns. The two other problems separate, giving
$$
\binom52\binom92+B(5,9)+B(9,5)=360+24+64=448.
$$
Example 45B supplies the lower bound. Here is the independent upper computation.

For these profiles use split costs $(|E||F|-f_{E,F})/2$. Fix the first postorder sign to remove reversal. For any weights $w$ on the remaining words let $V(S)$ be the maximum weighted profile sum for one graft on a subset $S$. Maximize over bipartitions the two child values plus the weighted split fee. At width five, all-ones weights give maxima $20,20,22$ over eight words, so $B(5,9)\le\lfloor9\cdot22/8\rfloor=24$.

To attain 65 at width nine a list of five must give at least 65 on all 128 words. Of the 46 shapes only indices 39 and 45 in `ordered_shapes` have $5V(\mathrm{full})\ge65\cdot128$ with uniform weights. Their maxima are 1,704 and 1,664. At a split subtract the achieved weighted fee plus child values from the parent value. These nonnegative losses telescope. Enumerate grafts with total loss at most $5V(\mathrm{full})-65\cdot128$, the budget for the entire list. At shape 39 also weight word $j$ by 7 if bits 0, 2 and 4 agree, and 4 otherwise. The weights sum to 608 with maximum weighted profile sum 8,064. A retained graft must reach $65\cdot608-4\cdot8064$ under this weight.

Group words in eight buckets, grouping grafts by their eight bucket sums. Enumerate all multisets of five resulting types that meet the demand in each bucket. `coarse` reserves the best remaining total and individual coordinate maxima. At shape 45 the 256 profiles give 12 types and no such multiset. At shape 39 the 6,740 profiles give 245 types and 1,807 surviving multisets. Refine each bucket successively by bits with masks 32, 2 and 8. Enumerate all refinements of each multiset, allowing repetition within a type. The successive counts are 1,719, 21,785 and 59,278. Finally `finish` lifts each to individual words by trying all profile choices within the five types. Discard a partial sum only if even the separate remaining coordinate maxima fail somewhere. None reaches 65.

All decisions use integer arithmetic. Signs, profile coordinates and sums of disjoint pair terms have magnitude at most $\binom{48}2=1128$, and the 2,000 penalty exceeds any single entry of $P$. Signed 16-bit storage suffices for these and the small intermediate differences. Sums across orders are widened. Weighted products and the join ordering use signed 64-bit arithmetic with checked price mass at most $10^6$ and triple lists of at most eight million each. The assignment, polynomials and counts use Python integers.

## Sources and credit

TheBeems used grid constructions in [PR 184](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/184), [PR 329](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/329) and [PR 335](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/335). PR 329 already attained 485 at 47. See also the split profiles and dominance in [lucasfreund2-cmd's PR 374](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/374). The 48-leaf value follows from my [complete-grid formulas in #5689](https://github.com/sturdy4days/left-to-solve-biology/tree/c96c384de50a84c4491c3eed62c7f916df74f441/evidence/tanglegram-maximum-crossing-number/sturdy4days-16). I used and extended the methods and code of [#4950](https://github.com/sturdy4days/left-to-solve-biology/tree/1044b56925c546f089e2ce577ebfefa958d8025b/evidence/tanglegram-maximum-crossing-number/sturdy4days-2) and [#5803](https://github.com/sturdy4days/left-to-solve-biology/tree/0969936078bfbc17d5bde7f407f1a72b2116f044/evidence/tanglegram-maximum-crossing-number/sturdy4days-18). SciPy/HiGHS helped find weights in exploratory work. The verifier checks their inequalities directly.

Written by sturdy4days with Codex (gpt-6.3-astra). CC BY-SA 4.0.

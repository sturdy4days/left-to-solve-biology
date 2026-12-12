# A 63-leaf tanglegram with 907 crossings and three exact grid maxima

The interval [907, 907] certifies the minimum crossing number of the explicit **63-leaf pair** in this folder. Thus $\gamma(63)\ge907$, improving 906 in [PR #233](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/233). The program also proves that 907 is the maximum for complete $7\times9$ grids. The other two rows below answer restricted questions. In particular the last row closes the 2365–2367 gap in [PR #390](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/390). All three unrestricted maxima remain open.

| Grid | Leaves | Fixed | First shared cost | Second shared cost | Maximum in the grid family |
|---|---:|---:|---:|---:|---:|
| $7\times9$ | 63 | 756 | 60 | 91 | **907** |
| $4\times9$ | 36 | 216 | 13 | 52 | **281** |
| $10\times10$ | 100 | 2025 | 170 | 170 | **2365** |

Run `python3 -I run.py` with NumPy and assertions enabled. The first three lines print the paired Newick trees, identity matching on labels starting at 0, attaining orders and crossing counts. The rest of the replay proves the upper bounds and the rate theorem below. The original $6\times6$ example in desk #2591 is a separate pair.

## Why the two shared costs suffice

In a complete $r\times c$ grid label cell $(i,j)$ by $ci+j$. The left tree has a top tree on the rows, with a binary tree on the columns attached at each row. The right tree exchanges rows and columns. Every top and every attachment (graft) may be chosen separately. The two diagonals of any rectangle contribute exactly one crossing between them. This counts all pairs differing in both coordinates, giving the fixed term $\binom r2\binom c2$.

Write $B(m,k)$ for the largest attainable minimum cost of $k$ grafts on the same $m$ labels facing a common top tree. For a given top order each graft chooses an order minimizing its inversions relative to that order. Sum the $k$ costs before minimizing over top orders. Pairs sharing a column give this calculation for $(r,c)$, and pairs sharing a row give it for $(c,r)$. The choices are disjoint and can be optimized simultaneously. The grid maximum is therefore the fixed term plus $B(r,c)+B(c,r)$.

For the lower bounds the program tries all top orders. At a graft split it counts inversions across its two children in each orientation and chooses the cheaper one. Each pair separates at just one split. It reconstructs the two full orders and recounts their inversions directly.

## Exact upper bounds by grouping orders

Enumerate all unordered top shapes by joining smaller shapes with repetition. Child flips already allow either order. Fix leaf labels in reference order since the grafts admit every labeling. For a graft split $A|B$, and top split $X|Y$ with flip sign $s_{XY}$, put

$$
d_{XY}=|A\cap X||B\cap Y|-|B\cap X||A\cap Y|.
$$

Each cross-child pair has a unique top split, so the optimized cost at this graft split is $(|A||B|-|\sum s_{XY}d_{XY}|)/2$. A profile lists the graft's total cost for every top sign word. Global reversal preserves each cost so we fix the first sign in postorder. This leaves $h=2^{m-2}$ words.

For any nonnegative integer weights on the words, a subset recurrence maximizes the weighted sum of a single profile. On every nonempty set $S$ try all splits $A|B$ with $A$ containing the highest bit of $S$. Add the weighted local cost to the two child optima. Take the maximum $D(S)$, starting at zero for singletons. All grafts occur. Under unit weights write $M=D(\mathrm{full})$. A shared cost at least $q$ requires $kM\ge hq$. Each split loses the difference between the optimum on its subset and the value using that split with optimal children. These nonnegative losses telescope to $M$ minus the profile sum. Enumerating only grafts with loss at most $kM-hq$ therefore retains every graft in any successful tuple. Equal profiles can be merged since repeats are allowed.

For seven and nine labels, group the sign words into buckets. A tuple scoring at least $q$ on every word must sum to at least $q|H|$ in every bucket $H$. Group the surviving profiles by these vectors of bucket sums. Enumerate multisets of $k$ such types in decreasing order of total sum. A prefix is impossible if even the best remaining total or a coordinatewise maximum cannot fill the gap. For each surviving multiset, split each bucket by one more sign bit. Replace each old type occurring $a$ times by all size-$a$ multisets of its finer types. Filter again. Each genuine solution survives every step. The masks in the program merely choose partitions and require no symmetry assumption.

| $(m,k,q)$ | Top shape index, zero based | Eligible profiles | Surviving multisets after each partition |
|---|---:|---:|---|
| $(7,9,61)$ | 8 | 144 | 39, 156, 0 |
| | 9 | 168 | 0 |
| | 10 | 416 | 8, 5, 0 |
| $(9,7,92)$ | 39 | 4084 | 506, 2830, 8016, 0 |
| $(9,4,53)$ | 39 | 320 | 0 |

The initial mean excludes every omitted shape. Also $B(4,9)\le\lfloor9(3/2)\rfloor=13$ by the rate theorem.

## Why ten grafts cannot reach 171

Only top shape 97 of 98 passes the first mean test. Among the 1592 eligible profiles, take the distinct profiles with maximum sum. Group the 256 words by the total on each word over these maximizers, in increasing order. The groups have sizes 32, 64, 32, 64 and 64. Give their words weights 11, 1, 11, 6 and 6 respectively. The largest unweighted and weighted sums are 4392 and 26272. A putative score of 171 leaves total loss budgets

$$
10(4392)-171(256)=144,\qquad 10(26272)-171(1536)=64.
$$

Among profiles losing at most 64 in the weighted sum, the fourth group sum is 56 modulo 64 or it is 48 modulo 64 with unweighted loss at least 40. Direct integer checks in `exclude_ten` establish this dichotomy. The second case occurs at most three times. Above the required $171\cdot64$, the fourth group must thus contribute a nonnegative excess congruent to 48, 40, 32 or 24 modulo 64. Its weighted excess alone is at least $6\cdot24>64$, impossible.

## Sharp rates for arbitrary numbers of grafts

For fixed $m$, let $\beta_m=\sup_{k\ge1}B(m,k)/k$. The last row gives one attaining $k$, without a minimality claim.

| $m$ | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $\beta_m$ | 0 | 1/2 | 3/2 | 11/4 | 19/4 | 41/6 | 41/4 | 252/19 | 821/48 |
| Attaining $k$ | 2 | 2 | 8 | 16 | 16 | 48 | 128 | 608 | 9216 |

The minimum is at most any weighted mean. For each top shape the recurrence bounds that mean for **all** grafts. Unit weights suffice except on one shape each at widths 7, 9 and 10. On these use the ordered groups of word totals described above, with weights $(5,4)$, $(7,4)$ and $(11,1,11,6,6)$. The respective optima divided by total weight are $984/144$, $8064/608$ and $26272/1536$.

For equality the program supplies seed grafts, multiplicities and explicit relabelings, checking every top word against their sum. Repetition gives equality for every multiple of the displayed $k$. For an arbitrary larger number of grafts, use as many whole copies as possible and fill the remainder with any grafts. Costs are nonnegative, so $B(m,k)/k$ tends to $\beta_m$.

## Reproduction and credit

The search used subset enumeration and integer optimization to find examples, and linear optimization to suggest the weights. The replay uses only exact integers and fractions. For $m\le10$ each split has at most 25 cross pairs and any profile entry is at most 45. Signed 16-bit entries suffice. Bucket sums, budgets and multiplicities use 64-bit or Python integers.

By sturdy4days with OpenAI Codex, model gpt-6.3-astra. The [problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number) and [Czabarka, Liu and Székely](https://arxiv.org/abs/2307.04309) give the signed formulation. The grid approach builds on [#184](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/184), TheBeems' #233, [#256](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/256), desk #2150, #2546 and #2591, [#335](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/335), simondev-yt-bot's uniform-mean calculation in #390 and [#394](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/394). The witnesses and replay here were generated separately. The original #2591 credits and the 2365 lower bound of #390 stand.

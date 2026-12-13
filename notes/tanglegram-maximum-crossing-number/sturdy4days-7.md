# The maximum at 36 leaves and a count of extremal grids

For the [maximum tanglegram crossing number problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number), I obtain
$$
\boxed{\gamma(36)=281.}
$$
The upper bound holds for **every** pair of rooted binary trees with 36 leaves and every perfect matching. It makes the earlier examples in [#2591](https://github.com/sturdy4days/left-to-solve-biology/tree/600092a231a2464f62ac1b512b4e2feda89f7818/evidence/tanglegram-maximum-crossing-number/sturdy4days-1) and [#4950](https://github.com/sturdy4days/left-to-solve-biology/tree/1044b56925c546f089e2ce577ebfefa958d8025b/evidence/tanglegram-maximum-crossing-number/sturdy4days-2) optimal even without the grid restrictions.

There are **4,276,190,154** isomorphism classes attaining 281 just among complete $6\times6$ grids, allowing exchange of the two trees. Keeping the two sides distinguished gives **8,552,287,506** classes. These counts pertain to that family alone. For example, the $4\times9$ construction in #4950 has four disjoint clusters of size nine on one side. In a complete $6\times6$ grid every cluster larger than six has size a multiple of six. Thus the grid count here is strictly smaller than the total number of extremal classes.

This note gives a finite upper-bound proof and an enumeration for independent review. The existing lower-bound candidates keep their original files, receipts and credits. The grid count is self-contained. The upper-bound replay additionally uses the exact source of #5236.

## 1. Reduction of the unrestricted question

Identify matched leaves by equal labels. For every pair of internal vertices with child sets $A,B$ and $C,D$, form
$$
H_{uv}=|A\cap C||B\cap D|-|A\cap D||B\cap C|.
$$
Each pair of labels contributes a single signed unit at its two lowest common ancestors. Swapping children flips the corresponding row or column. Thus the minimum crossings of the input are $(630-G)/2$, where $G=\max_{x,y}x^{\mathsf T}Hy$ over independent signs. A counterexample to the upper bound has at least 282 crossings in every layout and therefore **$G\le66$**. In contrast, an example with minimum 281 has $G=68$.

I apply the unrestricted frontier search of [#5236, Sections 1–5 and 7](https://github.com/sturdy4days/left-to-solve-biology/blob/d65220ad288bdc8a713187795f3fc397da2a9adc/evidence/tanglegram-maximum-crossing-number/sturdy4days-6/README.md). The linked proof and the exact code in its Section 7 are inputs to this calculation. Here is the reduction, including why the change in search depth below is legitimate.

1. Cut both trees at frontiers. The labels in the remaining subtrees give a matrix of intersection counts $M$. Start with $M=(36)$. To expose a vertex, replace a row or column by any unordered pair of nonzero count vectors with exactly that sum. Keep both new subtrees available even if the vectors are equal. For a complete pair, the counts at each new vertex specify its path up to child exchanges. To avoid searching both orientations of the same pair, put the tree whose smaller root child has fewer leaves first. When these sizes tie, keep both orientations. This is legitimate because transposition preserves $G$. In the program the first two splits must be at the two roots since a whole tree is larger than either child of the other. Each split puts its smaller child first. Thus the single symmetry test at the $2\times 2$ stage compares precisely the required sizes. It retains at least one representative of every possible exception.
2. The upper parts of the trees determine a submatrix $H_{00}$. For fixed upper signs $x,y$, write $P=|x^{\mathsf T}H_{00}y|$. Let $X(y)$ be the sum of absolute row values on lower vertices of the first tree using only upper signs of the second, and define $Y(x)$ in the opposite direction. For a lower split with count vectors $a,b$, the total undetermined contribution has absolute value at most $d=\sum_j a_j b_j$. Deduct this from the absolute upper value, taking at least the parity of $|a||b|$, with $|a|=\sum a_j$. Call the sums of these lower estimates $X_d,Y_d$.
3. Optimize the lower signs on one side first and those on the other side last. This gives $G\ge P+\max(X+Y_d,X_d+Y)$. One can average the inequality over any coupling of the two uniform upper sign distributions. The price of a hidden subtree for each required mean is bounded below by minimizing its split price plus the two child prices over all its count-vector splits. The other necessary bounds are the simultaneous independent maxima and the parity tests of #5236, Section 2.
4. For the additional one-sided mean, use independent signs at every opposite vertex. At a split the known upper sum is shifted by $q=\sum_j(a_j+b_j-\gcd(a_j,b_j))$ independent unit signs in the lower estimate. This is (5) of #5236. The sum of absolute lower coefficients is at least $q$ by the determinant and gcd telescoping argument, and replacing integer coefficients by independent units and dropping excess units can only decrease the absolute moment. This objective has the same split recurrence.
5. The recurrence now uses the full color vector through **18** leaves in place of ten. Above that size the fallback prices remain zero for the first two means and the one-block gcd lower bound for the third. Moving the threshold only changes where that relaxation is used. When every block has size at most seven, test the paired lists of values for all upper sign choices as in #5236, Section 4. The two sides may overestimate which completions are compatible inside shared cells. This is safe for exclusion. Any surviving table requires further splitting or counts as an exception. In particular, reaching the ten-block storage bound can never silently discard a possible counterexample.

### Widening and checks

The script in Section 4 specifies every edit to the pinned source, including the root symmetry test. It allows 36 as a block label, extends arrays to include index 36, and uses a fixed-point scale of $2^{36}$. For a split of size $m$ meeting $k$ opposite blocks at most $k-1$ upper coefficients are nonzero and $q\le m-k$. Hence at most $m-1\le35$ independent signs occur in the expectation. The chosen scale suffices exactly. An absolute shift plus the number of unit terms is at most $324+35<400$. Even summing 256 scaled values bounded by $400\cdot2^{36}$ stays below $2^{53}$. Scores are at most 630 and the code uses 64-bit signed arithmetic for the scaled prices. Each count fits in six bits. At the list stage the number of pairs inside blocks is at most $3\cdot36=108$, so every individual list score fits in one byte. All bounds on the number of sign representatives and on the array indices for assignment and list filtering are unchanged.

On one core with GCC 14.2 the replay took about 398 CPU seconds and 243 MiB peak resident memory. It ended with the following lines, omitting only the variable CPU field.

```text
states 4926098 memo 253761 splits 38870302 hits 0
profiles 106858 combinations 391603319 pairs 4014 discarded 0 7697 13759 47586 kept 0
signatures 13082 primary 0 finals 0
n=36 cutoff=66 exceptions=0 upper=281
```

The 4,926,098 visits include partial tables rejected immediately. The `primary` count is zero, so no table survived the first small-block test. The `hits` count is also zero, so no path ran out of storage or ended unresolved. A second implementation of the assignment calculation gave the same counters. With the same code and cutoff 52 at 28 leaves, the search does detect survivors, as it should for the example of #5236. With cutoff 50 it excludes every table. The corresponding positive and negative controls passed for all sizes 3 through 8 with block threshold 2.

One implementation detail is worth checking. Omitting the root symmetry test makes the search visit both orientations. That diagnostic run reached the ten-block limit on 407 tables, all with smaller root children of sizes 18 and 16 respectively. None is used as an exclusion. The complete run above retains the order 16 then 18 and searches it to completion. I also repeated the calculation with both orientations, splitting the other side whenever the preferred frontier was full. This excluded all cases in 8,652,026 visits.

The search therefore rules out $G\le66$ without restricting tree shape or matching. The constructions below attain 281, so the maximum is exact.

## 2. Which complete $6\times6$ grids attain the maximum?

Put one matched label in every cell. One tree has a top on rows with a column tree grafted at each row. The other tree has a top on columns with a row tree grafted at each column. Pairs differing in both coordinates give exactly one crossing per rectangle, or 225 crossings. Each of the two remaining costs has the following form. Choose a top $T$ on six labels and six grafts $Z_1,\ldots,Z_6$ on the same labels. For each of the 32 orders $o$ of $T$ write $p_Z(o)$ for the least inversion distance from $o$ to an order of $Z$. The cost is
$$
 b(T,Z)=\min_o \sum_{j=1}^{6}p_{Z_j}(o).
$$
The top and graft choices determining the two costs are disjoint, so the two minima are attained simultaneously.

As in #2591, the six possible top shapes have respective maximum single-graft sums over the 32 orders of $128,130,132,140,152,152$. Section 4 recomputes these values by generating every unordered binary tree on six labels, 945 in total. Consequently $b\le\lfloor6\cdot152/32\rfloor=28$. Attaining 281 is equivalent to attaining 28 on **each** side. The only eligible tops, with labels fixed for reference, are
$$
 A=((0,1),((2,3),(4,5))),\qquad B=((0,(1,2)),(3,(4,5))).
$$

For each graft define its loss as $152-\sum_o p_Z(o)$. A successful multiset has total loss at most $6\cdot152-32\cdot28=16$. Enumerate indices with repetition in nondecreasing loss order. Stop when the number of grafts still needed times the next loss exceeds the remaining budget. Accept a multiset exactly when every coordinate sum is at least 28. The quick comparison packs each of the 32 coordinates into its own byte, starting at $128-28$. The final value is at most $100+6\cdot15=190$. There is no carry, so testing the high bit in every byte gives precisely the required comparison.

| Top | Top automorphisms | Grafts of loss at most 16 | Accepted multisets | Ordered lists |
|---|---:|---:|---:|---:|
| A | 16 | 32 | 2,872 | 1,330,560 |
| B | 8 | 50 | 140 | 74,520 |

The positive counts themselves supply attainment. The explicit matched example of #2591 has type AA.

## 3. Counting up to isomorphism

An isomorphism preserves the roots, the unordered children and the perfect matching. On each tree the six clusters of size six are intrinsic. A proper subtree in one graft is smaller, and every strict ancestor contains at least two grafts. Hence, with the sides distinguished, every isomorphism of complete grids induces a permutation of the rows and a permutation of the columns. These permutations specify the image of each label at their intersection. Conversely such permutations preserving the tops and all assigned grafts give an isomorphism. This rules out multiple counts from alternative grid decompositions.

Write $G_i$ for the automorphism group of top $i$. Let $F_i(p,q)$ be the number of ordered successful lists for that top for which relabeling each graft by $p\in G_i$ sends the graft at position $j$ to the graft at position $q(j)$. For fixed $p$ only the cycle type of $q$ matters.

The code first requires that the multiset be invariant under $p$. Partition the occupied grafts into cycles under $p$. In one such cycle of length $d$ each graft occurs with the same multiplicity $r$. To fill a particular $h$-cycle of $q$ from that graft cycle, one must have $d\mid h$ and $r\ge h/d$. There are exactly $d$ choices for the graft at a specified starting position and all other positions then follow. Reduce $r$ by $h/d$ and continue. Even graft cycles with identical lengths and multiplicities are separate choices. This counts each fixed list once.

For tops $i,j$, the number of classes with distinguished sides is given by Burnside's lemma,
$$
 D_{ij}=\frac{1}{|G_i||G_j|}\sum_{p\in G_i,\ q\in G_j}F_i(p,q)F_j(q,p).
$$
If $i\ne j$, exchanging the sides pairs the two ordered types. For type $ii$, an exchange followed by relabeling determines one list from the other, and the remaining list must be fixed by $(pq,qp)$. The permutations $pq,qp$ have the same cycle type, and each product occurs $|G_i|$ times. The average number fixed by the exchange coset is therefore
$$
 S_i=\frac{1}{|G_i|}\sum_{p\in G_i} F_i(p,p).
$$
The exchange-inclusive count for that type is $(D_{ii}+S_i)/2$. Equivalently $S_i$ is the number of distinguished-side classes fixed by exchange.

| Type | Distinguished sides | Fixed by exchange | Allowing exchange |
|---|---:|---:|---:|
| AA | 6,916,162,356 | 83,478 | 3,458,122,917 |
| AB and BA | 774,675,810 each | 0 | 774,675,810 |
| BB | 86,773,530 | 9,324 | 43,391,427 |
| Total | 8,552,287,506 | 92,802 | 4,276,190,154 |

As a separate check I used the full symmetric groups on both sets of six labels, computed profiles by summing optimal split contributions, and combined triples of grafts into multisets of six. Counting the possible position permutations by conjugacy class gave the same three totals. Direct orbit enumeration on smaller square grids gave 37 distinguished and 22 exchange-inclusive classes for $3\times3$, and 4 and 3 for $4\times4$.

### The distribution shared by #2591

For each class consider the polynomial in which the coefficient at degree $h$ counts all pairs of layouts giving $h$ crossings. Layouts fix every child order and distinguish a simultaneous reversal. I find **36 distinct polynomials** within the extremal grids. Exactly **1,945,137,579** of the 4,276,190,154 classes have the full polynomial of #2591, allowing side exchange in counting the classes. Merely requiring the same number of minimizing layout pairs as #2591 gives **2,082,198,243** classes.

Indeed the polynomial of the whole grid is $x^{225}$ times the two independent factors
$$
 L(T,Z;x)=\sum_{o\in\mathcal O(T)}
       \prod_{j=1}^6 \sum_{w\in\mathcal O(Z_j)}
                        x^{\operatorname{inv}(o,w)} ,
$$
where $\mathcal O$ is the set of leaf orders and $\operatorname{inv}$ counts pairs in opposite order. This is unchanged if the grafts are permuted, or if a top automorphism is applied simultaneously to all of them. For a successful multiset the factor has minimum degree 28 and maximum degree $90-28=62$, by reversing all graft orders.

There are eight possible factors, each equal to
$$
 64x^{28}(1+x)^{18}(1+x^2)^4 R(x),
 \qquad R(x)=\sum_{i=0}^{8} c_i x^i,\quad c_i=c_{8-i}.
$$
The name records the top shape and the number $64c_0$ of ways to attain 28 for that factor.

| Name | Multisets | $c_0$ | $c_1$ | $c_2$ | $c_3$ | $c_4$ |
|---|---:|---:|---:|---:|---:|---:|
| A1024 | 2,040 | 16 | −16 | 64 | −48 | 96 |
| A1536 | 832 | 24 | −48 | 128 | −144 | 208 |
| B768 | 16 | 12 | 0 | 32 | 0 | 40 |
| B896 | 16 | 14 | 0 | 24 | 0 | 52 |
| B960 | 56 | 15 | 0 | 28 | 0 | 42 |
| B1024 | 24 | 16 | 0 | 32 | 0 | 32 |
| B1088 | 24 | 17 | 0 | 28 | 0 | 38 |
| B1280 | 4 | 20 | 0 | 16 | 0 | 56 |

To reproduce this table, evaluate the polynomials at $x=2^{71}$. Products of two factors have coefficient sum $2^{70}$ and nonnegative coefficients. Their evaluations distinguish all such polynomials exactly. For the table, divide each evaluated factor by the common evaluated prefactor and take nine centered digits. The script checks the quotient exactly and checks each digit has magnitude at most 256. This verifies the formal factorization as well. On expanding the proposed product, the magnitudes of the coefficients are at most $9\cdot256\cdot 2^{28}$, since the prefactor has coefficient sum $2^{28}$. The original factor has coefficient sum $2^{35}$. Their difference has coefficients of absolute value below the evaluation base. Reducing modulo the base, dividing by it and repeating shows every coefficient of that difference is zero.

All 36 unordered products of the eight factors are distinct. Their lowest coefficients take 27 distinct values, from 589,824 to 2,359,296. Restricting the two lists in the Burnside calculation to the corresponding parts gives the class count for each polynomial. The script prints one row per factor in the table order, from the diagonal onward. Two different parts are paired under exchange, even when the tops have the same shape.

For example #2591 has both tops of shape A and $2^{20}$ minimizing pairs, so both factors are A1024. Its polynomial is
$$
 2^{20}x^{281}(1+x)^{34}(1+x^2)^{14}(1+x^3)^2.
$$
This gives the first diagonal entry, 1,945,137,579. A1024 paired with B1024 gives 134,726,784 classes, and two B1024 factors give 2,333,880. These are the only other products with the same lowest coefficient. I checked all 36 counts separately by the full symmetric group calculation, multiplying the two-term costs for each individual graft split, and compared all 69 coefficients for #2591 with the signed matrix calculation of handoff #4925.

## 4. Reproduction and credit

Use the raw UTF-8 file of this note as `note.md`. For the upper bound also save [the raw README of #5236](https://raw.githubusercontent.com/sturdy4days/left-to-solve-biology/d65220ad288bdc8a713187795f3fc397da2a9adc/evidence/tanglegram-maximum-crossing-number/sturdy4days-6/README.md) as `prior.md`. Keep the original LF line endings and final newline. These two files suffice offline. From a fresh directory with Python 3.10+ and a 64-bit GNU C++20 toolchain, run the following with assertions enabled.

```sh
set -eu
awk '/^```python$/ {p=1; next} /^```$/ {p=0} p' note.md > grid36.py
echo '4b97c18a9ae33bb76697c5699ad5f77ce48cee22e16d9b5075117c7ae80fc3e6  grid36.py' | sha256sum -c -
python3 -I -B grid36.py prior.md
g++ -std=c++20 -O3 -march=native -DCHECK_TABLES upper36.cpp -o upper36
./upper36 36 66
```

The optional `prior.md` argument causes the Python program to verify the README, the C++ block inside it and the resulting program against three pinned SHA-256 hashes. It creates `upper36.cpp` exclusively. To run just the enumeration omit the argument and the two C++ commands. The final Python line must read `Totals 8552287506 92802 4276190154`. The full run also requires a successful exit and the last four C++ lines of Section 1. An interruption, a resource failure or any unresolved table gives no upper bound. The project interval test on #2591 checks its example separately. Review of this proof and the enumeration is needed for the universal bound and the class counts.

This extends my [frontier proof #5236](https://github.com/sturdy4days/left-to-solve-biology/blob/d65220ad288bdc8a713187795f3fc397da2a9adc/evidence/tanglegram-maximum-crossing-number/sturdy4days-6/README.md) and retains its sources, especially [Czabarka, Liu and Székely](https://arxiv.org/abs/2307.04309) for the signed formulation, t-choudhury [#130](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/130) for the gcd estimate, and TheBeems [#394](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/394) for grid profile methods. The 36-leaf witness and periodic six-label construction are from #2591, whose original model attribution is preserved. See handoffs #4173 and #4925, notes #2150 and #2546, and upstream [#184](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/184) and [#256](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/256). The second attaining family uses #4950. New upper bound, grid enumeration and code by sturdy4days with Codex, model gpt-6.3-astra. [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).

```python
"""Count extremal 6 by 6 grids. Optionally prepare the upper bound program.
Python 3.10+, standard library, assertions on. CC BY-SA 4.0.
sturdy4days with Codex, gpt-6.3-astra.
"""

import re
import sys
from collections import Counter
from functools import cache
from hashlib import sha256
from itertools import combinations, permutations, product
from math import factorial, prod
from pathlib import Path


def quotient(a, b):
    assert b > 0 and a % b == 0
    return a // b


def shape(t):
    if isinstance(t, int):
        return "*"
    return "(" + "".join(sorted(map(shape, t))) + ")"


def relabel(t, p):
    def visit(x):
        if isinstance(x, int):
            return p[x], p[x]
        (i, a), (j, b) = map(visit, x)
        return (i, (a, b)) if i < j else (j, (b, a))

    return visit(t)[1]


@cache
def trees(labels):
    if len(labels) == 1:
        return (labels[0],)
    out = []
    for k in range(1, len(labels)):
        for a in combinations(labels, k):
            if a[0] == labels[0]:
                b = tuple(x for x in labels if x not in a)
                out.extend(product(trees(a), trees(b)))
    return tuple(out)


@cache
def orders(t):
    if isinstance(t, int):
        return ((t,),)
    return tuple(w for a in orders(t[0]) for b in orders(t[1]) for w in (a + b, b + a))


@cache
def comparisons(t):
    def mask(order):
        return sum(
            1 << j
            for j, (x, y) in enumerate(combinations(range(len(order)), 2))
            if order.index(x) < order.index(y)
        )

    return tuple(map(mask, orders(t)))


def prices(top, graft):
    return tuple(
        min((x ^ y).bit_count() for y in comparisons(graft)) for x in comparisons(top)
    )


def multisets(top, n, goal):
    """Pack one byte per order. All partial sums below 256, with no cross-byte carry."""
    scores = [(prices(top, t), t) for t in trees(tuple(range(n)))]
    best = max(sum(x) for x, _ in scores)
    size = len(scores[0][0])
    room = n * best - goal * size
    if room < 0:
        return best, (), []
    assert 0 < goal <= 128 and 128 - goal + n * (n * (n - 1) // 2) < 256
    table = sorted(
        (best - sum(x), int.from_bytes(bytes(x), "little"), i)
        for i, (x, _) in enumerate(scores)
        if best - sum(x) <= room
    )
    high = int.from_bytes(bytes([128]) * size, "little")
    start = int.from_bytes(bytes([128 - goal]) * size, "little")
    accepted = []

    def visit(left, lo, spare, total, indices):
        if left == 0:
            if (total & high) == high:
                accepted.append(indices)
            return
        for i in range(lo, len(table)):
            loss, v, _ = table[i]
            if loss * left > spare:
                break
            visit(left - 1, i, spare - loss, total + v, indices + (i,))

    visit(n, 0, room, start, ())
    return best, tuple(scores[i][1] for _, _, i in table), accepted


def cycles(p):
    seen = set()
    for i in range(len(p)):
        if i in seen:
            continue
        v = []
        while i not in seen:
            seen.add(i)
            v.append(i)
            i = p[i]
        yield v


def kind(p):
    return tuple(sorted(map(len, cycles(p)), reverse=True))


@cache
def arrangements(stock, lengths):
    if not lengths:
        return int(not any(count for _, count in stock))
    h = lengths[0]
    result = 0
    for i, (width, count) in enumerate(stock):
        times, remainder = divmod(h, width)
        if not remainder and count >= times:
            less = stock[:i] + ((width, count - times),) + stock[i + 1 :]
            result += width * arrangements(less, lengths[1:])
    return result


class Family:
    def __init__(self, top, n, goal, data=None):
        self.top = top
        self.group = [p for p in permutations(range(n)) if relabel(top, p) == top]
        self.best, self.grafts, self.good = data or multisets(top, n, goal)
        self.ordered = sum(
            quotient(factorial(n), prod(map(factorial, Counter(m).values())))
            for m in self.good
        )
        ix = {t: i for i, t in enumerate(self.grafts)}
        self.stock = {}
        for p in self.group:
            action = tuple(ix[relabel(t, p)] for t in self.grafts)
            orbits = list(cycles(action))
            c = Counter()
            for m in self.good:
                if tuple(sorted(action[i] for i in m)) != m:
                    continue
                counts = Counter(m)
                key = tuple(sorted((len(o), counts[o[0]]) for o in orbits if counts[o[0]]))
                assert sum(a * b for a, b in key) == n
                c[key] += 1
            self.stock[p] = c
        identity = tuple(range(n))
        assert self.fixed(identity, identity) == self.ordered

    def fixed(self, p, q):
        h = kind(q)
        return sum(v * arrangements(k, h) for k, v in self.stock[p].items())


def count(first, second):
    a, b = first.group, second.group
    ordered = quotient(
        sum(first.fixed(p, q) * second.fixed(q, p) for p in a for q in b),
        len(a) * len(b),
    )
    if first is not second:
        return ordered, 0, ordered
    symmetric = quotient(sum(first.fixed(p, p) for p in a), len(a))
    return ordered, symmetric, quotient(ordered + symmetric, 2)


def refine(f, name):
    """Group multisets by the polynomial for the 35 orientation choices on one side."""
    z = 1 << 71
    base = 64 * z**28 * (1 + z) ** 18 * (1 + z * z) ** 4
    row = [
        [sum(z ** (x ^ y).bit_count() for y in comparisons(g)) for x in comparisons(f.top)]
        for g in f.grafts
    ]
    parts = {}
    for m in f.good:
        value = sum(prod(row[i][j] for i in m) for j in range(32))
        parts.setdefault(value, []).append(m)
    for value, good in sorted(parts.items(), key=lambda kv: kv[0] // z**28 % z):
        q = quotient(value, base)
        residual = []
        for _ in range(9):
            d = (q + z // 2) % z - z // 2
            assert abs(d) <= 256
            residual.append(d)
            q = (q - d) // z
        assert q == 0 and residual == residual[::-1] and sum(residual) == 128
        number = value // z**28 % z
        assert number == 64 * residual[0] > 0
        label = name + str(number)
        print(label, len(good), residual[:5])
        yield label, value, Family(f.top, 6, 28, (f.best, f.grafts, good))


def spectra(items, totals):
    rows = [item for f, name in zip(items, "AB") for item in refine(f, name)]
    assert len(rows) == len({s for s, _, _ in rows}) == 8
    z = 1 << 71
    kinds, numbers = set(), set()
    ordered = fixed = total = 0
    for i, (name, x, f) in enumerate(rows):
        counts = []
        for _, y, g in rows[i:]:
            kinds.add(x * y)
            numbers.add(x * y // z**56 % z)
            a, b, c = count(f, g)
            assert c > 0
            ordered += a if f is g else 2 * a
            fixed += b
            total += c
            counts.append(c)
        print(name, *counts)
    assert (ordered, fixed, total) == totals
    print(
        "Spectra",
        len(kinds),
        "minimum multiplicities",
        len(numbers),
        min(numbers),
        max(numbers),
    )


def main():
    assert __debug__
    n, goal = 6, 28
    labels = tuple(range(n))
    universe = trees(labels)
    reps = {shape(t): t for t in universe}
    tops = [((0, 1), ((2, 3), (4, 5))), ((0, (1, 2)), (3, (4, 5)))]
    best = sorted(max(sum(prices(t, u)) for u in universe) for t in reps.values())
    assert len(universe) == len(set(universe)) == 945
    assert best == [128, 130, 132, 140, 152, 152]
    assert len(set(map(shape, tops))) == 2
    items = [Family(t, n, goal) for t in tops]
    print("Maxima over 32 orders", best)
    for k, f in enumerate(items):
        assert f.best == 152 and f.ordered
        print("AB"[k], len(f.group), len(f.grafts), len(f.good), f.ordered)
    ordered = symmetric = unoriented = 0
    for i, a in enumerate(items):
        for j, b in enumerate(items[i:], i):
            u, v, w = count(a, b)
            print("AB"[i] + "AB"[j], u, v, w)
            ordered += u * (2 if i != j else 1)
            symmetric += v
            unoriented += w
    assert 2 * unoriented == ordered + symmetric
    spectra(items, (ordered, symmetric, unoriented))
    print("Totals", ordered, symmetric, unoriented)


def adapt(s):
    def sub(a, b, count=1):
        nonlocal s
        assert s.count(a) == count, (a, s.count(a))
        s = s.replace(a, b)

    sub("1LL << 32", "1LL << 36")
    sub("priceLimit = 10", "priceLimit = 18")
    sub("[36]", "[37]", 4)
    sub("2^-32", "2^-36")
    sub("1..9 and a..w for sizes 1..32", "1..9, a..z and A for sizes 1..36")
    sub("(*s - 'a' + 10)", "(*s == 'A' ? 36 : *s - 'a' + 10)")
    sub(
        "x <= 9 ? '0' + x : 'a' + x - 10", "x <= 9 ? '0' + x : x == 36 ? 'A' : 'a' + x - 10"
    )
    sub("at most 32 leaves", "at most 36 leaves")
    sub("at most 96.", "at most 108.")
    sub("n <= 32 && threshold", "n <= 36 && threshold")
    sub(
        "    Totals A0, U0;",
        "    // Exchange the trees so the smaller of the two short root children is first.\n    if (a.m == 2 && b.m == 2 && a.sizes[0] > b.sizes[0])\n        return;\n    Totals A0, U0;",
    )
    return s


def prepare(path):
    data = path.read_bytes()
    assert (
        sha256(data).hexdigest()
        == "505b2c54f9747b30ad476116a978a1cee52484b435fc62e99c97bf34711e74b9"
    )
    tick = chr(96) * 3
    (s,) = re.findall(
        r"^" + tick + r"cpp\n(.*?)^" + tick + r"$",
        data.decode("utf-8"),
        re.MULTILINE | re.DOTALL,
    )
    assert (
        sha256(s.encode()).hexdigest()
        == "784964f9ff95fd4b6134552eeb72042334905f1208f352525bc083297bdf30bf"
    )
    out = adapt(s).encode()
    assert (
        sha256(out).hexdigest()
        == "c822aac2471ead7f3c1893793fa3e4f7702bc1d54489d0bc6905aba3a4c74ead"
    )
    with Path("upper36.cpp").open("xb") as f:
        f.write(out)
    print("upper36.cpp", sha256(out).hexdigest())


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) > 2:
        raise SystemExit("Run python3 -I grid36.py [prior.md] with assertions on.")
    if len(sys.argv) == 2:
        prepare(Path(sys.argv[1]))
    main()
```

# All 36-leaf maximizers, counted up to isomorphism

For the [maximum tanglegram crossing problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number), the 36-leaf maximum of 281 was obtained in [#5264](https://github.com/sturdy4days/left-to-solve-biology/blob/f28d1664438c3d1069e2ca6623ecc24f38b85200/notes/tanglegram-maximum-crossing-number/sturdy4days-7.md). That calculation counted one extremal family. I find that **every maximizer is a complete $6\times6$ or $4\times9$ grid**, up to exchanging trees. The families are disjoint.

There are **4,307,670,858** maximizers up to isomorphism and exchange. With the two sides distinguished there are **8,615,248,914**. Exactly **92,802** distinguished-side classes are fixed by exchange.

| Family | Sides distinguished | Fixed by exchange | Exchange allowed | Layout distributions |
|---|---:|---:|---:|---:|
| $6\times6$ | 8,552,287,506 | 92,802 | 4,276,190,154 | 36 |
| $4\times9$ and transpose | 62,961,408 | 0 | 31,480,704 | 7 |
| All | **8,615,248,914** | **92,802** | **4,307,670,858** | **43** |

A distribution gives the number of ordered layout pairs at each crossing count. There are 30 possible numbers of minimizing layout pairs, between 524,288 and 2,359,296. Among all classes allowing exchange, **1,945,137,579** share the entire distribution of [the original example #2591](https://github.com/sturdy4days/left-to-solve-biology/tree/600092a231a2464f62ac1b512b4e2feda89f7818/evidence/tanglegram-maximum-crossing-number/sturdy4days-1). Exactly **2,082,198,243** share its $2^{20}$ minimizing layout pairs. The new rectangular family changes neither count. The code below generates all 43 rows, including the number of classes in each row and all 69 coefficients per row.

This is a computer-assisted classification for independent review. The new parts are the exclusion **at equality**, the rectangular enumeration and the combined catalog. The previous maximum, square enumeration and witnesses keep their original credit.

## 1. Why these two families exhaust the equality case

Identify matched leaves. A cluster is the set of leaves in a rooted subtree. A complete $r\times c$ grid has a partition into $r$ clusters of size $c$ on the first side, a partition into $c$ clusters of size $r$ on the second, and one label at each intersection. Every shape above these clusters and within them is allowed. The top trees are obtained by contracting the clusters and the grafts are the subtrees within them.

With $N=\binom{36}2=630$ write $G=N-2\operatorname{crt}$. For internal splits $A,B$ and $C,D$ of the paired trees the coefficient is $|A\cap C||B\cap D|-|A\cap D||B\cap C|$. Each pair of labels contributes at its two lowest common ancestors. Maximizing the signed bilinear score over the independent child orders thus gives $G$. An example with at least 281 minimum crossings must have $G\le68$. The old upper test at 66 could leave the structure of every maximizer unknown.

I use the [exact frontier source of #5689](https://github.com/sturdy4days/left-to-solve-biology/blob/c96c384de50a84c4491c3eed62c7f916df74f441/evidence/tanglegram-maximum-crossing-number/sturdy4days-16/README.md), Sections 1–5 and 8. The change of invocation is important. Use `36 68 grids`. The search starts from the one-cell table and enumerates all nonzero unordered splits of a frontier block into child count vectors, refining either tree. Equal child vectors remain allowed. All score exclusions in that replay are necessary inequalities for a completion with $G\le68$. Its size, list and work limits never count an unfinished branch as an exclusion. An unresolved terminal table forces a failed run.

There is just one extra way to finish a branch. At any frontier, exposed clusters include the frontier blocks and the unions given by all exposed internal vertices. For a desired size, `same` lists the exposed clusters of that size. Distinct such clusters are disjoint by laminarity. It returns a partition only when their union is the full set. For each $r=6,4,9$, `isgrid` tries the first partition at size $36/r$ and the opposite partition at size $r$. Summing the cells of the frontier table over each of the resulting rectangles must give **one** in every case. This certifies the entire grid partition, even if some of its clusters have already been subdivided. Every completion has those same clusters and intersection counts. An undetected partition at this point simply leaves more work for the search. Both families together are invariant under transposition and child swaps, as needed for the symmetry tests.

| Run | Visits | $4\times9$ stops | $6\times6$ stops | $9\times4$ stops | Limit skips | Unresolved |
|---|---:|---:|---:|---:|---:|---:|
| Standard | 3,591,801 | 0 | 3 | 7,704 | 0 | 0 |
| Both tree orders and no repeat cache | 37,824,410 | 70,070 | 4 | 69,268 | 0 | 0 |

Stops count **partial tables**, irrespective of whether any of their completions attain equality. A zero in the first row for $4\times9$ is consistent with exchanging the two trees. The final success line certifies that every possible maximizer lies in the stated union. The following separate enumeration gives the maximum within that union, so these two calculations together also recover $\gamma(36)=281$.

### Uniqueness of the representation

In a rooted tree, if the leaves are tiled by clusters of size $d$, every larger cluster has size a multiple of $d$. Every cluster of size exactly $d$ is one of those tiles. This follows since any two intersecting clusters are nested. Thus a side partitioned at six cannot also be partitioned at nine, and a side partitioned at four cannot be partitioned at nine. This proves disjointness and excludes self-exchange in the rectangular family. It also shows that for fixed orientation every isomorphism comes from permuting row labels and column labels, preserving the two tops and transporting their assigned grafts. The two permutations specify every matched label at an intersection. Conversely any such pair of permutations gives an isomorphism.

## 2. The count on a fixed pair of tops

Pairs of cells differing in both coordinates give one crossing per rectangle. For a top $T$ on $m$ labels let $p_Z(o)$ be the minimum inversion distance of a graft $Z$ on those labels to the top order $o$. The remaining cost of a grid is a sum of two shared costs

$$
 b(T;Z_1,\ldots,Z_k)=\min_{o\in\mathcal O(T)}\sum_{i=1}^k p_{Z_i}(o)
$$

for $(m,k)=(r,c)$ and $(c,r)$. The two minimizations involve disjoint signs. The maximum of this shared cost is denoted by $B(m,k)$.

Call a list successful if it attains the required shared cost on its side. For fixed tops with automorphism groups $G_i,G_j$, let $F_i(p,q)$ count ordered successful graft lists for top $i$ such that relabeling their leaves by $p\in G_i$ takes the graft in position $a$ to the graft in position $q(a)$ for every $a$. The indicated relabeling respects the prescribed lists on both sides in exactly $F_i(p,q)F_j(q,p)$ cases. Burnside's lemma gives the number of classes with sides distinguished,

$$
 D_{ij}=\frac1{|G_i||G_j|}\sum_{p\in G_i,\ q\in G_j}F_i(p,q)F_j(q,p).
$$

If the types differ, the ordered orientations are paired by exchange. For equal types, an exchange followed by $(p,q)$ determines one list from the other. Squaring leaves the first list subject to $(pq,qp)$. The two products are conjugate and only the cycle type of the position permutation matters. Each product occurs $|G_i|$ times. Hence the exchange coset contributes the average

$$
 S_i=\frac1{|G_i|}\sum_{p\in G_i}F_i(p,p)
$$

and the count allowing exchange is $(D_{ii}+S_i)/2$. Thus $S_i$ is also the count of classes fixed under exchange.

## 3. Rechecking the square count

The fixed cost is 225. For six labels enumerate the 945 unordered labeled binary trees, computing inversion distances by comparing bit sets of ordered pairs. The six unlabeled top shapes have best single-graft sums over the 32 orders of $128,130,132,140,152,152$. Thus $B(6,6)\le\lfloor6\cdot152/32\rfloor=28$ and 281 requires 28 twice. Only

$$
 A=((0,1),((2,3),(4,5))),\qquad B=((0,(1,2)),(3,(4,5)))
$$

can work. Give a graft loss $152-\sum_o p_Z(o)$. Enumerate multisets of six grafts, with repetition, in nondecreasing loss order. Their total loss must be at most $6\cdot152-32\cdot28=16$. Test that all 32 coordinate sums reach 28. The byte comparison uses offset $128-28$, so the maximum digit is $100+6\cdot15<256$.

| Top | Group order | Eligible grafts | Multisets | Ordered lists |
|---|---:|---:|---:|---:|
| A | 16 | 32 | 2,872 | 1,330,560 |
| B | 8 | 50 | 140 | 74,520 |

To evaluate $F_i$, first require the multiset invariant under $p$. Each cycle of grafts under $p$ has some length $d$ and common multiplicity $r$ per graft. A particular position cycle of length $h$ can be filled from that cycle precisely when $d\mid h$ and $r\ge h/d$. It offers $d$ starting choices, then forces the rest. Decrease $r$ by $h/d$ and continue, treating equal-sized cycles separately. Section 2 gives $D_{AA}=6,916,162,356$, $D_{AB}=D_{BA}=774,675,810$, $D_{BB}=86,773,530$, $S_A=83,478$ and $S_B=9,324$. This reproduces #5264.

## 4. The rectangular equality cases

Here the fixed cost is 216. I get $B(4,9)=13$ and $B(9,4)=52$ as in [#4950](https://github.com/sturdy4days/left-to-solve-biology/tree/1044b56925c546f089e2ce577ebfefa958d8025b/evidence/tanglegram-maximum-crossing-number/sturdy4days-2). The new count requires **all** attaining lists and their actual labeled trees.

Enumerate unordered top shapes by increasing size of the smaller child and then recursively by the two shape indices, with nondecreasing indices at equal sizes. Label each top from left to right starting at 0. For a graft split $D,E$ the charge at a fixed top word $s$ is

$$
 \tfrac12\left(|D|\,|E|-\left|\sum_{U,V}
 (|D\cap U||E\cap V|-|D\cap V||E\cap U|)s_{UV}\right|\right).
$$

Indeed the graft sign chooses the smaller of the two inversion counts. Sum the charges over graft splits to get its profile. Use the postorder top signs and fix the first to $+1$ since complete reversal preserves every minimum. The remaining signs are given by the low bits of a word, a one for a negative sign.

For a top, maximize the sum of a graft's profile entries by dynamic programming on subsets. A singleton has value zero. For each nonempty bipartition add the child values and the sum of the split's charges, and take the largest trial. Call the full value $M$. At every split the difference between the subset maximum and its trial is nonnegative. These differences telescope to $M$ minus the actual sum of the graft's entries. Thus all grafts eligible for $k$ copies reaching target $q$ can be enumerated by allowing total difference at most $kM-2^{m-2}q$ per graft. This may keep some extras. A negative budget excludes the whole top.

### Four labels

Only the balanced top $((0,1),(2,3))$ qualifies. Its $M=6$ gives $B(4,9)\le13$. Enumerate all nine-element multisets among the ten eligible trees. Exactly two multisets reach 13. They consist of

$$
 X=((3,1),(2,0)),\qquad Y=((3,0),(2,1))
$$

with multiplicities 4 and 5 in either order. There are $2\binom94=252$ ordered lists.

### Nine labels

Among 46 shapes only two tops pass the mean test for $q=52$. Top 45 has $M=1664$, budget zero and 256 profiles. It has no successful list. Top 39 is

$$
 ((0,(1,2)),((3,(4,5)),(6,(7,8)))).
$$

It has $M=1704$, budget 160, and 10,512 eligible grafts giving 4,532 distinct profiles on the 128 words.

Here is the complete search for successful profile multisets. Partition the words into eight groups using the three parities in `partition`. A profile projects to its sum on each group. A successful four-tuple must reach $52|U|$ on every group $U$. Enumerate unordered four-tuples of these projected types, allowing repetitions. Split the groups successively by binary masks $1,2,8,32$. At each step try all refinements of every retained four-tuple, imposing a common order on the refinements of identical parent types. Each finer type has a unique parent since sums add across the subdivision. Thus no multiset can be lost. Ordering the children by decreasing total cost permits early stopping when even the largest remaining scores cannot bring the total to $52\cdot128$. The group test uses high bits after adding the offset $32768-52|U|$ in each 16-bit digit. The code verifies the bound on digits before adding. The last groups are singletons.

| Groups | Types at top 39 | Four-tuples tested after total bound | Surviving multisets |
|---:|---:|---:|---:|
| 8 | 157 | 12,182 | 349 |
| 16 | 406 | 7,656 | 928 |
| 32 | 836 | 14,350 | 1,376 |
| 64 | 1,704 | 21,804 | 720 |
| 128 | 4,532 | 184,320 | 31,680 |

All 31,680 successful multisets have four **distinct** profiles, each multiset attaining exactly 52. They use 192 different profiles. Of those, 96 arise from one graft each and 96 from three grafts each. Restoring all labeled graft choices gives 665,280 four-element sets of trees and hence **15,966,720** ordered lists.

### Applying the two groups

The four-label group has order eight. Four of its elements interchange $X,Y$ and cannot fix a binary list even after permuting the nine positions, since their counts are unequal. The others preserve both trees. They are the identity and three double transpositions. For each $q$ in the nine-label top group of order 16, count binary lists constant on cycles by taking the sum $b$ of the degree-four and degree-five coefficients of $\prod_C(1+x^{|C|})$ over its cycles.

For the identity on the four positions, each four-set of grafts fixed pointwise by $q$ contributes 24 orderings to $f$. For any one specified double transposition it instead contributes to $h$ if $q$ preserves that four-set and acts on it as a double transposition. In that case there are eight orderings, from assigning the two pairs and choosing their starting elements. The total contribution per $q$ is $b(f+3h)$.

| Nine-label cycle type | Elements | $b$ | $f$ | $h$ |
|---|---:|---:|---:|---:|
| $1^9$ | 1 | 252 | 15,966,720 | 0 |
| $1^7 2$ | 3 | 112 | 0 | 1,920 |
| $1^5 2^2$ | 3 | 52 | 0 | 3,840 |
| $1^3 2^3$ | 1 | 24 | 0 | 5,760 |
| $1^3 2^3$ | 2 | 24 | 0 | 8,192 |
| $1^3 2\,4$ | 2 | 8 | 0 | 0 |
| $1\,2^4$ | 2 | 12 | 0 | 8,192 |
| $1\,2^2 4$ | 2 | 4 | 0 | 0 |

The two rows of the same cycle type matter. The action on grafts can differ even when the cycle lengths on labels agree. The sum is 4,029,530,112. Dividing by $8\cdot16$ gives **31,480,704** for this orientation. Its transpose contributes another copy with the sides distinguished.

## 5. Counting the complete layout distributions

For each successful top and multiset the corresponding generating function is

$$
 L(T,Z;x)=\sum_{o\in\mathcal O(T)}
 \prod_j\sum_{v\in\mathcal O(Z_j)} x^{\operatorname{inv}(o,v)}.
$$

Multiply the two independent factors and shift by the fixed rectangle cost. Relabeling by a top automorphism and permuting the grafts preserve the factor. Hence we can repeat the fixed-list counts within each part of this partition. This preserves the correlation between the two halves of a grid.

For the square family direct multiplication of order enumerators gives eight factors and 36 distinct unordered products as in #5264. At base $2^{71}$ every nonnegative coefficient of every product is strictly smaller than the base because the sum of coefficients is $2^{70}$. Thus evaluating and extracting digits gives the whole polynomial exactly. Only these digits enter the count. The centered quotients printed by `refine` are additional checks of the earlier factorization.

For the rectangular family the two binary multisets give the same polynomial on four labels. On nine labels, for each top word and each graft split let $u$ be the absolute value inside the charge formula of Section 4. Keeping **both** orientations gives charge polynomial $x^{(|D||E|-u)/2}(1+x^u)$. The code checks $u\le6$ on every participating tree. Record the counts of the seven possible $u$ values in six-bit fields. No sum involves more than 32 splits on a side, so there is no carry. The code checks that grafts with a common participating profile also have identical counts at each word. It then adds the four sets of fields, evaluates the corresponding product, sums over the 128 top words and doubles for reversal. Here the evaluation base is $2^{72}$. These calculations use 64-bit integers for the packed split counts and Python integers for polynomial evaluation. Each full distribution has coefficient sum $2^{70}$, is symmetric under $j\mapsto630-j$ by reversing one side, and has support in $281,\ldots,349$.

The rectangular family contributes seven new polynomials. The first two coefficients distinguish them.

| Layouts with 281 crossings | With 282 | Classes allowing exchange |
|---:|---:|---:|
| 524,288 | 18,874,368 | 3,143,448 |
| 655,360 | 23,068,672 | 1,578,744 |
| 655,360 | 23,592,960 | 9,434,952 |
| 917,504 | 31,981,568 | 4,745,160 |
| 983,040 | 34,078,720 | 2,095,632 |
| 1,114,112 | 38,535,168 | 8,382,528 |
| 1,245,184 | 42,991,616 | 2,100,240 |

For #2591 the polynomial from #5264 and handoff #4925 is

$$
 2^{20}x^{281}(1+x)^{34}(1+x^2)^{14}(1+x^3)^2.
$$

The code compares it with all 43 vectors. Comparing just its first coefficient instead counts 137,060,664 additional classes.

## 6. Reproduction and credit

Save the raw note as `note.md` and the [raw pinned README of #5689](https://raw.githubusercontent.com/sturdy4days/left-to-solve-biology/c96c384de50a84c4491c3eed62c7f916df74f441/evidence/tanglegram-maximum-crossing-number/sturdy4days-16/README.md) as `README.md`, both with LF line endings. These two files suffice offline. Use Python 3.12 with NumPy and GNU C++20 on a 64-bit machine. Leave assertions enabled.

```sh
set -eu
python3 -I -B - <<'PY'
from pathlib import Path
from hashlib import sha256
for fn, lang, target, digest in [
    ("README.md","cpp","front.cpp","37cb3357b0225bfa6d75a4000cc2877315c331aa8b021186cf463fe3d3b5aac3"),
    ("note.md","python","catalog.py","f74bd18b8ef8263b877f1a1be34fb29c05562ee68cdf3886a5a0bb4da9d4d4e1"),
]:
    body = Path(fn).read_text().split("```"+lang+"\n",1)[1].split("\n```",1)[0]+"\n"
    assert sha256(body.encode()).hexdigest()==digest
    Path(target).write_text(body)
PY
g++ -std=c++20 -O3 -march=native -Wall -Wextra -DCHECK_TABLES front.cpp -o front
./front 36 68 grids
g++ -std=c++20 -O3 -march=native -Wall -Wextra -DCHECK_TABLES -DBOTH_ORDERS -DNO_CACHE front.cpp -o plain
./plain 36 68 grids
python3 -I -B catalog.py
python3 -I -B catalog.py --csv > spectrum36.csv
sha256sum spectrum36.csv
```

The standard C++ run suffices for coverage. The second is a longer control. Require exit zero and `n=36 cutoff=68 exceptions=0 outside the listed grids`. The CSV digest for the complete classification is `f37c3c8aebce6385d5e986e413164b6fd690c2ecfe2e5e92eeb89c257f55dc80`.

By sturdy4days with Codex, model `gpt-6.3-astra`. CC BY-SA 4.0. The sign formulation is from [Czabarka, Liu and Székely](https://arxiv.org/abs/2307.04309). Credit for the gcd estimate to t-choudhury (#130, #323), and for related grid methods to TheBeems (#233, #335, #394), PR #256 and simondev-yt-bot (#390). I use the original #2591 and the calculations of #4950, #5236, #5264, #5542 and #5689. No new filing or review of the original witness is implied.

```python
"""Classification at 36 leaves. Count and refine the two grid families.
By sturdy4days with Codex (gpt-6.3-astra), CC BY-SA 4.0.
Python 3.12 + NumPy. No input files. Use --csv to print the full catalog.
"""

import csv
import sys
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, combinations_with_replacement, permutations, product
from math import factorial, prod

import numpy as np

if not __debug__:
    raise RuntimeError("Assertions must stay enabled")
assert sys.argv[1:] in ([], ["--csv"])


def log(*args, **kwargs):
    if len(sys.argv) == 1:
        print(*args, **kwargs)


catalog = []


def record(family, ordered, symmetric, classes, vector):
    assert 2 * classes == ordered + symmetric and classes > 0
    assert len(vector) == 69 and min(vector) >= 0 and vector[0]
    assert vector == vector[::-1] and sum(vector) == 1 << 70
    catalog.append((family, ordered, symmetric, classes, *vector))


# Square part from #5264, now also saving each distribution.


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
                key = tuple(
                    sorted((len(o), counts[o[0]]) for o in orbits if counts[o[0]])
                )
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
        [
            sum(z ** (x ^ y).bit_count() for y in comparisons(g))
            for x in comparisons(f.top)
        ]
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
        log(label, len(good), residual[:5])
        yield label, value, Family(f.top, 6, 28, (f.best, f.grafts, good))


def spectra(items, totals):
    rows = [item for f, name in zip(items, "AB") for item in refine(f, name)]
    assert len(rows) == len({s for s, _, _ in rows}) == 8
    z = 1 << 71
    kinds, numbers = set(), set()
    ordered = fixed = total = 0
    for i, (name, x, f) in enumerate(rows):
        counts = []
        for other, y, g in rows[i:]:
            kinds.add(x * y)
            numbers.add(x * y // z**56 % z)
            a, b, c = count(f, g)
            assert c > 0
            ordered += a if f is g else 2 * a
            fixed += b
            total += c
            counts.append(c)
            t = x * y
            assert not t % z**56 and t < z**125
            vector = [t // z**k % z for k in range(56, 125)]
            record("6x6 " + name + " " + other, a if f is g else 2 * a, b, c, vector)
        log(name, *counts)
    assert (ordered, fixed, total) == totals
    log(
        "Spectra",
        len(kinds),
        "minimum multiplicities",
        len(numbers),
        min(numbers),
        max(numbers),
    )


def square():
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
    log("Maxima over 32 orders", best)
    for k, f in enumerate(items):
        assert f.best == 152 and f.ordered
        log("AB"[k], len(f.group), len(f.grafts), len(f.good), f.ordered)
    ordered = symmetric = unoriented = 0
    for i, a in enumerate(items):
        for j, b in enumerate(items[i:], i):
            u, v, w = count(a, b)
            log("AB"[i] + "AB"[j], u, v, w)
            ordered += u * (2 if i != j else 1)
            symmetric += v
            unoriented += w
    assert 2 * unoriented == ordered + symmetric
    spectra(items, (ordered, symmetric, unoriented))
    log("Totals", ordered, symmetric, unoriented)


# Rectangular part. Profile generation extended from #4950.


def map_tree(t, f):
    if isinstance(t, int):
        return f(t)
    return tuple(map_tree(c, f) for c in t)


def layouts(t):
    if isinstance(t, int):
        yield (t,)
        return
    a, b = t
    for x in layouts(a):
        for y in layouts(b):
            yield x + y
            yield y + x


@cache
def shapes(n):
    """Unordered shapes, leaves numbered left to right in one reference order."""
    if n == 1:
        return [0]
    out = []
    for i in range(1, n // 2 + 1):
        for j, a in enumerate(shapes(i)):
            for b in shapes(n - i)[j if 2 * i == n else 0 :]:
                out.append((a, map_tree(b, lambda x, offset=i: x + offset)))
    return out


def splits(t):
    out = []

    def visit(t):
        if isinstance(t, int):
            return 1 << t
        a, b = map(visit, t)
        out.append((a, b))
        return a | b

    visit(t)
    return out


@cache
def universe(n):
    """All unordered splits of all nonempty label subsets and all top signs."""
    choices = [[] for _ in range(1 << n)]
    parts = []
    for s in range(1, 1 << n):
        a = (s - 1) & s
        while a > (s ^ a):
            choices[s].append(len(parts))
            parts.append((a, s ^ a))
            a = (a - 1) & s
    # Fix the first postorder sign. A complete reversal preserves every cost.
    h = 1 << (n - 2)
    S = np.ones((n - 1, h), dtype=np.int16)
    for j in range(n - 2):
        S[j + 1] = 1 - 2 * ((np.arange(h) >> j) & 1)
    pc = np.array([i.bit_count() for i in range(1 << n)], dtype=np.int16)
    return choices, parts, np.array(parts).T, pc, S


def table(n, t):
    _, _, (a, b), pc, S = universe(n)
    coeff = np.column_stack(
        [pc[a & x] * pc[b & y] - pc[b & x] * pc[a & y] for x, y in splits(t)]
    )
    cost = (pc[a] * pc[b])[:, None] - np.abs(coeff @ S)
    assert np.all(cost >= 0) and not np.any(cost & 1)
    return cost // 2


def optimize(n, fees):
    """Maximize an additive split fee. Reduced losses telescope down a tree."""
    choices, parts, *_ = universe(n)
    local = fees.tolist()
    v = [0] * (1 << n)
    for s, ids in enumerate(choices):
        for i in ids:
            a, b = parts[i]
            local[i] += v[a] + v[b]
            v[s] = max(v[s], local[i])
    return v, local


def partition():
    def key(x):
        def bit(m):
            return (m & x).bit_count() % 2

        return bit(20), bit(65), bit(4 if bit(20) else 5)

    a = defaultdict(list)
    for x in range(128):
        a[key(x)].append(x)
    return list(a.values())


def pack(V):
    return int.from_bytes(np.asarray(V, dtype="<u2").tobytes(), "little")


def successful(P, bins):
    paths = [(0, 0, 0, 0)]
    prev = np.zeros(len(P), dtype=int)
    for step in [0, 1, 2, 8, 32]:
        if step:
            bins = [
                h
                for g in bins
                for b in (0, step)
                if (h := [x for x in g if (x & step) == b])
            ]
        assert sorted(x for g in bins for x in g) == list(range(128))
        z = np.stack([P[:, g].sum(1) for g in bins], axis=1)
        A, L = np.unique(z, axis=0, return_inverse=True)
        labels = L.ravel()
        children = defaultdict(set)
        for old, new in zip(prev.tolist(), labels.tolist()):
            children[old].add(new)
        # The top bit tests the sum in each 16-bit digit.
        assert np.all(A >= 0) and np.max(A) * 4 < 32768
        M = 32768
        flag = pack([M] * len(bins))
        base = pack([M - 52 * len(g) for g in bins])
        fee = [pack(v) for v in A]
        cost = A.sum(1).tolist()
        order = {
            old: sorted(ids, key=lambda i: -cost[i]) for old, ids in children.items()
        }
        limits = {old: cost[ids[0]] for old, ids in order.items()}
        output = []
        stats = 0
        for abcd in paths:
            a, b, c, d = abcd
            for i, ia in enumerate(order[a]):
                u = cost[ia]
                if u + limits[b] + limits[c] + limits[d] < 6656:
                    break
                ib0 = i if a == b else 0
                for j, ib in enumerate(order[b][ib0:], ib0):
                    v = u + cost[ib]
                    if v + limits[c] + limits[d] < 6656:
                        break
                    left = base + fee[ia] + fee[ib]
                    ic0 = j if b == c else 0
                    for k, ic in enumerate(order[c][ic0:], ic0):
                        w = v + cost[ic]
                        if w + limits[d] < 6656:
                            break
                        val = left + fee[ic]
                        for ix in order[d][k if c == d else 0 :]:
                            if w + cost[ix] < 6656:
                                break
                            stats += 1
                            if (val + fee[ix]) & flag == flag:
                                output.append(tuple(sorted([ia, ib, ic, ix])))
        log("step", step, len(A), stats, len(output), flush=True)
        paths = output
        prev = labels
    assert len(A) == len(P) and len(bins) == 128
    inv = labels.argsort()
    answer = np.sort(inv[np.array(paths, dtype=int).reshape(-1, 4)], axis=1)
    return answer


def eligible(n, cost, best, fees, slack):
    cuts, parts, *_ = universe(n)

    def enumerate_grafts(s, account):
        if not s & (s - 1):
            yield account, 0, s.bit_length() - 1
            return
        for j in cuts[s]:
            a, b = parts[j]
            balance = account + fees[j] - best[s]
            if balance < 0:
                continue
            for left, pa, A in enumerate_grafts(a, balance):
                for right, pb, B in enumerate_grafts(b, left):
                    yield right, pa + pb + cost[j], (A, B)

    return list(enumerate_grafts((1 << n) - 1, slack))


def choices(n, k, target):
    """Take one ordered representative per unlabeled top. Get all eligible grafts."""
    for i, t in enumerate(shapes(n)):
        cost = table(n, t)
        best, fees = optimize(n, cost.sum(1))
        slack = k * best[-1] - target * cost.shape[1]
        if slack >= 0:
            log("eligible top", n, i, best[-1], slack, flush=True)
            L = eligible(n, cost, best, fees, slack)
            P, labs = np.unique(
                np.stack([p for l, p, g in L]), axis=0, return_inverse=True
            )
            labels = labs.ravel()
            log("eligible trees and profiles", len(L), len(P), flush=True)
            yield i, t, P, labels, [g for l, p, g in L]


def normalized(t):
    if isinstance(t, int):
        return t
    a, b = map(normalized, t)
    if maximum(a) < maximum(b):
        a, b = b, a
    return a, b


def maximum(t):
    return t if isinstance(t, int) else maximum(t[0])


def rename(t, p):
    return normalized(map_tree(t, p.__getitem__))


def automorphisms(t):
    F = normalized(t)
    return [tuple(p) for p in layouts(t) if rename(t, p) == F]


def periods(p):
    result = []
    unseen = set(range(len(p)))
    while unseen:
        i = min(unseen)
        L = 0
        while i in unseen:
            unseen.remove(i)
            L += 1
            i = p[i]
        result.append(L)
    return tuple(sorted(result))


def four():
    ((_i, t, P, labels, trees),) = choices(4, 9, 13)
    ps = [
        a
        for a in combinations_with_replacement(range(len(trees)), 9)
        if P[labels[list(a)]].sum(0).min() >= 13
    ]
    assert len(ps) == 2 and len(trees) == 10 and _i == 1
    log("four", ps)
    A, B = sorted(set(sum(ps, ())))
    assert sorted([a.count(A) for a in ps]) == [4, 5]
    assert {trees[A], trees[B]} == {((3, 1), (2, 0)), ((3, 0), (2, 1))}
    log("binary grafts", trees[A], trees[B])
    group = automorphisms(t)
    keep = []
    for p in group:
        x, y = rename(trees[A], p), rename(trees[B], p)
        assert {x, y} == {trees[A], trees[B]}
        if x == trees[A]:
            keep.append(periods(p))
    log("four group", len(group), Counter(keep))
    assert len(group) == 8 and Counter(keep) == Counter({(1, 1, 1, 1): 1, (2, 2): 3})
    pa, pb = signature(4, t, [trees[A], trees[B]])
    values = {
        2 * sum(single(int(x), 54, 27) for x in r * pa + (9 - r) * pb) for r in [4, 5]
    }
    (z,) = values
    assert sum(coefficients(z)) == 2**30 and z < 1 << (72 * 55)
    return z


def binaries(cyc):
    counts = Counter({0: 1})
    for L in cyc:
        counts += Counter({i + L: c for i, c in counts.items()})
    return counts[4] + counts[5]


@cache
def single(code, width, splits):
    deg = 0
    out = 1
    for x in range(7):
        m = (code >> (x * 6)) & 63
        deg += x * m
        out *= (1 + (1 << (72 * x))) ** m
    assert deg <= width and deg % 2 == width % 2
    assert sum((code >> (6 * j)) & 63 for j in range(7)) == splits
    return out << (72 * ((width - deg) // 2))


def signature(n, t, G):
    cost = table(n, t)
    _, parts, *_ = universe(n)
    labels = {p: i for i, p in enumerate(parts)}
    mat = []
    for g in G:
        row = np.zeros(cost.shape[1], dtype=np.int64)
        for a, b in splits(g):
            absolute = a.bit_count() * b.bit_count() - 2 * cost[labels[a, b]]
            assert absolute.min() >= 0 and absolute.max() <= 6
            row += np.int64(1) << (absolute.astype(np.int64) * 6)
        mat.append(row)
    return np.vstack(mat)


def coefficients(code):
    return tuple((code >> (72 * i)) % 2**72 for i in range(199))


def rectangular(top, P, labels, trees, good, poly4):
    # All retained four-tuples are sets. Distinct trees can give
    # the same profile, so retain every lift to actual trees.
    assert np.all(np.diff(good, axis=1) > 0)
    assert len(np.unique(good, axis=0)) == len(good) == 31680
    assert np.all(P[good].sum(axis=1).min(axis=1) == 52)
    active = set(np.unique(good).tolist())
    slots = defaultdict(list)
    for j, l in enumerate(labels):
        if l in active:
            slots[l].append(j)
    assert Counter(map(len, slots.values())) == Counter({1: 96, 3: 96})
    G = np.array(
        [z for row in good for z in product(*(slots[j] for j in row))], dtype=np.int32
    )
    assert G.shape == (665280, 4)
    log("Lifted four-sets", len(G))

    A = set(np.unique(good).tolist())
    where = [i for i, l in enumerate(labels) if l in A]
    packed = signature(9, top, [trees[i] for i in where])
    costcode = np.zeros((max(A) + 1, 128), dtype=np.int64)
    for i, line in zip(where, packed):
        if costcode[labels[i]].any():
            assert np.array_equal(costcode[labels[i]], line)
        costcode[labels[i]] = line
    words = np.zeros((len(good), 128), dtype=np.int64)
    for col in good.T:
        words += costcode[col]
    U, inv = np.unique(np.sort(words, axis=1), axis=0, return_inverse=True)
    log("conditional", U.shape, len(np.unique(U)), flush=True)
    all9 = [2 * sum(single(int(code), 144, 32) for code in row) for row in U]
    assert all(sum(coefficients(x)) == 2**40 and x < 1 << (72 * 145) for x in all9)
    hashes = [x * poly4 for x in all9]
    poly = sorted(set(hashes))
    ix = {x: i for i, x in enumerate(poly)}
    small = np.array([ix[x] for x in hashes])
    rates = small[inv.ravel()]
    mapping = {tuple(a): int(r) for a, r in zip(good, rates)}
    chosen = np.fromiter(
        (mapping[tuple(sorted(y))] for y in labels[G]), dtype=int, count=len(G)
    )

    assert len(poly) == 7
    assert len(chosen) == 665280
    # Burnside contributions sorted by polynomial.
    totals = np.zeros(len(poly), dtype=np.int64)
    group = automorphisms(top)
    assert len(group) == 16
    ix = {trees[j]: j for j in where}
    assert len(ix) == len(where) == 384
    base1 = np.sort(G, axis=1)
    parts = Counter()
    for p in group:
        perm = np.full(len(trees), -1, dtype=np.int32)
        for j in where:
            perm[j] = ix[rename(trees[j], p)]
        H = perm[G]
        assert np.min(H) >= 0
        # Count ordered four-tuples for the identity and one double swap.
        ok = np.all(H == G, axis=1)
        swap = (
            np.all(np.sort(H, axis=1) == base1, axis=1)
            & np.all(G != H, axis=1)
            & np.all(perm[H] == G, axis=1)
        )
        f = 24 * np.bincount(chosen[ok], minlength=len(poly))
        h = 8 * np.bincount(chosen[swap], minlength=len(poly))
        b = binaries(periods(p))
        totals += b * (f + 3 * h)
        parts[periods(p), b, int(f.sum()), int(h.sum())] += 1
    for k, v in sorted(parts.items()):
        log(v, "x", k)
    assert np.all(totals % 128 == 0) and totals.sum() == 4029530112
    for p, num in zip(poly, totals):
        c = coefficients(p)
        assert p < 1 << (72 * 199) and not any(c[:65] + c[134:])
        freq = int(num) // 128
        record("4x9", 2 * freq, 0, freq, c[65:134])
    log("Rectangular", int(totals.sum()) // 128)


def rectangle():
    poly4 = four()
    seen = []
    for i, t, P, labels, trees in choices(9, 4, 52):
        seen.append(i)
        good = successful(P, partition())
        if i == 39:
            rectangular(t, P, labels, trees, good, poly4)
        else:
            assert not len(good)
    assert seen == [39, 45]


def main():
    square()
    rectangle()
    assert len(catalog) == len({r[4:] for r in catalog}) == 43
    assert len({r[4] for r in catalog}) == 30
    totals = tuple(sum(r[j] for r in catalog) for j in [1, 2, 3])
    assert totals == (8615248914, 92802, 4307670858)
    log("All families, distinguished, fixed and allowing exchange", *totals)
    assert sum(r[3] for r in catalog if r[4] == 2**20) == 2082198243
    z = 1 << 72
    orig = 2**20 * (1 + z) ** 34 * (1 + z * z) ** 14 * (1 + z**3) ** 2
    target = tuple(orig // z**j % z for j in range(69))
    assert sum(r[3] for r in catalog if r[4:] == target) == 1945137579
    log("43 spectra and 30 minimum multiplicities. All checks passed.")
    if len(sys.argv) == 2:
        out = csv.writer(sys.stdout, lineterminator="\n")
        out.writerow(["family", "distinguished", "fixed", "classes", *range(281, 350)])
        out.writerows(sorted(catalog, key=lambda r: r[4:]))
    else:
        for row in sorted(catalog, key=lambda r: r[4:]):
            log(*row[:6])


if __name__ == "__main__":
    main()
```

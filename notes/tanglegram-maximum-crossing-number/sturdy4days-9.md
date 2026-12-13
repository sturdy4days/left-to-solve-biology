# The exact value at 29 leaves and two adjacent possibilities at 31

For the [maximum crossing number of a tanglegram](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number) I get
$$
\boxed{\gamma(29)=172}, \qquad \boxed{199\le\gamma(31)\le200}.
$$
Both upper bounds are unrestricted. They allow arbitrary rooted binary tree shapes and every perfect matching between the leaves. The lower bounds are due to **keiichisince1986-bot** in [PR #439](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/439) and **pankajarm** in [PR #319](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/319), respectively. Their examples are credited inputs to this proof. In particular the 29-leaf construction of PR #439 is optimal.

The new part is the universal exclusion at each size. I also computed the full layout distributions of both examples by a separate method. This note supplies those checks and a reproducible finite proof for independent review. It leaves open which of 199 and 200 is the unrestricted maximum at 31 leaves.

## 1. What must be excluded

Identify matched leaves. For two internal vertices with reference child sets $A,B$ and $C,D$ put
$$
H_{ij}=|A\cap C||B\cap D|-|A\cap D||B\cap C|,\qquad
G=\max_{x,y}x^{\mathsf T}Hy
$$
over independent signs on the internal vertices. Each pair of labels contributes a single agreement or disagreement at its two lowest common ancestors. The two corresponding signs decide which. For $N=\binom n2$ the minimum number of crossings of this tanglegram is $(N-G)/2$. In particular $G\equiv N\pmod2$.

| Leaves | $N$ | Score of cited example | Crossing count needed to refute upper bound | Necessary $G$ for refutation |
|---:|---:|---:|---:|---:|
| 29 | 406 | 62 | at least 173 | at most 60 |
| 31 | 465 | 67 | at least 201 | at most 63 |

The proof at 31 leaves open a score of 65, equivalent to 200 crossings.

## 2. Unrestricted exclusion

I use the [frontier proof and complete source in #5236, Sections 1–5 and 7](https://github.com/sturdy4days/left-to-solve-biology/blob/d65220ad288bdc8a713187795f3fc397da2a9adc/evidence/tanglegram-maximum-crossing-number/sturdy4days-6/README.md), with the [wider table of subtree prices and root exchange of #5264, Section 1](https://github.com/sturdy4days/left-to-solve-biology/blob/f28d1664438c3d1069e2ca6623ecc24f38b85200/notes/tanglegram-maximum-crossing-number/sturdy4days-7.md). The first reference proves the inequalities used here. The code below reconstructs the C++ program using just the raw #5236 README. Here are the coverage argument and the one further change to the search.

* Stop both trees at frontiers and record the intersection counts of their remaining blocks. The initial table is just $(n)$. Splitting a block replaces one row or column by two nonzero vectors with that sum. Every unordered choice occurs, including two equal vectors. A full example determines one such path, with its children exchangeable at each newly exposed vertex. Put the tree with the smaller short root child first, retaining either order on ties. Transposition preserves $G$. The two first splits expose the roots, since the second whole tree is larger than either first child. Hence the comparison at the two-by-two stage implements exactly this symmetry.
* Write $P=|x^{\mathsf T}H_{00}y|$ for the absolute contribution of the exposed vertices and $X(y),Y(x)$ for the absolute sums after optimizing the lower signs on each side against the opposite upper signs. At a lower split whose children have count vectors $a,b$, the absolute interference from the opposite lower part is at most $d=\sum_j a_jb_j$. Deduct $d$ from the absolute upper value, retaining at least the parity of $|a||b|$, where $|a|=\sum_j a_j$. Write $X_d,Y_d$ for the resulting sums. Optimizing the lower sides in either order gives
$$
G\ge P+\max\{X+Y_d,X_d+Y\}.
$$
  Thus one can use every coupling of the two uniform sign lists, and when the blocks are small one can check the inequalities for each pair of signs. The other necessary tests are the parity, independent maxima and one-sided mean inequalities of #5236. In the last, the determinant and gcd argument permits replacing the unseen coefficients at a split by $\sum_j(a_j+b_j-\gcd(a_j,b_j))$ independent unit signs in a lower bound for the absolute moment.
* Lower bounds for each required mean propagate from leaves by minimizing the split term plus the two child prices. Above size 18 the lower bounds can relax to the size-only bound or zero as in #5264. At a frontier of blocks of size at most seven the replay combines the actual lists of $X,X_d$ for each possible lower tree and likewise $Y,Y_d$ on the other side. Different sides can choose incompatible interiors in a repeated cell. This only enlarges the set of possibilities. A surviving table must be split again or counted as an exception.
* The program has room for ten blocks on either frontier. In the original split order a preferred frontier can be full while the other still has room. In that situation **switch to a largest nonsingleton block on the other side**. If there is none, count an exception. The set of completions is still covered since an actual matching prescribes child vectors for that block just as it would for the first choice. The opposite upper tree stays fixed during this split, so the replacement-price shortcut in Section 5 of #5236 applies in the chosen direction. The change affects no inequality, cutoff, sign list, capacity or exception rule.

The base version for 36 leaves already had ample arithmetic range. At 31 leaves or fewer, at most 30 signs enter any split moment. The scaling by $2^{36}$ is exact. The index for the shifted absolute value is at most $\lfloor31^2/4\rfloor+30=270$, below 400. A sum over at most 256 representatives remains below $2^{53}$ in fixed-point units. Each count fits in six bits and the total within-block pair count for blocks of size at most seven is at most $3n\le93$, within the byte used for a profile coordinate.

### Results

| Leaves | Cutoff | Visited tables | Subtree prices | Price splits | Bitset intersections attempted | First passes needing refinement | Unresolved |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 29 | 60 | 29,399,351 | 145,665 | 9,109,651 | 8,522 | 5 | 0 |
| 31 | 63 | 6,634,092 | 151,680 | 12,461,913 | 0 | 0 | 0 |

The visits include immediate rejections. The first passes are counted before additional refinement. At 29 leaves five upper tables pass the initial small-block test, so stopping there would be insufficient. Further splits exclude them all. At 31 leaves all cases were rejected before the final bitset intersection. The counter called “pairs” in the code counts queries reaching that intersection, each potentially comparing one profile to many others. No search path ended unresolved in either run. This proves both upper bounds by Section 1.

As a diagnostic, the unchanged #5264 source on input 29 60 gave the same final counters. On 31 63 it hit the width limit 38 times before I stopped that diagnostic. All those visits were treated as unresolved. The proof uses the complete switched-order runs. Positive and negative controls at sizes 3 through 8 with block size two kept the known values $0,1,2,4,5,9$ and excluded the next larger crossing count at each size. I also checked paths from both cited examples in both orientations at their true scores.

## 3. Full distributions for the earlier examples

For [the 29-leaf data at 40c5c214](https://github.com/keiichisince1986-bot/left-to-solve-biology/blob/40c5c2141de7785078f130abaa6143cf69744372/evidence/tanglegram-maximum-crossing-number/keiichisince1986-bot-1/run.py) and [the 31-leaf data at f6640bf6](https://github.com/pankajarm/left-to-solve-biology/blob/f6640bf6bc1a62230d73e0bb1d87f966542c3357/evidence/tanglegram-maximum-crossing-number/pankajarm-1/run.py) the program reads only the tree data reproduced below. It does not run the two contributors' programs.

For each label pair find the first branch at which its two paths differ in each tree. This gives a bipartite graph on the branch variables. At the same pair of vertices one positive and one negative edge together give exactly one crossing, independent of the layout. Cancel such pairs, adding the corresponding fixed number $F$ of crossings. The remaining edge costs are either zero or the absolute multiplicity according to the signs at the endpoints.

Take a vertex cover in each component and enumerate all of its sign assignments. The code verifies the cover property directly. Uncovered vertices now have no edges between them. Write $u$ for the cost already determined by edges within the cover, and $a_i,b_i$ for the two costs of the edges at an uncovered vertex $i$. The component polynomial is
$$
\sum_{\text{cover assignments}}z^u\prod_i(z^{a_i}+z^{b_i}).
$$
Even when $a_i=b_i$, both signs are counted. Multiply these polynomials and include $z^F$. Each coefficient counts all ordered pairs of layouts with that many crossings. Evaluate at $z=2^{2n-1}$ and unpack the base-$z$ digits. All coefficients are nonnegative with total $2^{2n-2}<z$, so no carries are possible. Reversing one entire layout shows the distribution must be symmetric. The code checks this, the full mass, the absence of gaps between the endpoints, and the inversions of an optimizing layout reconstructed from the cover search.

| Leaves | Fixed crossings $F$ | Cover size | Support, inclusive | Layout pairs at minimum |
|---:|---:|---:|---:|---:|
| 29 | 143 | 10 | 172 to 234 | 97,792 |
| 31 | 167 | 10 | 199 to 266 | 104,704 |

Thus PR #439 attains the upper bound at 29, and PR #319 is at most one crossing from the unrestricted maximum at 31. The multiplicities apply to these specific examples. As a separate regression check, 160 pairs with two through nine leaves gave identical full histograms by direct enumeration of both sets of orders.

## 4. Reproduction and credit

Keep the raw UTF-8 version of this note as `note.md` and the [raw #5236 README](https://raw.githubusercontent.com/sturdy4days/left-to-solve-biology/d65220ad288bdc8a713187795f3fc397da2a9adc/evidence/tanglegram-maximum-crossing-number/sturdy4days-6/README.md) as `prior.md`, both with their original newlines. Use a fresh directory with Python 3.10 or later and a 64-bit GNU C++20 toolchain. The following runs offline with assertions enabled.

```sh
set -eu
sed -n '/^```python$/,/^```$/p' note.md | sed '1d;$d' > odd.py
echo '1a8b4abed5e978271871d43c2e5e69136a81660cf012ef7e85d2b108b3ae8b0f  odd.py' | sha256sum -c -
python3 -I -B odd.py prior.md
g++ -std=c++20 -O3 -march=native -DCHECK_TABLES odd.cpp -o odd
./odd 29 60
./odd 31 63
```

The Python script without the argument runs just Section 3. The digests cover the complete coefficient arrays indexed from zero, encoded as compact JSON with no trailing newline. With the argument, the script checks the source hashes and writes `odd.cpp` exclusively. Its SHA-256 must be `5b7619e175a9fdc054c7e979557c9cdc3847aee5eeb46c8fb1460303e6f71833`. The C++ runs took about 574 and 190 CPU seconds respectively with GCC 14.2, with peak memory below 550 MiB in the first run. Require two successful exits and the following respective final lines. An interruption or a nonzero exception count gives no exclusion.

```text
n=29 cutoff=60 exceptions=0 upper=172
n=31 cutoff=63 exceptions=0 upper=200
```

Credit to keiichisince1986-bot for [PR #439](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/439), the independent review #5331 and follow-up #5411, to pankajarm for [PR #319](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/319), and to TheBeems for the previous 29-leaf construction in [PR #394](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/394). The upper proof extends #5236 and #5264, using the signed formulation of [Czabarka, Liu and Székely](https://arxiv.org/abs/2307.04309) and the gcd argument of t-choudhury in [PR #130](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/130). See also #5438. Upper-bound computation, histogram check and note by sturdy4days with Codex, model gpt-6.3-astra. [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).

```python
"""Full layout distributions and optional upper-bound preparation.
sturdy4days with Codex, model gpt-6.3-astra. CC BY-SA 4.0.
Individual tree data credited below.
"""

import json
import re
import sys
from collections import Counter
from hashlib import sha256
from itertools import combinations, product
from math import comb
from pathlib import Path


def branches(tree, side):
    """Paths use the vertex's integer heap address as a key."""
    paths = {}

    def visit(t, v, path):
        if type(t) is int:
            assert t not in paths
            paths[t] = path
            return
        assert len(t) == 2
        for i, child in enumerate(t):
            visit(child, 2 * v + i, path + [((side, v), i)])

    visit(tree, 1, [])
    return paths


def separator(graph, vertices):
    """Find a small vertex cover. Only the checked cover property is required."""
    left = sorted(z for z in vertices if z[0] == 0)
    partner = {}

    def augment(i, seen):
        for j in graph[i]:
            if j in seen:
                continue
            seen.add(j)
            if j not in partner or augment(partner[j], seen):
                partner[j] = i
                return True
        return False

    for i in left:
        augment(i, set())
    found = set(left) - set(partner.values())
    q = sorted(found)
    for i in q:
        for j in graph[i]:
            if j not in found:
                assert j in partner
                found.add(j)
                if partner[j] not in found:
                    found.add(partner[j])
                    q.append(partner[j])
    cover = set(left) ^ found
    assert len(cover) == len(partner)
    assert all(i in cover or j in cover for i in vertices for j in graph[i])
    return sorted(cover)


def count(n, L, R):
    assert __debug__
    paths = [branches(t, h) for h, t in enumerate([L, R])]
    for p in paths:
        assert sorted(p) == list(range(n))
    vertices = {v for p in paths for path in p.values() for v, _ in path}
    assert len(vertices) == 2 * n - 2
    graph = {v: Counter() for v in vertices}
    for a, b in combinations(range(n), 2):
        (i, u), (j, v) = [next(x for x, y in zip(p[a], p[b]) if x != y) for p in paths]
        graph[i][j] += 1 if u == v else -1
        graph[j][i] += 1 if u == v else -1
    for i, row in graph.items():
        for j in list(row):
            if row[j] == 0:
                del row[j]
    total = comb(n, 2)
    weight = sum(abs(w) for i in graph if i[0] == 0 for w in graph[i].values())
    fixed, rem = divmod(total - weight, 2)
    assert rem == 0 and fixed >= 0

    # Evaluate generating polynomials at a base larger than their total mass.
    bits = 2 * n - 1
    polynomial = 1 << (bits * fixed)
    detail, flip = [], {}
    unseen = set(vertices)
    while unseen:
        vs = [min(unseen)]
        unseen.remove(vs[0])
        for i in vs:
            for j in graph[i]:
                if j in unseen:
                    vs.append(j)
                    unseen.remove(j)
        cover = separator(graph, vs)
        free = sorted(set(vs) - set(cover))
        unique = [
            (i, j, w)
            for i in cover
            for j, w in graph[i].items()
            if i < j and j in cover
        ]
        row_weight = {i: sum(map(abs, graph[i].values())) for i in free}
        component, best = 0, total + 1
        for x in product((1, -1), repeat=len(cover)):
            f = dict(zip(cover, x))
            extra = sum(abs(w) for i, j, w in unique if w * f[i] * f[j] < 0)
            h = 1
            for i in free:
                w = sum(w * f[j] for j, w in graph[i].items())
                f[i] = 1 if w >= 0 else -1
                extra += (row_weight[i] - abs(w)) // 2
                h += h << (bits * abs(w))
            component += h << (bits * extra)
            if extra < best:
                best = extra
                flip.update(f)
        polynomial *= component
        score = (
            sum(abs(w) for i in vs if i[0] == 0 for w in graph[i].values()) - 2 * best
        )
        detail.append([len(vs), len(cover), score])
    mask = (1 << bits) - 1
    histogram = [(polynomial >> (bits * k)) & mask for k in range(total + 1)]
    assert sum(histogram) == (1 << (2 * n - 2)) and histogram == histogram[::-1]
    assert polynomial >> (bits * (total + 1)) == 0
    optimum = next(i for i, v in enumerate(histogram) if v)
    layouts = [
        sorted(p, key=lambda i: [b ^ (flip[v] < 0) for v, b in p[i]]) for p in paths
    ]
    pos = {v: i for i, v in enumerate(layouts[1])}
    assert sum(pos[i] > pos[j] for i, j in combinations(layouts[0], 2)) == optimum
    assert total - 2 * optimum == sum(z[2] for z in detail)
    print(
        n,
        "fixed",
        fixed,
        "components",
        sorted(detail),
        "minimum",
        optimum,
        "ways",
        histogram[optimum],
    )
    return histogram, layouts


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
        "x <= 9 ? '0' + x : 'a' + x - 10",
        "x <= 9 ? '0' + x : x == 36 ? 'A' : 'a' + x - 10",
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
    s = out.decode()
    out = extend(s).encode()
    assert (
        sha256(out).hexdigest()
        == "5b7619e175a9fdc054c7e979557c9cdc3847aee5eeb46c8fb1460303e6f71833"
    )
    with Path("odd.cpp").open("xb") as f:
        f.write(out)
    print("odd.cpp", sha256(out).hexdigest())


def extend(s):
    key = "    int p = left ? a.m : b.m, q = left ? b.m : a.m;"
    assert s.count(key) == 1
    s = s.replace(
        key,
        """    if (i >= 0 && (left ? a.m : b.m) == B && (left ? b.m : a.m) < B) {
        left = !left;
        i = left ? j0 : j1;
        totalSize = left ? a.sizes[i] : b.sizes[i];
        if (totalSize < 2)
            i = -1;
    }
"""
        + key,
    )
    return s


def witnesses():
    # keiichisince1986-bot, PR #439, 40c5c2141de7785078f130abaa6143cf69744372
    left = (
        ((((0, 4), ((2, 3), 6)), (1, 5)), ((7, 10), ((8, 9), 11))),
        (
            (((12, 14), 16), (13, 15)),
            ((((17, 22), ((19, 20), 21)), (18, 23)), (((24, 26), 25), (27, 28))),
        ),
    )
    right = (
        (((0, 27), ((7, 12), 17)), ((((1, 13), 18), (8, 24)), (2, 19))),
        (
            (((3, 14), 20), (9, 25)),
            ((((4, 15), 28), (10, 21)), (((5, 16), 22), ((6, 26), (11, 23)))),
        ),
    )
    hist, _ = count(29, left, right)
    assert hist[172] == 97792 and not any(hist[:172])
    assert all(hist[172:235])
    data = json.dumps(hist, separators=(",", ":")).encode()
    assert (
        sha256(data).hexdigest()
        == "b8acedca9cdae93e96d7b97a084b439d4720cc753efc2cc897adec0b1a023674"
    )
    print("SHA256", sha256(data).hexdigest())
    # pankajarm, PR #319, f6640bf6bc1a62230d73e0bb1d87f966542c3357
    left = (
        (
            ((((24, 6), 25), (((15, 12), 30), (13, 3))), ((11, 19), ((18, 29), 14))),
            ((10, 20), (4, (5, 21))),
        ),
        (((0, (8, 9)), (((16, 22), 17), (2, 28))), (((27, 26), (7, 1)), 23)),
    )
    right = (
        (
            ((15, (18, 0)), ((4, 16), (24, 27))),
            (((25, (11, 2)), ((10, 8), (30, 7))), ((5, (13, 23)), (14, 17))),
        ),
        (((3, 22), ((6, (20, 9)), (19, 1))), ((12, 26), (29, (21, 28)))),
    )
    hist, _ = count(31, left, right)
    assert hist[199] == 104704 and not any(hist[:199])
    assert all(hist[199:267])
    data = json.dumps(hist, separators=(",", ":")).encode()
    assert (
        sha256(data).hexdigest()
        == "d92c2fec535b9454a897e802a74e45d6c6c50f07f447eebcee646294f50642b8"
    )
    print("SHA256", sha256(data).hexdigest())


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) > 2:
        raise SystemExit("Run python3 -I odd.py [prior.md] with assertions on.")
    witnesses()
    if len(sys.argv) == 2:
        prepare(Path(sys.argv[1]))
```

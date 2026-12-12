"""Exact 7 x 9, 4 x 9 and 10 x 10 grid maxima and sharp shared-order rates.

Python 3.12 + NumPy. The interval at the end refers to the 63-leaf witness.
No optimizer, randomness, network, or input files are used for verification.
"""

import json
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from itertools import combinations, combinations_with_replacement
from math import comb

import numpy as np

if not __debug__:
    raise RuntimeError("Run with Python assertions enabled")


def map_tree(t, f):
    if isinstance(t, int):
        return f(t)
    return tuple(map_tree(c, f) for c in t)


def leaves(t):
    return (t,) if isinstance(t, int) else leaves(t[0]) + leaves(t[1])


def layouts(t):
    if isinstance(t, int):
        yield (t,)
        return
    a, b = t
    for x in layouts(a):
        for y in layouts(b):
            yield x + y
            yield y + x


def best_order(graft, rank):
    if isinstance(graft, int):
        return 0, (graft,)
    u, a = best_order(graft[0], rank)
    v, b = best_order(graft[1], rank)
    z = sum(rank[x] > rank[y] for x in a for y in b)
    return min((u + v + z, a + b), (u + v + len(a) * len(b) - z, b + a))


def shared(top, grafts):
    labels = sorted(leaves(top))
    assert labels == list(range(len(labels)))
    assert all(sorted(leaves(t)) == labels for t in grafts)

    def score(order):
        rank = {x: i for i, x in enumerate(order)}
        pieces = [best_order(t, rank) for t in grafts]
        return sum(z for z, _ in pieces), order, [v for _, v in pieces]

    return min(map(score, layouts(top)))


def newick(t):
    if isinstance(t, int):
        return str(t)
    return "(" + newick(t[0]) + "," + newick(t[1]) + ")"


def verify_grid(A, B, expected):
    """A holds the row top and the column grafts, B the other two objects."""
    rtop, columns = A
    ctop, rows = B
    r, c = len(rows), len(columns)
    u, I, vertical = shared(*A)
    v, J, horizontal = shared(*B)
    fixed = comb(r, 2) * comb(c, 2)
    assert (u, v) == expected and len(I) == r and len(J) == c
    L = map_tree(rtop, lambda i: map_tree(rows[i], lambda j: c * i + j))
    R = map_tree(ctop, lambda j: map_tree(columns[j], lambda i: c * i + j))
    x = [c * i + j for i in I for j in horizontal[i]]
    y = [c * i + j for j in J for i in vertical[j]]
    ids = list(range(r * c))
    assert all(sorted(w) == ids for w in (leaves(L), leaves(R), x, y))
    rank = {a: h for h, a in enumerate(y)}
    inv = sum(rank[i] > rank[j] for i, j in combinations(x, 2))
    assert inv == fixed + u + v
    print(
        json.dumps(
            {
                "n": r * c,
                "left": newick(L) + ";",
                "right": newick(R) + ";",
                "matching": ids,
                "left_order": x,
                "right_order": y,
                "terms": [fixed, u, v],
                "minimum": inv,
            }
        )
    )
    return inv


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


def profiles(n, cost, v, local, budget):
    choices, parts, *_ = universe(n)
    zero = np.zeros(cost.shape[1], dtype=np.int16)

    def gen(s, room):
        if not s & (s - 1):
            yield room, zero
            return
        for i in choices[s]:
            rem = room - (v[s] - local[i])
            if rem >= 0:
                a, b = parts[i]
                for left, p in gen(a, rem):
                    for right, q in gen(b, left):
                        yield right, p + q + cost[i]

    full = (1 << n) - 1
    P = np.stack([p for _, p in gen(full, budget)])
    assert min(P.sum(1)) >= v[-1] - budget
    return np.unique(P, axis=0)


def partition(n, index):
    """Simply buckets of sign words. Any partition gives necessary inequalities."""

    def key(x):
        def bit(mask):
            return (x & mask).bit_count() % 2

        if n == 7:
            if index == 8:
                return bit(12), bit(20)
            if index == 9:
                return bit(5), bit(9), bit(17)
            assert index == 10
            return bit(17)
        assert (n, index) == (9, 39)
        return bit(20), bit(65), bit(4 if bit(20) else 5)

    groups = defaultdict(list)
    for x in range(1 << (n - 2)):
        groups[key(x)].append(x)
    return list(groups.values())


def grouped(P, bins, goal):
    assert sorted(x for g in bins for x in g) == list(range(P.shape[1]))
    Z = np.column_stack([P[:, g].sum(1) for g in bins])
    A, label = np.unique(Z, axis=0, return_inverse=True)
    need = goal * np.array(list(map(len, bins)))
    return A, label.ravel(), need


def coarse(A, k, need):
    """List all multisets of k profile types that clear every bucket sum."""
    peaks = np.max(A, axis=0)
    totals = A.sum(1)
    order = np.argsort(-totals)

    def search(u, n, left, path):
        if n == 0:
            if np.all(left <= 0):
                yield path
            return
        demand = left.sum()
        for i in range(u, len(order)):
            a = order[i]
            if totals[a] * n < demand:
                break
            if np.all(A[a] + (n - 1) * peaks >= left):
                yield from search(i, n - 1, left - A[a], path + (int(a),))

    return list(search(0, k, need, ()))


def refine(P, bins, label, patterns, goal, bit):
    """Split each bucket in two, retaining every possible finer multiset."""
    bins = [h for g in bins for b in (0, bit) if (h := [x for x in g if x & bit == b])]
    A, next_label, need = grouped(P, bins, goal)
    children = defaultdict(set)
    for old, new in zip(label, next_label):
        children[int(old)].add(int(new))

    @cache
    def blocks(a, k):
        return np.array(list(combinations_with_replacement(sorted(children[a]), k)))

    out = []
    for pat in patterns:
        # Cartesian product, with repetition allowed within each old type.
        joint = np.empty((1, 0), dtype=np.int64)
        for old, k in Counter(pat).items():
            B = blocks(old, k)
            joint = np.column_stack(
                (np.repeat(joint, len(B), axis=0), np.tile(B, (len(joint), 1)))
            )
        totals = np.zeros((len(joint), len(bins)), dtype=np.int64)
        for col in joint.T:
            totals += A[col]
        out.extend(joint[np.all(totals >= need, axis=1)].tolist())
    return bins, next_label, out


def exclude(n, index, P, k, goal):
    bins = partition(n, index)
    A, label, need = grouped(P, bins, goal)
    pats = coarse(A, k, need)
    counts = [len(pats)]
    for bit in [8, 1] if (n, index) == (7, 10) else [1, 2, 8]:
        if not pats:
            break
        bins, label, pats = refine(P, bins, label, pats, goal, bit)
        counts.append(len(pats))
    print("target", n, index, k, goal, "profiles", len(P), "survivors", counts)
    assert not pats


def weights(n, P):
    # Group words by their total over distinct uniform-mean maximizers.
    totals = P.sum(1)
    m = P[totals == max(totals)].sum(0)
    values, classes = np.unique(m, return_inverse=True)
    weights = {7: [5, 4], 9: [7, 4], 10: [11, 1, 11, 6, 6]}[n]
    assert len(values) == len(weights)
    return np.array(weights)[classes], classes


def exclude_ten(P):
    w, classes = weights(10, P)
    assert w.sum() == 1536 and P.shape[1] == 256
    fourth = classes == 3
    assert fourth.sum() == 64 and np.all(w[fourth] == 6)
    ordinary = P.sum(1)
    fee = P @ w
    # Uniform and weighted budgets for a hypothetical score of 171.
    assert ordinary.max() == 4392 and fee.max() == 26272
    assert 10 * 4392 - 171 * 256 == 144
    assert 10 * 26272 - 171 * 1536 == 64
    possible = fee >= 26272 - 64
    r = P[:, fourth].sum(1) % 64
    assert np.all(
        (r[possible] == 56) | ((r[possible] == 48) & (ordinary[possible] <= 4392 - 40))
    )
    # At most three exceptions. The fourth bucket alone would overspend.
    excess = [(10 * 56 - 8 * j - 171 * 64) % 64 for j in range(144 // 40 + 1)]
    print("target 10 97 10 171 profiles", len(P), "residues", excess)
    assert min(excess) * 6 > 64


# (top index, limiting value, [(multiplicity, seed graft), ...]).
# For the lower bounds we explicitly generate and check every relabelled graft.
SEEDS = {
    2: (0, Fraction(0), [(1, (0, 1))]),
    3: (0, Fraction(1, 2), [(1, ((2, 0), 1))]),
    4: (1, Fraction(3, 2), [(1, ((3, 1), (2, 0)))]),
    5: (2, Fraction(11, 4), [(1, (((4, 1), 2), (3, 0))), (3, ((4, (2, 1)), (3, 0)))]),
    6: (4, Fraction(19, 4), [(1, (((5, 1), 3), ((4, 0), 2)))]),
    7: (
        10,
        Fraction(41, 6),
        [(2, (((6, 2), (4, 0)), ((5, 1), 3))), (1, (((6, 2), (4, 1)), ((5, 0), 3)))],
    ),
    8: (22, Fraction(41, 4), [(1, (((7, 3), (5, 1)), ((6, 2), (4, 0))))]),
    9: (
        39,
        Fraction(252, 19),
        [
            (10, ((((8, 0), 5), ((7, 2), 3)), ((6, 1), 4))),
            (11, ((((8, 0), 5), ((6, 2), 3)), ((7, 1), 4))),
            (17, ((((8, 2), 3), ((6, 0), 5)), ((7, 1), 4))),
        ],
    ),
    10: (
        97,
        Fraction(821, 48),
        [
            (17, ((((9, 4), (6, 1)), (7, 2)), ((8, 3), (5, 0)))),
            (70, ((((9, 2), (6, 1)), (8, 4)), ((7, 3), (5, 0)))),
            (96, ((((9, 1), (6, 2)), (7, 4)), ((8, 0), (5, 3)))),
            (79, (((9, 1), (6, 4)), ((8, 3), ((7, 0), (5, 2))))),
            (26, ((((9, 1), (6, 4)), (8, 2)), ((7, 0), (5, 3)))),
        ],
    ),
}


def relabelings(t):
    if isinstance(t, int):
        return [(t,)]
    a, b = t
    X, Y = map(relabelings, t)
    out = [x + y for x in X for y in Y]
    if map_tree(a, lambda _: 0) == map_tree(b, lambda _: 0):
        out.extend(y + x for x in X for y in Y)
    return out


def check_rate_witness(n, t, cost, rate, seeds):
    index = {p: j for j, p in enumerate(universe(n)[1])}
    totals = np.zeros(cost.shape[1], dtype=np.int64)
    count = 0
    for perm in relabelings(t):
        for k, g in seeds:
            assert k > 0
            tree = map_tree(g, lambda a, p=perm: p[a])
            assert sorted(leaves(tree)) == list(range(n))
            ids = [index[max(a, b), min(a, b)] for a, b in splits(tree)]
            totals += k * cost[ids].sum(0)
            count += k
    assert Fraction(int(min(totals)), count) == rate
    print(
        "width",
        n,
        "top shapes",
        len(shapes(n)),
        "rate",
        str(rate),
        "period witness",
        count,
    )


TARGETS = {7: [(9, 61)], 9: [(7, 92), (4, 53)], 10: [(10, 171)]}


def prove_upper_bounds():
    for n, (champion, rate, seeds) in SEEDS.items():
        cases = TARGETS.get(n, [])
        for index, t in enumerate(shapes(n)):
            cost = table(n, t)
            h = cost.shape[1]
            v, local = optimize(n, cost.sum(1))
            peak = v[-1]
            budget = max((k * peak - goal * h for k, goal in cases), default=-1)
            if index == champion:
                check_rate_witness(n, t, cost, rate, seeds)
            if budget >= 0:
                P = profiles(n, cost, v, local, budget)
                totals = P.sum(1)
                assert max(totals) == peak
                for k, goal in cases:
                    slack = k * peak - goal * h
                    if slack < 0:
                        continue
                    eligible = P[totals >= peak - slack]
                    if n == 10:
                        assert index == 97
                        exclude_ten(eligible)
                    else:
                        exclude(n, index, eligible, k, goal)
            if Fraction(peak, h) > rate:
                assert budget >= 0 and index == champion
                w, _ = weights(n, P)
                high = optimize(n, cost @ w)[0][-1]
                assert Fraction(high, int(w.sum())) == rate
                print("weighted maximum", high, "total weight", int(w.sum()))


# Explicit witnesses, in the same order as the calculations in the README.
U = (
    ((0, (1, 2)), ((3, 4), (5, 6))),
    [
        (((6, 2), 3), ((5, 0), (4, 1))),
        ((6, (4, 2)), ((5, 1), (3, 0))),
        (((6, 1), (4, 0)), ((5, 2), 3)),
        (((6, 0), (4, 2)), ((5, 1), 3)),
        ((6, (4, 1)), ((5, 0), (3, 2))),
        (((6, 2), (3, 0)), (5, (4, 1))),
        (((6, 2), (4, 1)), (5, (3, 0))),
        ((6, (3, 0)), ((5, 1), (4, 2))),
        (((6, 0), 4), ((5, 1), (3, 2))),
    ],
)
V = (
    ((0, (1, 2)), ((3, (4, 5)), (6, (7, 8)))),
    [
        ((((8, 0), 4), (6, (3, 2))), (7, (5, 1))),
        (((8, 1), 4), ((7, (3, 2)), (6, (5, 0)))),
        (((8, (3, 1)), (7, (5, 0))), (6, (4, 2))),
        (((8, 2), 5), (((7, 0), 3), ((6, 1), 4))),
        ((((8, 1), 4), ((6, 0), 5)), (7, (3, 2))),
        ((((8, 0), 3), ((6, 2), 5)), (7, (4, 1))),
        ((((8, 0), 4), ((6, 1), 3)), (7, (5, 2))),
    ],
)
X = (
    ((0, 1), (2, 3)),
    [
        ((3, 1), (2, 0)),
        ((3, 1), (2, 0)),
        ((3, 1), (2, 0)),
        ((3, 1), (2, 0)),
        ((3, 1), (2, 0)),
        ((3, 0), (2, 1)),
        ((3, 0), (2, 1)),
        ((3, 0), (2, 1)),
        ((3, 0), (2, 1)),
    ],
)
Y = (
    ((0, (1, 2)), ((3, (4, 5)), (6, (7, 8)))),
    [
        (((8, (3, 2)), (6, (4, 0))), (7, (5, 1))),
        (((8, (4, 0)), (6, (3, 1))), (7, (5, 2))),
        (((8, 1), 4), (((7, 2), 3), ((6, 0), 5))),
        (((8, 2), 4), (((7, 0), 5), ((6, 1), 3))),
    ],
)
T = (
    (((0, 1), (2, (3, 4))), ((5, 6), (7, (8, 9)))),
    [
        (((9, 1), (5, 2)), ((8, 4), ((7, 0), (6, 3)))),
        (((9, 4), (6, 0)), ((8, 2), ((7, 1), (5, 3)))),
        (((9, 3), ((7, 4), (6, 1))), ((8, 0), (5, 2))),
        (((9, 3), ((7, 1), (5, 2))), ((8, 0), (6, 4))),
        ((((9, 4), (5, 0)), (7, 3)), ((8, 1), (6, 2))),
        (((9, 4), ((7, 0), (5, 2))), ((8, 1), (6, 3))),
        (((9, 3), (5, 0)), ((8, 4), ((7, 1), (6, 2)))),
        (((9, 2), ((7, 4), (6, 1))), ((8, 0), (5, 3))),
        (((9, 4), (5, 1)), (((8, 0), (6, 2)), (7, 3))),
        (((9, 1), (6, 3)), ((8, 2), ((7, 0), (5, 4)))),
    ],
)

if __name__ == "__main__":
    result = verify_grid(U, V, (60, 91))
    assert result == 907
    assert verify_grid(X, Y, (13, 52)) == 281
    assert verify_grid(T, T, (170, 170)) == 2365
    prove_upper_bounds()
    print(json.dumps({"interval": [str(result), str(result)]}))

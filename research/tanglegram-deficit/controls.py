"""Exhaust every left tree for one representative of each right shape, n <= 6.

Compare the proof's price at each split against the exact random-sign
expectation and compare both directional bounds against all pairs of orders.
No submission code or input files are needed.
"""
from functools import cache
from itertools import combinations, product
from math import comb
from pathlib import Path
import runpy

mod = runpy.run_path(str(Path(__file__).with_name("finite.py")))
price, U = mod["price"], mod["U"]


@cache
def trees(labels):
    if len(labels) == 1:
        return (labels[0],)
    ans = []
    for size in range(len(labels)-1):
        for choice in combinations(labels[1:], size):
            a = (labels[0],) + choice
            b = tuple(x for x in labels if x not in a)
            ans.extend(product(trees(a), trees(b)))
    return tuple(ans)


def shape(t):
    if isinstance(t, int):
        return '*'
    return '(' + ''.join(sorted(map(shape, t))) + ')'


def layout(t):
    if isinstance(t, int):
        return [(t,)]
    return [w for x in layout(t[0]) for y in layout(t[1]) for w in (x+y, y+x)]


def encode(order):
    rank = {x: i for i, x in enumerate(order)}
    return sum((rank[x] > rank[y]) << k
               for k, (x, y) in enumerate(combinations(range(len(order)), 2)))


def splits(t):
    if isinstance(t, int):
        return []
    a, b = t
    return [(set(layout(a)[0]), set(layout(b)[0]))] + splits(a) + splits(b)


def expectation(columns, rows):
    """Optimize the cherry rows separately, average over the other signs."""
    cherries = [a | b for a, b in rows if len(a | b) == 2]
    noncherries = [(a, b) for a, b in rows if len(a | b) != 2]
    total = len(cherries)*U
    local = 0
    for red, blue in columns:
        def contained(group):
            return sum(pair <= group for pair in cherries)
        i, j = contained(red), contained(blue)
        z = contained(red | blue)-i-j
        weights = [len(red & a)*len(blue & b)-len(red & b)*len(blue & a)
                   for a, b in noncherries]
        values = [0]
        for w in weights:
            values = [s+v for s in values for v in (w, -w)]
        exact = U*sum(map(abs, values))//len(values)
        estimate = price(len(red), len(blue), i, j, z)
        assert estimate <= exact
        local += estimate
        total += exact
    return total, local, len(cherries)


def main():
    tab = mod["tables"](6)
    for n in range(2, 7):
        all_trees = trees(tuple(range(n)))
        shapes = {shape(t): t for t in all_trees}
        maximum = cases = 0
        for r in shapes.values():
            right = splits(r)
            ro = list(map(encode, layout(r)))
            for l in all_trees:
                left = splits(l)
                lo = list(map(encode, layout(l)))
                crossings = min((a ^ b).bit_count() for a in lo for b in ro)
                maximum = max(maximum, crossings)
                best = (comb(n, 2)-2*crossings)*U
                pr, local_r, h = expectation(right, left)
                pl, local_l, c = expectation(left, right)
                assert max(pr, pl) <= best
                assert tab[n][h][c] <= local_r and tab[n][c][h] <= local_l
                assert mod["combine"](tab[n]) <= best
                cases += 1
        print(f"n={n} shapes={len(shapes)} cases={cases} maximum={maximum}")
        assert maximum == [0, 0, 0, 0, 1, 2, 4][n]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Do not disable assertions.")
    main()

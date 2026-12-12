"""Exact 36-leaf witness and the sharp six-label attachment bound."""

from functools import cache
from itertools import combinations, product
from math import comb
import json

TOP = ((0, 1), ((2, 3), (4, 5)))
BLOCK = (
    (((0, 4), 2), ((1, 3), 5)),
    (((0, 5), 2), ((1, 3), 4)),
    (((0, 4), 3), ((1, 2), 5)),
    (((0, 5), 3), ((1, 2), 4)),
)
LABELS = tuple(range(6))


def replace(tree, f):
    if isinstance(tree, int):
        return f(tree)
    return tuple(replace(t, f) for t in tree)


@cache
def trees(labels):
    if len(labels) == 1:
        return (labels[0],)
    result = []
    # The least label distinguishes the first child, so no swaps repeat.
    for k in range(1, len(labels)):
        for a in combinations(labels, k):
            if labels[0] in a:
                b = tuple(x for x in labels if x not in a)
                result.extend(product(trees(a), trees(b)))
    return tuple(result)


def shape(t):
    if isinstance(t, int):
        return "*"
    return "(" + "".join(sorted(map(shape, t))) + ")"


@cache
def orders(t):
    if isinstance(t, int):
        return ((t,),)
    return tuple(o for x in orders(t[0]) for y in orders(t[1]) for o in (x + y, y + x))


@cache
def mask(o):
    return sum(
        1 << k
        for k, (i, j) in enumerate(combinations(LABELS, 2))
        if o.index(i) > o.index(j)
    )


def profile(top, bottom):
    choices = tuple(map(mask, orders(bottom)))
    return tuple(min((mask(o) ^ m).bit_count() for m in choices) for o in orders(top))


def main():
    all_trees = trees(LABELS)
    reps = {shape(t): t for t in all_trees}
    assert len(reps) == 6 and len(all_trees) == 945
    totals = sorted(
        max(sum(profile(top, t)) for t in all_trees) for top in reps.values()
    )
    print("Maximum profile sums over 32 orders:", totals)
    assert totals == [128, 130, 132, 140, 152, 152]

    sums = [0] * 32
    for i, t in enumerate(BLOCK, 1):
        sums = [a + b for a, b in zip(sums, profile(TOP, t))]
        assert min(sums) == 19 * i // 4
    assert sums == [19] * 32

    def part(i):
        return BLOCK[i % 4]

    left = replace(TOP, lambda i: replace(part(i), lambda j: 6 * i + j))
    right = replace(TOP, lambda j: replace(part(j), lambda i: 6 * i + j))
    print("L =", str(left).replace(" ", "") + ";")
    print("R =", str(right).replace(" ", "") + ";")
    print("Matching:", [(i, i) for i in range(36)])

    # Both directions have the same six attachments in the same order.
    scores = [sum(row) for row in zip(*(profile(TOP, part(i)) for i in LABELS))]
    side = min(scores)
    assert side == 28
    answer = comb(6, 2) ** 2 + 2 * side
    assert answer == 281
    print(json.dumps({"interval": [str(answer)] * 2}))


if __name__ == "__main__":
    main()

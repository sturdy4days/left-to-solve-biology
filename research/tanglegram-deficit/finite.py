"""Two-direction table of finite crossing bounds. Python 3.10+, no dependencies.

This uses distributions built by convolution and exact dyadic arithmetic.
All splits and all counts of sibling pairs are included.
"""
from math import gcd, comb
from functools import cache

LIMIT = 64
U = 1 << LIMIT
INF = U*10**6


@cache
def walk(total, doubles):
    """U times the mean absolute signed sum with the specified weights."""
    units = total - 2*doubles
    assert units >= 0 and units+doubles <= LIMIT
    hist = [1]
    for weight in [1]*units + [2]*doubles:
        hist = [a+b for a, b in zip(hist+[0]*weight, [0]*weight+hist)]
    value = sum(m*abs(2*i-total) for i, m in enumerate(hist))
    return value << (LIMIT-units-doubles)


def price(a, b, i, j, z):
    assert 0 <= z <= min(a-2*i, b-2*j)
    size = max(a+b-gcd(a, b)-z, 2*(i+j), a-z+j, b-z+i)
    return walk(size, i+j)


def tables(limit):
    # following[n][h][c] is the least sum of local prices using h
    # opposite cherries and c actual cherries in a tree on n leaves.
    following = [None, [[0]]]
    for n in range(2, limit+1):
        width = n//2+1
        values = [[INF]*width for _ in range(width)]
        for b in range(1, n//2+1):
            a = n-b
            for i, left in enumerate(following[a]):
                for j, right in enumerate(following[b]):
                    # Minimize over child cherry counts once for every z.
                    base = [INF]*width
                    for x, p in enumerate(left):
                        for y, q in enumerate(right):
                            c = x+y+(n == 2)
                            if p+q < base[c]:
                                base[c] = p+q
                    for z in range(min(a-2*i, b-2*j)+1):
                        row = values[i+j+z]
                        extra = price(a, b, i, j, z)
                        for c in range(1, width):
                            if base[c]+extra < row[c]:
                                row[c] = base[c]+extra
        following.append(values)
    return following


def combine(tab):
    return min(max(U*h+tab[h][c], U*c+tab[c][h])
               for h in range(1, len(tab)) for c in range(1, h+1))


def main():
    rows = tables(LIMIT)
    print("n  agreement lower bound (rational)  crossing upper bound")
    expected = {16: 48, 22: 98, 23: 108, 24: 120, 25: 130, 26: 142,
                32: 223, 36: 286, 63: 924, 64: 956}
    for n in range(2, LIMIT+1):
        value = combine(rows[n])
        divisor = gcd(value, U)
        upper = (U*comb(n, 2)-value)//(2*U)
        print(n, f"{value//divisor}/{U//divisor}", upper)
        if n in expected:
            assert upper == expected[n]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Do not disable assertions.")
    main()

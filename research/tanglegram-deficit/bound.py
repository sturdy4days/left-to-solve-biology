"""Finite part of the all-sizes bound. Standard Python, exact integers throughout.

Every entry for an expectation is a lower bound scaled by U. Round down,
including the square roots on the beneficial side of each comparison.
"""
from math import comb, gcd, isqrt
from functools import cache

U = 10**12
C = 1787 * U // 1000
D = 1357 * U // 1000
CUT, END = 64, 1360
INF = 10**6 * U
EXCEPTIONS = {1, 3, 12}


@cache
def walk(a, pairs=0):
    """Weight a, including 'pairs' summands of magnitude two."""
    single = a-2*pairs
    assert single >= 0 and pairs >= 0
    if pairs == 0:
        m = a//2
        return U*a*comb(2*m, m) // 4**m
    value = sum(comb(single, i)*comb(pairs, j)*abs(2*i+4*j-a)
                for i in range(single+1) for j in range(pairs+1))
    return U*value // 2**(single+pairs)


def local(v):
    """Lower bound in terms of variance v, independent of the pair count."""
    if v < 56:
        return min(walk(v-2*k, k) for k in range(v//4+1))
    j = v//8
    # Chord from 8j to 8(j+1) for both terms in the integral argument.
    return 2*walk(2*j)*(16*j+v-8*j)//(16*j)


def small():
    # Right tree with n leaves, h disjoint left sibling pairs fully inside.
    # Charge one at a right cherry. Straddling left cherries are removed
    # from the random sum and their total is credited separately in the proof.
    table = [[], [0]]
    for n in range(2, CUT+1):
        row = [INF]*(n//2+1)
        for b in range(1, n//2+1):
            a = n-b
            s = n-gcd(a, b)
            for i, p in enumerate(table[a]):
                for j, q in enumerate(table[b]):
                    for z in range(min(a-2*i, b-2*j)+1):
                        h = i+j+z
                        cost = walk(max(s-z, 2*(i+j), a-z+j, b-z+i), i+j)
                        candidate = p+q+cost+U*(n == 2)
                        if candidate < row[h]:
                            row[h] = candidate
        assert all(0 <= x < INF for x in row)
        table.append(row)
    return table


def effective(table):
    # Lower bound for (cost - C*n) at effective size t=n+2*h.
    score = [INF]*END
    for n, row in enumerate(table):
        for h, val in enumerate(row):
            t = n+2*h
            if n >= 7:
                assert val + isqrt(t*D*D) >= C*n, (n, h)
            if t <= CUT:
                score[t] = min(score[t], val-C*n)
    lower = [local(v) for v in range(END)]
    equal = lower.copy()
    # Equal effective sizes either have no doubles or force two
    # extra units of variance before the analytic relaxation.
    for v in range(56, END):
        equal[v] = min(walk(v), local(v+2))
    for t in range(CUT+1, END):
        best = INF
        # t = a + b + 2z, a >= b >= 1 and 0 <= z <= b.
        # Here a and b are effective sizes, not the raw leaf counts.
        for a in range((t+3)//4, t):
            lo = max(0, (t-2*a+1)//2)
            hi = min((t-a)//3, (t-a-1)//2)
            for z in range(lo, hi+1):
                b = t-a-2*z
                cost = score[a]+score[b]+(equal[a-z] if b == a else lower[a-z])
                if cost < best:
                    best = cost
        assert -INF < best < INF
        score[t] = best
    return score


def constants():
    # sqrt(2) >= 1.41421, so 2-sqrt(2) <= 0.58579.
    assert 141421**2 <= 2*100000**2
    assert walk(68)**2 * 100000**2 >= 68*(D*58579)**2
    assert all(2*local(v)**2 >= v*U**2 for v in range(272))
    # For v < 272 and a >= 340, sqrt(a/v)+sqrt(a/v-1/2)
    # is at least sqrt(5/4)+sqrt(3/4) > 1.97 > sqrt(2)*1.357.
    assert 111**2 < 12500 and 86**2 < 7500
    assert (197*U)**2 > 2*(100*D)**2
    assert 328*walk(68)**2 > 68*(6*U)**2 and D**2*12 < (11*U//2)**2


def main():
    constants()
    table = small()
    score = effective(table)
    margins = [(score[t]+isqrt(t*D*D), t) for t in range(1, END)]
    assert {t for value, t in margins if value < 0} == EXCEPTIONS
    assert min(margins)[0] >= -U//2
    print("Scale", U)
    print("Effective sizes with a loss", [(t, v) for v, t in margins if v < 0])
    print("Minimum margin and size above the first table", min(margins[CUT:]))
    print("Upper bounds on gamma from the first table alone")
    for n in (16, 18, 19, 20, 21, 22, 23, 24, 25, 26, 32, 36, 48, 63, 64):
        print(n, (comb(n, 2)*U-min(table[n]))//(2*U))
    print("All finite inequalities passed.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Do not disable assertions.")
    main()

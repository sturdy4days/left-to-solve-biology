"""Independent finite controls in the (i, j, e) coordinates of proposal 81."""
from collections import Counter
from functools import cache
from random import Random


@cache
def nbr(p):
    i, j, e = p
    d = 2 * e - 1
    return {(i, j, 1-e), (i+d, j, 1-e), (i, j+d, 1-e)}


def xyz(p):
    i, j, e = p
    return -i, -j, i+j+e


@cache
def rad(p):
    return max(map(abs, xyz(p)))


def rim(d):
    return {p for p in d if not nbr(p) <= d}


def parts(u):
    rest = set(u)
    while rest:
        queue = [rest.pop()]
        for p in queue:
            for q in nbr(p) & rest:
                queue.append(q)
                rest.remove(q)
        yield set(queue)


def check(u):
    boundary = rim(u)
    m = len(boundary)
    assert 6*len(u) <= m*m+6*m
    for r in range(-1, 3):
        q = sum(xyz(p)[0] <= r for p in boundary)
        a = sum(xyz(p)[0] <= r for p in u)
        assert 3*a <= q*q+3*q
    seen = set()
    for d in parts(u):
        w = rim(d)
        assert not seen & w and w <= boundary
        seen |= w
        rings = Counter(map(rad, d))
        b = max(rings)
        paid = len(w)
        count = 0
        for r in sorted(rings):
            count += rings[r]
            q = min(paid, paid+1-2*(b-r))
            assert q >= 0 and 3*count <= q*q+3*q
    assert seen == boundary


def ledger(u):
    bills = Counter()
    for d in parts(u):
        bills[max(map(rad, d))] += len(rim(d))
    rings = Counter(map(rad, u))
    end = max(rings)+3
    slack = [2*n+1-sum(k for b,k in bills.items() if b <= n) for n in range(end)]
    assert min(slack) >= 0
    ok = 0
    for n in range(end):
        if slack[n] != min(slack[n:]):
            continue
        for r in range(n, end):
            x, y = 2*n+1, 2*(r-n)+1
            assert 6*sum(k for b,k in rings.items() if b <= r) <= x*x+6*x+2*y*y+6*y
            ok += 1
    return ok


def main():
    if not __debug__:
        raise RuntimeError("Run without -O")
    origin = (0, 0, 0)
    wave = {origin}
    ball = set()
    for t in range(42):
        assert len(wave) == (3*t if t else 1)
        assert all(sum(map(abs, xyz(p))) == t for p in wave)
        ball |= wave
        wave = set().union(*(nbr(p) for p in wave))-ball
    disks = []
    for r in range(21):
        disks.append({p for p in ball if rad(p) <= r})
        assert len(disks[-1]) == 6*r*(r+1)+1
        check(disks[-1])
    small = sorted(disks[1])
    for mask in range(1 << len(small)):
        check({p for bit,p in enumerate(small) if mask >> bit & 1})
    rng = Random(27)
    for _ in range(180):
        p0 = rng.random()
        check({p for p in sorted(disks[rng.randrange(2, 11)]) if rng.random() <= p0})
    for n in range(1, 20):
        check(disks[n+1]-disks[n-1])
    archipelago = set()
    for a, h in [(2, 14), (5, 44), (12, 106)]:
        archipelago.update((i-h, j+h//2, e) for i,j,e in disks[a])
    check(archipelago)
    times = sorted(sum(map(abs, xyz(p))) for p in rim(archipelago))
    assert all(d >= t for t,d in enumerate(times, 1))
    print("42 graph layers, 21 disks, 8192 subsets, 180 random sets, 19 rings,",
          ledger(archipelago), "slack-minimum/radius pairs checked")


if __name__ == "__main__":
    main()

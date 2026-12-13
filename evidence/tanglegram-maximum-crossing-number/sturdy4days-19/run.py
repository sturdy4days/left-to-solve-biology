"""Crossing numbers on six by eight grids with up to five holes.

Verify all six restricted maxima, ten full crossing distributions and
a larger lower bound at 45 leaves from a five by nine grid.
Written by sturdy4days with Codex (gpt-6.3-astra). CC BY-SA 4.0.
"""

import json
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, combinations_with_replacement, product
from math import comb

import numpy as np

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


@cache
def shapes(n):
    if n == 1:
        return (".",)
    out = []
    for i in range(1, n // 2 + 1):
        for a, b in product(shapes(i), shapes(n - i)):
            if 2 * i < n or a <= b:
                out.append("(" + a + b + ")")
    return tuple(out)


def inside(mask):
    return [j for j in range(mask.bit_length()) if (mask >> j) & 1]


def rect(a, b):
    return sum(1 << (8 * i + j) for i in inside(a) for j in inside(b))


class Top:
    """Unordered binary shape, signs and bottom-up cost data on its leaves."""

    def __init__(self, code):
        self.code = code
        k = code.count(".")
        self.n = k
        self.swaps = []
        self.splits = []
        pos = leaf = 0

        def read():
            nonlocal pos, leaf
            p = pos
            pos += 1
            if code[p] == ".":
                leaf += 1
                return 1 << (leaf - 1)
            assert code[p] == "("
            a = read()
            q = pos
            b = read()
            assert code[pos] == ")"
            if code[p + 1 : q] == code[q:pos]:
                self.swaps.append((a, b))
            pos += 1
            self.splits.append((a, b))
            return a + b

        assert read() == (1 << k) - 1 and pos == len(code)
        self.z = 1 << (k - 2)
        self.sign = np.array(
            [[1 if v >> j & 1 else -1 for j in range(k - 1)] for v in range(self.z)],
            dtype=np.int16,
        )
        self.lower = np.zeros(1 << k, dtype=np.int32)
        self.alt = {}
        for m in range(1, 1 << k):
            if m.bit_count() == 1:
                continue
            splits = []
            a = (m - 1) & m
            while a > m - a:
                b = m - a
                coeff = [
                    (l & a).bit_count() * (r & b).bit_count()
                    - (r & a).bit_count() * (l & b).bit_count()
                    for l, r in self.splits
                ]
                fee = np.abs(self.sign @ np.array(coeff, dtype=np.int16))
                splits.append((a, b, fee))
                a = (a - 1) & m
            assert len(splits) == (1 << (m.bit_count() - 1)) - 1
            self.alt[m] = splits
            self.lower[m] = min(
                self.lower[a] + self.lower[b] + fee.sum() for a, b, fee in splits
            )

    def normal(self, holes):
        """Necessary inequalities for a minimum word in the orbit."""
        valid = np.ones(len(holes), dtype=bool)
        for a, b in self.swaps:
            d = a.bit_count() * (8 if self.n == 6 else 1)
            mask = rect(a, 255) if self.n == 6 else rect(63, a)
            valid &= (holes & mask) >= ((holes >> d) & mask)
        return valid


L = [Top(t) for t in shapes(6)]
R = [Top(t) for t in shapes(8)]
assert (len(L), len(R)) == (6, 23)


def tables(k):
    n = comb(48, k)
    h = np.fromiter(
        (sum(1 << j for j in v) for v in combinations(range(48), k)),
        count=n,
        dtype=np.uint64,
    )
    m = h ^ ((1 << 48) - 1)
    rows = np.array([(m >> (8 * i)) & 255 for i in range(6)], dtype=np.uint8)
    cols = np.array(
        [sum(((row >> j) & 1) << i for i, row in enumerate(rows)) for j in range(8)],
        dtype=np.uint8,
    )
    return h, m, rows, cols


def upper(m, t, u):
    h = np.empty((len(m), 5, 7), dtype=np.int16)

    def amt(a, b):
        return np.bitwise_count(m & rect(a, b)).astype(np.int16)

    for i, (a, b) in enumerate(t.splits):
        for j, (c, d) in enumerate(u.splits):
            h[:, i, j] = amt(a, c) * amt(b, d) - amt(a, d) * amt(b, c)
    return h


def bound(h):
    # Match distinct sign variables to one another.
    z = np.abs(h)
    i = np.arange(len(h))
    total = np.zeros(len(h), dtype=np.int32)
    for _ in range(5):
        j = z.reshape((-1, 35)).argmax(axis=1)
        total += z[i, j // 7, j % 7]
        z[i, j // 7, :] = 0
        z[i, :, j % 7] = 0
    return total


def sift(n, s):
    """Apply necessary conditions, from cheapest to most selective."""
    h, m, rows, cols = tables(48 - n)
    rt = [t.normal(h) for t in L]
    ct = [t.normal(h) for t in R]
    px = (np.bitwise_count(rows) // 2).sum(axis=0, dtype=np.int32)
    py = (np.bitwise_count(cols) // 2).sum(axis=0, dtype=np.int32)
    ux = [u.lower[rows].sum(axis=0, dtype=np.int32) for u in R]
    uy = [4 * t.lower[cols].sum(axis=0, dtype=np.int32) for t in L]
    cnt = [0] * 6
    out = []
    for i, t in enumerate(L):
        for j, u in enumerate(R):
            ids = np.flatnonzero(rt[i] & ct[j])
            cnt[0] += len(ids)
            room = 64 * s - ux[j][ids] - uy[i][ids]
            ids = ids[room >= 0]
            cnt[1] += len(ids)
            if not len(ids):
                continue
            H = upper(m[ids], t, u)
            use = 64 * bound(H) <= 64 * s - ux[j][ids] - uy[i][ids]
            ids = ids[use]
            H = H[use]
            cnt[2] += len(ids)
            if not len(ids):
                continue
            # Maximize over the other sign vector by an l1 norm.
            P1 = np.abs(t.sign @ H).sum(axis=2)
            use = P1.max(axis=1) <= s - px[ids] - py[ids]
            ids = ids[use]
            P1 = P1[use]
            H = H[use]
            cnt[3] += len(ids)
            if not len(ids):
                continue
            P2 = np.abs(H @ u.sign.T).sum(axis=1)
            cx = s - np.maximum(P2 + py[ids, None], (uy[i][ids, None] + 63) // 64)
            cy = s - np.maximum(P1 + px[ids, None], (ux[j][ids, None] + 63) // 64)
            use = (cx.sum(axis=1) >= ux[j][ids]) & (4 * cy.sum(axis=1) >= uy[i][ids])
            ids = ids[use]
            H = H[use]
            cnt[4] += len(ids)
            if not len(ids):
                continue
            # Pair each column sign vector with one of four copies of the rows.
            for off in range(0, len(ids), 10000):
                select = slice(off, off + 10000)
                indices = ids[select]
                P = np.abs(t.sign @ H[select] @ u.sign.T)
                perm = np.arange(len(indices))
                total = np.zeros(len(indices), dtype=np.int32)
                left = np.full((len(indices), 16), 4, dtype=np.int16)
                for a in range(64):
                    b = (P[:, :, a] - 2000 * (left == 0)).argmax(axis=1)
                    total += P[perm, b, a]
                    left[perm, b] -= 1
                assert not left.any()
                use = total <= 64 * s - ux[j][indices] - uy[i][indices]
                cnt[5] += int(use.sum())
                for idx in indices[use]:
                    out.append((i, j, int(m[idx])))
    print("sift", n, s, cnt, flush=True)
    return out


FULL = (1 << 48) - 1


@cache
def automorphisms(t):
    """Each independent swap is applied after the swaps below it."""
    group = [tuple(range(t.n))]
    for a, b in t.swaps:
        p, q = inside(a)[0], inside(b)[0]
        assert q - p == a.bit_count() == b.bit_count()
        group += [v[:p] + v[q : q + q - p] + v[p:q] + v[q + q - p :] for v in group]
    assert len(set(group)) == 1 << len(t.swaps)
    return group


@cache
def canonical(i, j, m):
    """Representative of a template. Minimize the word of vacant cells."""
    holes = [divmod(v, 8) for v in inside(FULL ^ m)]
    word = min(
        sum(1 << (8 * a[x] + b[y]) for x, y in holes)
        for a in automorphisms(L[i])
        for b in automorphisms(R[j])
    )
    return i, j, FULL ^ word


def packing(A):
    """Unique rows, preserving integer dtype and every coordinate."""
    assert A.dtype == np.int16
    return (
        np.unique(np.ascontiguousarray(A).view(np.dtype((np.void, 2 * A.shape[1]))))
        .view(np.int16)
        .reshape(-1, A.shape[1])
    )


@cache
def grafts(t, m):
    """All profiles on a subset, up to safe replacements by smaller ones."""
    if m.bit_count() == 1:
        return np.zeros((1, t.z), dtype=np.int16)
    parts = []
    for a, b, h in t.alt[m]:
        parts.append(
            (grafts(t, a)[:, None, :] + grafts(t, b)[None, :, :] + h).reshape(-1, t.z)
        )
    pool = packing(np.vstack(parts))
    ranks = pool.sum(axis=1).argsort()
    mask = np.ones(len(pool), dtype=bool)
    for k in ranks[:32]:
        if mask[k]:
            mask &= ~np.all(pool >= pool[k], axis=1)
            mask[k] = True
    return pool[mask]


def pairing(P):
    # Uniformly pair 64 words with four copies of the 16 opposite words.
    # Only the checked bijection matters, even if it is suboptimal.
    c = (-P.T).repeat(4, axis=1).tolist()
    n = len(c)
    u = [0] * (n + 1)
    v = [0] * (n + 1)
    p = [0] * (n + 1)
    pred = [0] * (n + 1)
    for i in range(1, n + 1):
        p[0] = i
        j = 0
        slack = [100000] * (n + 1)
        seen = [False] * (n + 1)
        while p[j]:
            seen[j] = True
            a = p[j]
            best = 100000
            for b in range(1, n + 1):
                if seen[b]:
                    continue
                h = c[a - 1][b - 1] - u[a] - v[b]
                if h < slack[b]:
                    slack[b] = h
                    pred[b] = j
                if slack[b] < best or (slack[b] == best and not p[b]):
                    best = slack[b]
                    col = b
            for b in range(n + 1):
                if seen[b]:
                    u[p[b]] += best
                    v[b] -= best
                else:
                    slack[b] -= best
            j = col
        while j:
            p[j] = p[pred[j]]
            j = pred[j]
    assert sorted(p[1:]) == list(range(1, n + 1))
    return -sum(c[a - 1][j] for j, a in enumerate(p[1:]))


def combinations_of(t, blocks, cap, lim):
    """Enumerate feasible profile sums, using floors on remaining blocks."""
    z = t.z
    pools = [grafts(t, m) for m in blocks]
    for _ in range(3):
        lows = [a.min(axis=0) for a in pools]
        fees = [int(t.sum(axis=1).min()) for t in pools]
        slack = lim - sum(fees)
        free = cap - sum(lows)
        if slack < 0 or free.min() < 0:
            return np.empty((0, z), dtype=np.int16)
        new = []
        for a, low, fee in zip(pools, lows, fees):
            b = a[(a.sum(axis=1) <= slack + fee) & np.all(a <= free + low, axis=1)]
            if not len(b):
                return b
            new.append(b)
        if list(map(len, new)) == list(map(len, pools)):
            break
        pools = new
    pools.sort(key=len)
    base = np.zeros((1, z), dtype=np.int16)
    for i, part in enumerate(pools):
        todo = pools[i + 1 :]
        hi = cap - sum(a.min(axis=0) for a in todo)
        s = lim - sum(a.sum(axis=1).min() for a in todo)
        if len(base) * len(part) > 24000000:
            raise RuntimeError("profile pool too large to check")
        pending = []
        block = max(1, 100000 // len(part))
        for k in range(0, len(base), block):
            w = (base[k : k + block, None, :] + part[None, :, :]).reshape(-1, z)
            w = w[w.sum(axis=1) <= s]
            pending.append(w[np.all(w <= hi, axis=1)])
        base = packing(np.vstack(pending))
        if not len(base):
            return base
    return base


def labels(t):
    if isinstance(t, int):
        return (t,)
    assert len(t) == 2
    return labels(t[0]) + labels(t[1])


def substitute(t, replacements):
    if isinstance(t, int):
        return replacements[t]
    return tuple(substitute(v, replacements) for v in t)


def newick(t):
    if isinstance(t, int):
        return str(t)
    return "(" + ",".join(map(newick, t)) + ")"


def layouts(t):
    if isinstance(t, int):
        return [(t,)]
    p, q = map(layouts, t)
    out = [v for a, b in product(p, q) for v in (a + b, b + a)]
    assert len(set(out)) == len(out) == 2 ** (len(labels(t)) - 1)
    return out


def positions(order):
    return {value: k for k, value in enumerate(order)}


def inversions(seq, rank):
    return sum(rank[i] > rank[j] for i, j in combinations(seq, 2))


def side(grafts, orders, bits):
    """Group all within-block choices for each opposite top order."""
    groups = [layouts(graft) for graft in grafts]
    result = []
    for order in orders:
        rank = positions(order)
        total = 0
        multiplicity = 1
        terms = 1
        choice = []
        for options in groups:
            scores = [inversions(x, rank) for x in options]
            best = min(scores)
            total += best
            multiplicity *= scores.count(best)
            choice.append(options[scores.index(best)])
            terms *= sum(1 << (bits * s) for s in scores)
        result.append((total, multiplicity, terms, choice))
    return result


def calculate(name, rows, cols, x, y, minimum, number, output=True):
    assert __debug__
    I, J = range(len(x)), range(len(y))
    assert sorted(labels(rows)) == list(I)
    assert sorted(labels(cols)) == list(J)
    edges = [(i, j) for i in I for j in sorted(labels(x[i]))]
    assert len(edges) == len(set(edges))
    assert edges == sorted((i, j) for j in J for i in labels(y[j]))
    n = len(edges)
    N = comb(n, 2)
    id_of = positions(edges)
    lookupX = [{j: id_of[i, j] for j in labels(x[i])} for i in I]
    lookupY = [{i: id_of[i, j] for i in labels(y[j])} for j in J]
    left = substitute(rows, [substitute(t, m) for t, m in zip(x, lookupX)])
    right = substitute(cols, [substitute(t, m) for t, m in zip(y, lookupY)])
    assert sorted(labels(left)) == sorted(labels(right)) == list(range(n))
    bits = 2 * n - 1
    ro, co = layouts(rows), layouts(cols)
    X = side(x, co, bits)
    Y = side(y, ro, bits)
    ans = N + 1
    ways = 0
    poly = 0
    top = 0
    outside = []
    for ri, r in enumerate(ro):
        uy, wy, py, chosenY = Y[ri]
        for ci, c in enumerate(co):
            ux, wx, px, chosenX = X[ci]
            order = positions(c)
            # Only count pairs from strictly different rows and columns.
            before = [0] * len(y)
            cross = 0
            for i in r:
                for k in labels(x[i]):
                    j = order[k]
                    cross += sum(before[j + 1 :])
                for j in labels(x[i]):
                    before[order[j]] += 1
            assert sum(before) == n
            score = cross + ux + uy
            poly += (px * py) << (bits * cross)
            if score < ans:
                ans = score
                ways = top = 0
                outside = []
                witness = (
                    tuple(id_of[i, j] for i in r for j in chosenX[i]),
                    tuple(id_of[i, j] for j in c for i in chosenY[j]),
                )
            if score == ans:
                ways += wx * wy
                top += 1
                outside.append((cross, ux, uy))
    mask = (1 << bits) - 1
    hist = [(poly >> (bits * k)) & mask for k in range(N + 1)]
    assert poly >> (bits * (N + 1)) == 0
    assert hist == hist[::-1] and sum(hist) == 1 << (2 * n - 2)
    assert ans == minimum and ways == number
    assert hist[ans] == ways and not any(hist[:ans])
    for t, p in zip((left, right), witness):
        # A leaf order is legal iff each subtree gives a single interval.
        rank = positions(p)
        assert sorted(p) == list(range(n))

        def check(u, rank=rank):
            z = [rank[v] for v in labels(u)]
            assert max(z) - min(z) + 1 == len(z)
            if not isinstance(u, int):
                check(u[0])
                check(u[1])

        check(t)
    assert inversions(witness[0], positions(witness[1])) == ans
    d = {
        "name": name,
        "n": n,
        "left": newick(left) + ";",
        "right": newick(right) + ";",
        "matching": [[u, u] for u in range(n)],
        "orders": witness,
        "minimum": ans,
        "minimizing_pairs": ways,
        "optimal_top_pairs": top,
        "breakdown": sorted(set(outside)),
        "histogram": hist[ans : N - ans + 1],
    }
    if output:
        print(json.dumps(d, separators=(",", ":")))
    return d, left, right, hist


def details(i, j, m):
    t, u = L[i], R[j]
    rows = tuple((m >> (8 * h)) & 255 for h in range(6))
    cols = tuple(sum(((r >> k) & 1) << q for q, r in enumerate(rows)) for k in range(8))
    a = int(u.lower[list(rows)].sum())
    b = int(t.lower[list(cols)].sum())
    P = np.abs(t.sign @ upper(np.array([m], dtype=np.uint64), t, u)[0] @ u.sign.T)
    return t, u, rows, cols, a, b, P


def limits(s, i, j, m):
    t, _u, rows, cols, a, b, P = details(i, j, m)
    g = pairing(P)
    if a + 4 * b + g > 64 * s:
        return 0, None
    x0 = sum(h.bit_count() // 2 for h in rows)
    v = np.minimum(s - x0 - P.max(axis=1), s - (P.sum(axis=1) + a + 63) // 64)
    Y = combinations_of(t, cols, v, (64 * s - g - a) // 4)
    if not len(Y):
        return 1, None
    limits = []
    for k in range(0, len(Y), 4096):
        caps = s - (Y[k : k + 4096, :, None] + P).max(axis=1)
        limits.append(caps[(caps.sum(axis=1) >= a) & (caps.min(axis=1) >= x0)])
    CX = packing(np.vstack(limits))
    if not len(CX):
        return 2, None
    ids = []
    for k in (-CX.sum(axis=1)).argsort():
        if not ids or not np.any(np.all(CX[ids] >= CX[k], axis=1)):
            ids.append(int(k))
            assert len(ids) <= 500
    return 3, CX[ids]


def shortlist(u, rows, x, prices):
    pools = [grafts(u, r) for r in rows]
    # Intersect several necessary tests for the same proposed lists.
    for _ in range(4):
        n = [len(A) for A in pools]
        for w in prices:
            scores = [A @ w for A in pools]
            low = [int(v.min()) for v in scores]
            free = int(x @ w) - sum(low)
            if free < 0:
                return []
            pools = [A[v <= a + free] for A, v, a in zip(pools, scores, low)]
        lows = [A.min(axis=0) for A in pools]
        room = x - sum(lows)
        if np.min(room) < 0:
            return []
        pools = [A[np.all(A <= room + z, axis=1)] for A, z in zip(pools, lows)]
        if any(not len(A) for A in pools):
            return []
        if n == [len(A) for A in pools]:
            break
    return sorted(pools, key=len)


def triples(pools, other, x, prices):
    assert len(pools) == len(other) == 3
    cap = x - sum(A.min(axis=0) for A in other)
    first, second, last = pools
    plus = packing((first[:, None, :] + second).reshape(-1, len(x)))
    if len(plus) * len(last) > 8_000_000:
        raise RuntimeError("too many sums")
    lower = [int(x @ w) - sum(int((A @ w).min()) for A in other) for w in prices]
    survivors = []
    for start in range(0, len(plus), 256):
        entries = (plus[start : start + 256, None, :] + last).reshape(-1, len(x))
        entries = entries[np.all(entries <= cap, axis=1)]
        for limit, w in zip(lower, prices):
            entries = entries[entries @ w <= limit]
            if not len(entries):
                break
        survivors.append(entries)
    return packing(np.vstack(survivors))


def possible(pools, x, prices):
    l = triples(pools[:3], pools[3:], x, prices)
    if not len(l):
        return False
    r = triples(pools[3:], pools[:3], x, prices)
    if not len(r):
        return False
    if len(l) > len(r):
        l, r = r, l
    # For each left triple intersect the sets of right triples whose
    # corresponding coordinate lies under its remaining allowance.
    order = (
        len(l) * len(r) * x.astype(np.int64)
        - len(r) * l.sum(axis=0)
        - len(l) * r.sum(axis=0)
    ).argsort()
    avail = []
    for k in order:
        col = {}
        for b in np.unique(x[k] - l[:, k]):
            col[int(b)] = int.from_bytes(
                np.packbits(r[:, k] <= b, bitorder="little").tobytes(), "little"
            )
        avail.append(col)
    mask = (1 << len(r)) - 1
    for limits in (x - l)[:, order]:
        ok = mask
        for val, p in zip(limits, avail):
            ok &= p[int(val)]
            if not ok:
                break
        if ok:
            return True
    return False


# Full five by nine grids. Work directly in minimum crossings.
def map_tree(t, f):
    if isinstance(t, int):
        return f(t)
    return tuple(map_tree(c, f) for c in t)


@cache
def ordered_shapes(n):
    """Unordered shapes, leaves numbered left to right in one reference order."""
    if n == 1:
        return [0]
    out = []
    for i in range(1, n // 2 + 1):
        for j, a in enumerate(ordered_shapes(i)):
            for b in ordered_shapes(n - i)[j if 2 * i == n else 0 :]:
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


def buckets():
    """Fixed partition of 128 coordinates, unrelated to any optimality assumption."""
    groups = defaultdict(list)
    for x in range(128):

        def bit(mask, x=x):
            return (x & mask).bit_count() % 2

        groups[bit(20), bit(65), bit(4 if bit(20) else 5)].append(x)
    return list(groups.values())


def finish(P, label, pats):
    """Split the last 64 pairs. Use coordinate maxima for the unchosen grafts."""
    sizes = np.bincount(label)
    high = np.zeros((len(sizes), 128), dtype=np.int16)
    np.maximum.at(high, label, P)
    choices = [P[label == i] for i in range(len(high))]

    @cache
    def pair(i, j):
        return (choices[i][:, None, :] + choices[j]).reshape(-1, 128)

    for pat in pats:
        a, b, c, d, e = sorted(pat, key=lambda j: sizes[j])
        room = high[c] + high[d] + high[e]
        sol = pair(a, b)
        sol = sol[np.all(sol >= 65 - room, axis=1)]
        for k in (c, d, e):
            if not len(sol):
                break
            room = room - high[k]
            assert len(sol) * len(choices[k]) <= 2_000_000
            sol = (sol[:, None, :] + choices[k]).reshape(-1, 128)
            sol = sol[np.all(sol >= 65 - room, axis=1)]
        if len(sol):
            return True
    return False


def prove_full():
    """Show B(5,9) <= 24 and B(9,5) <= 64."""
    small = [optimize(5, table(5, t).sum(axis=1))[0][-1] for t in ordered_shapes(5)]
    assert small == [20, 20, 22] and 9 * max(small) // 8 == 24
    large = []
    for i, t in enumerate(ordered_shapes(9)):
        A = table(9, t)
        v, score = optimize(9, A.sum(axis=1))
        budget = 5 * v[-1] - 65 * 128
        if budget < 0:
            continue
        large.append((i, v[-1]))
        P = profiles(9, A, v, score, budget)
        if i == 39:
            w = np.array([7 if (j & 21) in (0, 21) else 4 for j in range(128)])
            peak = optimize(9, A @ w)[0][-1]
            assert peak == 8064 and w.sum() == 608
            P = P[(P @ w) + 4 * peak >= 65 * w.sum()]
        groups = buckets()
        C, label, goal = grouped(P, groups, 65)
        pats = coarse(C, 5, goal)
        trace = [len(P), len(C), len(pats)]
        if i == 39:
            for k in (32, 2, 8):
                groups, label, pats = refine(P, groups, label, pats, 65, k)
                trace.append(len(pats))
            assert trace == [6740, 245, 1807, 1719, 21785, 59278]
            assert not finish(P, label, pats)
        else:
            assert i == 45 and trace == [256, 12, 0] and not pats
        print("width 9", i, trace, flush=True)
    assert len(ordered_shapes(9)) == 46 and large == [(39, 1704), (45, 1664)]
    assert comb(5, 2) * comb(9, 2) + 24 + 64 == 448
    print("5x9", 45, 448, flush=True)


TARGET = {43: 402, 44: 428, 45: 445, 46: 467, 47: 485, 48: 519}
COUNTS = {43: 819, 44: 8, 45: 48, 46: 46, 47: 79, 48: 0}
EXAMPLES = (
    (
        "43A",
        ((0, 1), ((2, 3), (4, 5))),
        ((0, 1), ((2, 3), (4, (5, (6, 7))))),
        (
            (((7, 1), 2), (((5, 0), 3), 4)),
            (((6, 0), 2), (5, ((4, 1), 3))),
            (((7, 0), 3), (((5, 1), 2), 4)),
            ((((6, 1), 2), 4), ((5, 0), 3)),
            ((((7, 0), 3), 4), ((5, 1), 2)),
            (((7, (3, 1)), 5), (6, ((4, 0), 2))),
        ),
        (
            ((5, (2, 0)), ((4, 1), 3)),
            ((5, (2, 1)), ((4, 0), 3)),
            ((5, (2, 1)), ((4, 0), 3)),
            (((5, 0), 3), ((4, 1), 2)),
            (((5, 0), 3), ((4, 1), 2)),
            (((5, 1), 3), ((4, 0), 2)),
            ((5, 1), 3),
            ((5, (2, 0)), 4),
        ),
        402,
        339760128,
    ),
    (
        "44A",
        ((0, (1, 2)), (3, (4, 5))),
        (((0, 1), (2, 3)), ((4, 5), (6, 7))),
        (
            (((7, 1), (4, 2)), ((6, 0), (5, 3))),
            ((7, 3), ((6, 2), (5, 1))),
            (((7, 1), (4, 3)), ((6, 2), (5, 0))),
            (((7, 0), (5, 2)), ((6, 1), (4, 3))),
            (((7, 1), (5, 3)), (6, 2)),
            (((7, 0), (5, 3)), ((6, 2), (4, 1))),
        ),
        (
            ((5, 0), (3, 2)),
            ((5, 1), ((4, 0), (3, 2))),
            ((5, 1), ((4, 0), (3, 2))),
            ((5, 1), ((4, 0), (3, 2))),
            ((5, 2), (3, 0)),
            ((5, 2), ((4, 0), (3, 1))),
            ((5, 2), ((4, 0), (3, 1))),
            ((5, 2), ((4, 0), (3, 1))),
        ),
        428,
        33521664,
    ),
    (
        "44B",
        ((0, 1), ((2, 3), (4, 5))),
        (((0, 1), (2, 3)), ((4, 5), (6, 7))),
        (
            (((7, 0), (4, 3)), ((6, 2), (5, 1))),
            (((7, 0), (4, 3)), ((6, 2), (5, 1))),
            ((7, 3), (5, 1)),
            (((7, 0), (4, 3)), ((6, 2), (5, 1))),
            (((7, 0), (5, 2)), ((6, 3), (4, 1))),
            (((7, 0), (5, 2)), ((6, 3), (4, 1))),
        ),
        (
            ((5, 0), (4, (3, 1))),
            ((5, (2, 0)), (4, (3, 1))),
            ((5, 1), (4, (3, 0))),
            ((5, (2, 1)), (4, (3, 0))),
            ((5, (3, 0)), (4, 1)),
            ((5, (3, 0)), ((4, 1), 2)),
            (((5, 1), 3), (4, 0)),
            ((5, (3, 1)), ((4, 0), 2)),
        ),
        428,
        38535168,
    ),
    (
        "45A",
        ((0, 1), ((2, 3), (4, 5))),
        ((0, 1), ((2, 3), ((4, 5), (6, 7)))),
        (
            (((7, 0), 3), (6, ((5, 1), 2))),
            ((7, ((4, 0), 2)), (6, ((5, 1), 3))),
            ((7, ((5, 1), 2)), ((6, 0), 3)),
            ((7, ((4, 1), 3)), (6, ((5, 0), 2))),
            ((7, (5, (3, 0))), ((6, 1), 2)),
            ((7, ((5, 1), 3)), (((6, 0), 2), 4)),
        ),
        (
            ((5, (2, 0)), (4, (3, 1))),
            ((5, (2, 1)), ((4, 0), 3)),
            ((5, (2, 1)), ((4, 0), 3)),
            ((5, (2, 1)), ((4, 0), 3)),
            ((5, 1), 3),
            ((5, (3, 0)), ((4, 1), 2)),
            ((5, (3, 0)), ((4, 1), 2)),
            ((5, (3, 0)), ((4, 1), 2)),
        ),
        445,
        7503872,
    ),
    (
        "45B",
        ((0, 1), (2, (3, 4))),
        ((0, (1, 2)), ((3, (4, 5)), (6, (7, 8)))),
        (
            (((8, 2), 5), (((7, 0), 3), (6, (4, 1)))),
            (((8, (5, 0)), (6, (4, 1))), (7, (3, 2))),
            (((8, 2), 4), (((7, 1), 3), (6, (5, 0)))),
            ((((8, 2), 5), ((6, 0), 3)), (7, (4, 1))),
            ((((8, 0), 3), ((6, 2), 4)), (7, (5, 1))),
        ),
        (
            ((4, 1), (3, (2, 0))),
            ((4, 0), (3, (2, 1))),
            ((4, (2, 0)), (3, 1)),
            (((4, 1), 2), (3, 0)),
            ((4, 1), (3, (2, 0))),
            ((4, 0), (3, (2, 1))),
            ((4, (2, 0)), (3, 1)),
            (((4, 1), 2), (3, 0)),
            ((4, (2, 1)), (3, 0)),
        ),
        448,
        5242880,
    ),
    (
        "46A",
        ((0, (1, 2)), (3, (4, 5))),
        ((0, 1), ((2, 3), ((4, 5), (6, 7)))),
        (
            ((7, ((4, 0), 2)), (6, ((5, 1), 3))),
            ((7, (3, 0)), (6, ((5, 1), 2))),
            ((7, ((4, 1), 3)), (6, ((5, 0), 2))),
            ((7, ((5, 0), 2)), (6, ((4, 1), 3))),
            ((7, ((5, 0), 3)), ((6, 1), 2)),
            ((7, ((5, 1), 3)), (6, ((4, 0), 2))),
        ),
        (
            ((5, 1), ((4, 0), (3, 2))),
            ((5, 1), ((4, 0), (3, 2))),
            ((5, 2), ((4, 0), (3, 1))),
            ((5, 2), ((4, 0), (3, 1))),
            ((5, 0), (3, 2)),
            ((5, 2), ((4, 0), (3, 1))),
            (((5, 1), (3, 0)), (4, 2)),
            (((5, 1), (3, 0)), (4, 2)),
        ),
        467,
        310919168,
    ),
    (
        "46B",
        ((0, (1, 2)), (3, (4, 5))),
        (((0, 1), (2, 3)), ((4, 5), (6, 7))),
        (
            (((7, 0), (4, 2)), ((6, 1), (5, 3))),
            ((7, (5, 1)), ((6, 2), (4, 3))),
            (((7, 1), (4, 2)), ((6, 3), (5, 0))),
            (((7, 3), (4, 0)), ((6, 2), (5, 1))),
            (((7, 3), (5, 2)), ((6, 1), 4)),
            (((7, 1), (4, 3)), ((6, 2), (5, 0))),
        ),
        (
            ((5, 2), (3, 0)),
            ((5, 1), ((4, 0), (3, 2))),
            ((5, 1), ((4, 0), (3, 2))),
            ((5, 1), ((4, 0), (3, 2))),
            ((5, 2), ((4, 0), (3, 1))),
            ((5, 2), ((4, 0), (3, 1))),
            ((5, 2), ((4, 0), (3, 1))),
            ((5, 2), ((4, 0), (3, 1))),
        ),
        467,
        54919168,
    ),
    (
        "47A",
        ((0, 1), ((2, 3), (4, 5))),
        (((0, 1), (2, 3)), ((4, 5), (6, 7))),
        (
            (((7, 1), (4, 2)), ((6, 3), (5, 0))),
            (((7, 0), (5, 2)), ((6, 3), (4, 1))),
            (((7, 2), (4, 3)), ((6, 1), 5)),
            (((7, 1), (5, 2)), ((6, 3), (4, 0))),
            (((7, 0), (5, 3)), ((6, 2), (4, 1))),
            (((7, 1), (5, 3)), ((6, 2), (4, 0))),
        ),
        (
            ((5, (3, 1)), (4, 0)),
            ((5, (2, 0)), (4, (3, 1))),
            ((5, (2, 0)), (4, (3, 1))),
            ((5, (2, 1)), (4, (3, 0))),
            ((5, (3, 0)), (4, (2, 1))),
            ((5, (3, 0)), ((4, 1), 2)),
            ((5, (3, 1)), (4, (2, 0))),
            ((5, (3, 1)), (4, (2, 0))),
        ),
        485,
        226492416,
    ),
    (
        "47B",
        ((0, 1), ((2, 3), (4, 5))),
        ((0, 1), ((2, 3), ((4, 5), (6, 7)))),
        (
            ((7, ((4, 1), 3)), (6, ((5, 0), 2))),
            ((7, ((5, 0), 2)), (6, ((4, 1), 3))),
            ((7, (5, (3, 0))), ((6, 1), 2)),
            ((7, ((5, 1), 2)), (6, ((4, 0), 3))),
            ((7, ((5, 0), 3)), (6, ((4, 1), 2))),
            ((7, ((5, 1), 3)), (6, ((4, 0), 2))),
        ),
        (
            ((5, (2, 0)), (4, (3, 1))),
            ((5, (2, 0)), (4, (3, 1))),
            ((5, (2, 1)), ((4, 0), 3)),
            ((5, (3, 0)), ((4, 1), 2)),
            ((5, (3, 1)), (4, 0)),
            ((5, (3, 0)), ((4, 1), 2)),
            ((5, (3, 1)), ((4, 0), 2)),
            ((5, (3, 1)), ((4, 0), 2)),
        ),
        485,
        503316480,
    ),
    (
        "48A",
        ((0, 1), ((2, 3), (4, 5))),
        (((0, 1), (2, 3)), ((4, 5), (6, 7))),
        (
            (((7, 3), (4, 1)), ((6, 2), (5, 0))),
            (((7, 3), (4, 0)), ((6, 2), (5, 1))),
            (((7, 2), (5, 0)), ((6, 3), (4, 1))),
            (((7, 1), (5, 2)), ((6, 0), (4, 3))),
            (((7, 0), (5, 3)), ((6, 1), (4, 2))),
            (((7, 1), (4, 2)), ((6, 0), (5, 3))),
        ),
        (
            ((5, (2, 1)), (4, (3, 0))),
            ((5, (2, 0)), (4, (3, 1))),
            (((5, 1), 3), ((4, 0), 2)),
            (((5, 0), 3), ((4, 1), 2)),
            ((5, (2, 1)), (4, (3, 0))),
            ((5, (2, 0)), (4, (3, 1))),
            (((5, 1), 3), ((4, 0), 2)),
            (((5, 0), 3), ((4, 1), 2)),
        ),
        519,
        201326592,
    ),
)

# Sparse, nonnegative weights. Checked directly in the proof.
PRICES = {
    43: [
        {16: 7, 23: 1, 24: 7, 31: 1, 48: 7, 50: 1, 56: 7, 58: 1},
        {1: 5, 2: 3, 28: 35, 29: 32, 31: 5, 34: 35, 35: 35, 50: 5, 51: 5},
        {31: 1, 32: 1},
        {0: 7, 1: 1, 30: 1, 32: 1, 33: 7, 63: 1},
        {
            0: 12,
            1: 12,
            2: 12,
            3: 12,
            16: 6,
            17: 6,
            18: 6,
            19: 6,
            24: 2,
            29: 2,
            30: 2,
            31: 2,
            33: 9,
            34: 9,
            56: 9,
            57: 11,
            58: 11,
            59: 11,
            60: 11,
            63: 9,
        },
        {
            4: 1,
            5: 2,
            6: 1,
            7: 2,
            20: 2,
            21: 1,
            22: 2,
            23: 1,
            38: 3,
            40: 1,
            42: 1,
            56: 2,
            58: 2,
            59: 3,
        },
        {16: 1, 18: 1, 25: 1, 27: 1, 35: 1, 40: 1, 42: 1, 62: 1},
        {20: 1, 21: 1, 30: 1, 31: 1, 35: 1, 40: 1, 41: 1, 61: 1},
        {13: 1, 27: 1, 51: 1, 58: 1},
        {
            0: 10,
            5: 2,
            9: 2,
            13: 5,
            14: 7,
            20: 4,
            28: 1,
            29: 2,
            32: 13,
            34: 6,
            55: 4,
            61: 10,
        },
    ],
    44: [{36: 1, 59: 1}, {0: 1, 2: 1, 7: 1, 12: 1, 16: 1, 18: 1, 49: 1, 58: 1}],
    45: [
        {
            4: 15,
            5: 11,
            12: 1,
            13: 1,
            14: 12,
            15: 16,
            20: 10,
            21: 10,
            22: 10,
            23: 10,
            28: 4,
            29: 4,
            30: 4,
            31: 4,
            38: 26,
            40: 15,
            41: 15,
            42: 4,
            56: 26,
            58: 15,
            59: 11,
        },
        {
            4: 2,
            13: 3,
            14: 3,
            20: 1,
            21: 1,
            22: 1,
            23: 1,
            28: 1,
            29: 1,
            30: 1,
            31: 1,
            35: 3,
            40: 3,
            41: 3,
            42: 3,
            52: 1,
            63: 3,
        },
        {
            8: 31753,
            9: 39780,
            10: 23532,
            11: 24745,
            12: 30343,
            13: 34072,
            14: 29384,
            15: 27790,
            28: 4301,
            29: 4301,
            32: 29566,
            35: 9160,
            36: 33269,
            37: 5195,
            38: 9160,
            42: 13233,
            43: 14236,
            47: 22130,
            48: 17278,
            49: 20685,
            53: 38556,
            58: 7642,
            59: 16612,
            62: 9165,
            63: 4114,
        },
        {
            16: 26881,
            18: 5440,
            19: 28356,
            20: 17506,
            21: 17795,
            22: 27199,
            23: 434,
            25: 34578,
            27: 28356,
            28: 35909,
            29: 6221,
            30: 11487,
            31: 9838,
            32: 25926,
            37: 27778,
            41: 27778,
            44: 26736,
            45: 579,
            47: 2315,
            49: 16638,
            50: 21759,
            53: 6366,
            55: 27922,
            56: 7089,
            58: 27199,
            62: 15712,
            63: 16204,
        },
        {
            2: 14610,
            4: 24351,
            6: 34091,
            10: 37338,
            12: 11364,
            14: 14610,
            18: 12987,
            22: 42208,
            28: 3247,
            30: 55195,
            34: 6494,
            36: 16234,
            38: 29221,
            44: 22727,
            46: 22727,
            48: 21104,
            50: 12987,
            54: 51948,
            56: 24351,
            62: 42208,
        },
        {
            9: 51282,
            10: 51282,
            12: 51282,
            15: 51282,
            24: 22970,
            27: 22970,
            29: 22970,
            30: 22970,
            40: 46474,
            41: 18162,
            43: 28312,
            45: 28312,
            46: 46474,
            47: 18162,
            58: 4274,
            59: 4274,
            60: 4274,
            61: 4274,
        },
        {
            17: 3,
            18: 5,
            19: 2,
            20: 5,
            21: 2,
            23: 3,
            24: 5,
            27: 5,
            29: 5,
            30: 5,
            50: 4,
            51: 4,
            52: 4,
            53: 4,
            58: 4,
            59: 4,
            60: 4,
            61: 4,
        },
        {
            0: 28207,
            2: 27037,
            4: 4038,
            6: 2048,
            8: 31250,
            10: 32420,
            12: 5208,
            14: 878,
            16: 1112,
            18: 52551,
            24: 56765,
            26: 8485,
            32: 49450,
            42: 52610,
            44: 11587,
            46: 5267,
            48: 33298,
            50: 23291,
            54: 13167,
            56: 25398,
            58: 32245,
            60: 3687,
        },
        {10: 1, 16: 1, 18: 1, 24: 1, 32: 1, 34: 1, 40: 1, 58: 1},
    ],
    46: [
        {41: 1, 54: 1},
        {0: 1, 2: 1, 7: 1, 12: 1, 16: 1, 18: 1, 49: 1, 58: 1},
        {
            4: 2,
            13: 3,
            14: 3,
            20: 1,
            21: 1,
            22: 1,
            23: 1,
            28: 1,
            29: 1,
            30: 1,
            31: 1,
            35: 3,
            40: 3,
            41: 3,
            42: 3,
            52: 1,
            63: 3,
        },
        {
            9: 51282,
            10: 51282,
            12: 51282,
            15: 51282,
            24: 22970,
            27: 22970,
            29: 22970,
            30: 22970,
            40: 46474,
            41: 18162,
            43: 28312,
            45: 28312,
            46: 46474,
            47: 18162,
            58: 4274,
            59: 4274,
            60: 4274,
            61: 4274,
        },
        {10: 1, 16: 1, 18: 1, 24: 1, 32: 1, 34: 1, 40: 1, 58: 1},
    ],
    47: [
        {5: 2, 14: 1, 15: 1, 20: 1, 21: 1, 22: 2, 38: 2, 40: 2, 56: 2, 59: 2},
        {
            4: 2,
            13: 3,
            14: 3,
            20: 1,
            21: 1,
            22: 1,
            23: 1,
            28: 1,
            29: 1,
            30: 1,
            31: 1,
            35: 3,
            40: 3,
            41: 3,
            42: 3,
            52: 1,
            63: 3,
        },
        {
            4: 2,
            13: 3,
            14: 3,
            20: 1,
            21: 1,
            22: 1,
            23: 1,
            28: 1,
            29: 1,
            30: 1,
            31: 1,
            35: 3,
            40: 3,
            41: 3,
            42: 3,
            52: 1,
            63: 3,
        },
        {
            8: 28324,
            9: 32654,
            10: 38390,
            11: 31250,
            12: 34176,
            13: 29846,
            14: 24110,
            15: 31250,
            32: 17556,
            35: 4331,
            36: 26802,
            37: 38272,
            38: 7140,
            41: 6086,
            42: 11002,
            43: 13811,
            48: 18141,
            49: 18141,
            50: 16005,
            51: 4857,
            55: 12553,
            58: 7520,
            59: 20073,
            62: 20833,
            63: 6876,
        },
        {
            16: 27676,
            17: 514,
            18: 24197,
            19: 9758,
            20: 16137,
            21: 17809,
            22: 28182,
            25: 28039,
            26: 7883,
            27: 25649,
            28: 18686,
            29: 16137,
            30: 2238,
            31: 27093,
            32: 30259,
            36: 60,
            37: 28424,
            38: 3273,
            41: 29231,
            42: 2056,
            44: 26610,
            47: 5087,
            49: 4845,
            50: 6122,
            51: 20561,
            55: 31455,
            56: 5571,
            58: 21106,
            59: 5397,
            62: 29943,
        },
        {
            6: 42254,
            10: 27540,
            14: 42254,
            18: 18989,
            22: 59482,
            24: 8551,
            30: 50931,
            32: 15594,
            34: 8929,
            38: 32319,
            40: 13959,
            42: 377,
            46: 40870,
            48: 6916,
            50: 4653,
            53: 6665,
            54: 54200,
            58: 4653,
            61: 6665,
            62: 54200,
        },
        {
            9: 18,
            10: 18,
            12: 18,
            15: 18,
            40: 18,
            43: 1,
            44: 1,
            47: 18,
            50: 1,
            51: 1,
            52: 1,
            53: 1,
        },
        {
            17: 3,
            18: 5,
            19: 2,
            20: 5,
            21: 2,
            23: 3,
            24: 5,
            27: 5,
            29: 5,
            30: 5,
            50: 4,
            51: 4,
            52: 4,
            53: 4,
            58: 4,
            59: 4,
            60: 4,
            61: 4,
        },
        {
            0: 32037,
            2: 32037,
            4: 410,
            6: 410,
            8: 34690,
            10: 34690,
            12: 410,
            14: 410,
            18: 52801,
            20: 9958,
            24: 47494,
            26: 1313,
            30: 3338,
            32: 52801,
            36: 12612,
            38: 2654,
            42: 46181,
            46: 16579,
            48: 27139,
            50: 27139,
            56: 32447,
            58: 32447,
        },
        {10: 1, 16: 1, 18: 1, 24: 1, 32: 1, 34: 1, 40: 1, 58: 1},
    ],
    48: [],
}
JOINT = {
    (3, 22, 281470681743359): [
        (2, 16, 2),
        (2, 24, 2),
        (3, 10, 1),
        (3, 58, 1),
        (6, 50, 1),
        (7, 50, 1),
        (10, 2, 2),
        (10, 10, 1),
        (11, 40, 2),
        (11, 58, 1),
        (12, 32, 2),
    ],
    (3, 22, 281474959933439): [
        (4, 8, 6),
        (4, 18, 3),
        (4, 56, 5),
        (5, 0, 1),
        (5, 40, 3),
        (5, 48, 2),
        (5, 58, 8),
        (6, 18, 5),
        (6, 42, 8),
        (6, 50, 1),
        (7, 2, 5),
        (7, 16, 7),
        (7, 26, 1),
        (7, 42, 1),
        (12, 32, 4),
        (13, 2, 4),
        (14, 32, 4),
        (15, 24, 4),
    ],
}


def excludes_joint(key, s):
    # A sum of inequalities with these weights has independent block costs.
    t, u, rows, cols, _, _, P = details(*key)
    w = np.zeros((16, 64), dtype=np.int64)
    for i, j, b in JOINT[key]:
        assert 0 <= i < 16 and 0 <= j < 64 and 0 < b <= 100
        w[i, j] += b
    assert 0 < w.sum() <= 100
    low = (w * P).sum()
    low += sum((grafts(u, r) @ w.sum(axis=0)).min() for r in rows)
    low += sum((grafts(t, c) @ w.sum(axis=1)).min() for c in cols)
    print("joint", key, int(low), s * int(w.sum()), flush=True)
    return low > s * w.sum()


def prove(n):
    s = comb(n, 2) - 2 * (TARGET[n] + 1)
    prices = np.array(
        [[1] * 64] + [[w.get(i, 0) for i in range(64)] for w in PRICES[n]],
        dtype=np.int64,
    )
    assert (
        np.all(prices >= 0)
        and np.all(prices <= 10**6)
        and prices.sum(axis=1).max() <= 10**6
    )
    keys = sorted({canonical(*v) for v in sift(n, s)})
    assert len(keys) == COUNTS[n]
    tally = [0] * 5
    tested = joins = 0
    for key in keys:
        if key in JOINT:
            assert excludes_joint(key, s)
            tally[4] += 1
            continue
        state, caps = limits(s, *key)
        assert 0 <= state <= 3
        tally[state] += 1
        if caps is None:
            assert state < 3
            continue
        _, u, rows, *_ = details(*key)
        for x in caps:
            tested += 1
            pools = shortlist(u, rows, x, prices)
            if pools:
                joins += 1
                assert not possible(pools, x, prices)
    print(
        "6x8",
        n,
        TARGET[n],
        "keys",
        len(keys),
        "stages",
        tally,
        "caps",
        tested,
        "joins",
        joins,
        flush=True,
    )


def main():
    hit = set()
    for args in EXAMPLES:
        name, _rows, cols, x, y, minimum, _count = args
        record, *_ = calculate(*args)
        n = record["n"]
        assert name[:2] == str(n)
        if name == "45B":
            assert (len(x), len(y), minimum) == (5, 9, 448)
        else:
            assert (len(x), len(y), minimum) == (6, 8, TARGET[n])
            hit.add(n)
        if name == "43A":
            # Recut the same example as a seven by seven table.
            assert labels(cols)[-2:] == (6, 7) and cols[1][1][1][1] == (6, 7)
            blocks = x[:5] + x[5]
            assert len(blocks) == 7 and all(
                len({min(j, 6) for j in labels(b)}) == len(labels(b)) for b in blocks
            )
    assert hit == set(TARGET)
    for n in TARGET:
        prove(n)
    prove_full()
    print(json.dumps({"interval": [str(TARGET[43])] * 2}))


if __name__ == "__main__":
    main()

"""Exact crossing number of a digital tanglegram on 65536 leaves.
sturdy4days with Codex, gpt-6.3-astra. See README.md for proofs and credit.
"""

import json
from base64 import b64encode
from math import comb, isqrt
from zlib import compress

import numpy as np

D = 16
N = 1 << D
# Distinct points of F_2^10. The first eleven form an affine basis.
POINTS = (
    0,
    1,
    2,
    4,
    8,
    16,
    32,
    64,
    128,
    256,
    512,
    905,
    492,
    442,
    248,
    203,
    534,
    552,
    688,
    879,
    141,
    162,
    387,
    212,
    759,
    993,
    65,
    767,
    106,
    346,
    922,
    916,
)


def spectrum(n, k):
    """Integer Walsh coefficient of the absolute sum of n signs."""
    return sum(
        (-1) ** j * comb(k, j) * comb(n - k, i) * abs(n - 2 * (i + j))
        for j in range(k + 1)
        for i in range(n - k + 1)
    )


def score(n, masks, x):
    return sum(abs(n - 2 * (x ^ v).bit_count()) for v in masks)


def block16():
    def syndrome(x):
        a = 0
        for i in range(16):
            if (x >> i) & 1:
                a ^= i
        return a

    masks = [v for v in range(0, 1 << 16, 2) if syndrome(v) == 0]
    # One representative per coset, allowing a global sign reversal.
    reps = [0] + [1 << i for i in range(1, 16)]
    values = [score(16, masks, x) for x in reps]
    assert values == [6360] + [6440] * 15
    return masks, 2, max(values)


def block32():
    p = POINTS
    assert len(p) == len(set(p)) == 32 and min(p) == 0 and max(p) < 1024
    assert p[:11] == (0,) + tuple(1 << j for j in range(10))
    masks = [
        sum(((a & y).bit_count() % 2) << i for i, a in enumerate(p))
        for y in range(1024)
    ]
    # A dual word has even weight and its selected points XOR to zero.
    # Given its final 21 bits, the first 11 are forced.
    m = 1 << 21
    xors = np.zeros(m, dtype=np.uint16)
    for k, v in enumerate(p[11:]):
        xors[1 << k : 2 << k] = xors[: 1 << k] ^ v
    weight = np.bitwise_count(np.arange(m, dtype=np.uint32)) + np.bitwise_count(xors)
    weight += weight & 1
    assert weight.max() <= 32
    vals = np.array([spectrum(32, w) for w in range(33)], dtype=np.int64)[weight]
    # The full absolute intermediate bound is 2^21 * 32 * 2^32 = 2^58.
    h = 1
    while h < m:
        a = vals.reshape(-1, 2, h)
        left = a[:, 0, :].copy()
        a[:, 0, :] += a[:, 1, :]
        a[:, 1, :] = left - a[:, 1, :]
        h *= 2
    assert np.all(vals % (1 << 22) == 0)
    vals >>= 22
    x = int(vals.argmax()) << 11
    upper = int(vals.max())
    assert score(32, masks, x) == upper
    return masks, x, upper


def block64():
    # In copy j, reverse exactly rows 2j and 2j+1.
    f = [sum(((i & y).bit_count() % 2) << i for i in range(64)) for y in range(64)]
    changes = [3 << (2 * j) for j in range(8)]
    assert all(v.bit_count() == 2 for v in changes)
    assert sum(changes).bit_count() == 16
    columns = [v ^ w for w in changes for v in f]
    signs = sum((((i & 7) & (i >> 3)).bit_count() % 2) << i for i in range(64))
    assert all(abs(64 - 2 * (signs ^ v).bit_count()) == 8 for v in f)
    # The disjoint-pair lemma in the README gives the upper bound.
    return columns, signs, len(changes) * 8 * (64 - 4)


def block128():
    # Base circulants and a regular Hadamard factor of order 16.
    rows = []
    for i in range(128):
        u, k = divmod(i, 16)
        row = []
        for minus in ((0, 1, 3), (0, 4)):
            for v in range(8):
                for h in range(16):
                    neg = ((u - v) % 8 in minus) ^ (k % 4 == h % 4) ^ (k // 4 == h // 4)
                    row.append(-1 if neg else 1)
        rows.append(row)
    # Check the complete weighted Gram identity, using Python integers.
    for i, r in enumerate(rows):
        for j in range(i + 1):
            w = sum(
                (2 if k < 128 else 1) * a * b
                for k, (a, b) in enumerate(zip(r, rows[j]))
            )
            assert w == (384 if i == j else 0)
    cols = [sum((x < 0) << i for i, x in enumerate(col)) for col in zip(*rows)]
    bound = 384 * 128 * (128 // 2 + 128)
    assert isqrt(bound) ** 2 == bound
    return cols, 0, isqrt(bound)


def layer(r):
    b = (N // 2) // r
    if r <= 8:
        cols = [j % (1 << (r - 1)) for j in range(b)]
        mask = 0
        best = max(score(r, cols, k) for k in range(1 << r))
    else:
        cols, mask, best = {16: block16, 32: block32, 64: block64, 128: block128}[r]()
    assert len(cols) == b and all(0 <= z < (1 << r) for z in cols)
    signs = [(mask >> i) & 1 for i in range(r)]
    fields = [r - 2 * (mask ^ x).bit_count() for x in cols]
    assert sum(map(abs, fields)) == best
    return cols, signs, [int(w < 0) for w in fields], best


def tree(lo, hi):
    if hi - lo == 1:
        return str(lo)
    mid = (lo + hi) // 2
    return "(" + tree(lo, mid) + "," + tree(mid, hi) + ")"


def inversions(p):
    # Count earlier values greater than the current one.
    n = len(p)
    seen = [0] * (n + 1)
    ans = 0
    for i, y in enumerate(p):
        u = y + 1
        ans += i
        while u:
            ans -= seen[u]
            u &= u - 1
        u = y + 1
        while u <= n:
            seen[u] += 1
            u += u & (-u)
    return ans


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    blocks = [layer(1 << k) for k in range(D // 2)]
    # Build the right leaf from the low left bit up.
    matching = []
    for x in range(N):
        y = 0
        for t in range(D):
            k = D - t - 1
            u = x >> (t + 1)
            i, j = (u, y) if k < t else (y, u)
            columns = blocks[min(k, t)][0]
            y = y * 2 + (((x >> t) ^ (columns[j] >> i)) & 1)
        matching.append(y)
    assert sorted(matching) == list(range(N))
    # Verify every complementary box on actual leaf data and recover its sign.
    for k in range(D):
        t = D - k - 1
        cols = blocks[min(k, t)][0]
        visits = bytearray(N // 2)
        for x, y in enumerate(matching):
            u, v = x >> (t + 1), y >> (k + 1)
            i, j = (u, v) if k < t else (v, u)
            a, b = (x >> t) & 1, (y >> k) & 1
            assert (a ^ b) == ((cols[j] >> i) & 1)
            visits[(u << t) + v] |= 1 << a
        assert visits.count(3) == N // 2
    # Build the two leaf orderings using the optimal signs, then check directly.
    left = [None] * D
    right = [None] * D
    for k, (_, s, t, _) in enumerate(blocks):
        left[k] = right[k] = s
        left[D - 1 - k] = right[D - 1 - k] = t
    assert all(len(row) == 1 << k for k, row in enumerate(left))

    def position(leaf, flips):
        a = 0
        for k in range(D):
            shift = D - 1 - k
            a = (a << 1) + (((leaf >> shift) & 1) ^ flips[k][leaf >> (shift + 1)])
        return a

    perm = [-1] * N
    for x, y in enumerate(matching):
        perm[position(x, left)] = position(y, right)
    assert sorted(perm) == list(range(N))
    scores = [b[3] for b in blocks]
    value = N * (N - 1) // 4 - sum(scores)
    assert inversions(perm) == value
    newick = tree(0, N) + ";"
    data = {"L": newick, "R": newick, "matching": list(enumerate(matching))}
    encoded = b64encode(compress(json.dumps(data, separators=(",", ":")).encode(), 9))
    assert len(encoded) < 999000
    print(encoded.decode("ascii"))
    print("Layer maxima", scores + scores[::-1])
    print(json.dumps({"interval": [str(value), str(value)]}))


if __name__ == "__main__":
    main()

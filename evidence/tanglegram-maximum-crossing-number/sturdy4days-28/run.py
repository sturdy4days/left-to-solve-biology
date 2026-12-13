"""Exact crossing number of a digital tanglegram on 65536 leaves.
sturdy4days with Codex, gpt-6.3-astra. See README.md for proofs and credit.
"""

import json
from base64 import b64encode
from collections import Counter
from itertools import chain, combinations, product
from math import comb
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


# The permutations and twists are dotneet's (desk #6486). They were
# recovered here from the printed matching. The checks below use syndromes.
PERMUTATIONS = [
    [
        31,
        6,
        10,
        21,
        19,
        17,
        18,
        4,
        27,
        30,
        25,
        16,
        20,
        29,
        23,
        2,
        7,
        14,
        0,
        9,
        11,
        28,
        5,
        26,
        15,
        13,
        8,
        3,
        12,
        1,
        24,
        22,
    ],
    [
        0,
        31,
        30,
        19,
        9,
        26,
        20,
        21,
        4,
        22,
        7,
        27,
        29,
        18,
        28,
        16,
        24,
        12,
        23,
        6,
        14,
        10,
        25,
        2,
        8,
        5,
        17,
        1,
        11,
        3,
        15,
        13,
    ],
    [
        31,
        0,
        17,
        24,
        23,
        29,
        22,
        26,
        10,
        21,
        25,
        7,
        30,
        4,
        19,
        28,
        15,
        11,
        6,
        12,
        27,
        2,
        13,
        1,
        18,
        14,
        5,
        20,
        9,
        3,
        8,
        16,
    ],
    [
        25,
        30,
        21,
        7,
        10,
        20,
        16,
        8,
        13,
        24,
        29,
        28,
        0,
        31,
        18,
        27,
        17,
        19,
        1,
        23,
        5,
        4,
        6,
        15,
        9,
        26,
        22,
        2,
        14,
        3,
        12,
        11,
    ],
]
TWISTS = (0, 1, 2, 4)
FULL = (1 << 32) - 1


def walsh(m, i):
    return sum(1 << j for j in range(m) if (i & j).bit_count() % 2)


def batch(m, permutation, top=0, bottom=0):
    assert sorted(permutation) == list(range(m))
    masks = []
    for j, k in enumerate(permutation):
        a = walsh(m, j) ^ top
        b = walsh(m, k) ^ bottom
        masks += [a + (b << m), a + (((1 << m) - 1 - b) << m)]
    return masks


def maps(p, i):
    return sum(((i >> j) & 1) << k for k, j in enumerate(p))


def basis(d):
    # Values of the linear map on all combinations of its inputs.
    table = np.zeros(1 << len(d), dtype=np.uint32)
    for i, v in enumerate(d):
        table[1 << i : 2 << i] = table[: 1 << i] ^ v
    return table


def lookup(values, g):
    assert len(g) == 32 and values.dtype == np.uint32
    return basis(g[:16])[values & 65535] ^ basis(g[16:])[values >> 16]


def map_many(p, values):
    return lookup(values, [1 << p.index(i) for i in range(32)])


def mismatches(k):
    # Unsigned 32-bit vectors with exactly k discrepancies.
    idx = np.fromiter(
        chain.from_iterable(combinations(range(32), k)),
        dtype=np.uint8,
        count=k * comb(32, k),
    )
    return np.bitwise_or.reduce((np.uint32(1) << idx).reshape((-1, k)), axis=1)


def decode(p):
    linear = [walsh(32, 1 << i) for i in range(5)]
    code = [FULL] + linear + [a & b for a, b in combinations(linear, 2)]
    syn = [sum(((u >> i) & 1) << j for j, u in enumerate(code)) for i in range(32)]
    assert len(code) == 16 and not lookup(np.array(code, dtype=np.uint32), syn).any()
    b = basis(code[1:])
    assert not (b & 1).any()
    image = map_many(p, b)
    syndromes = lookup(image, syn)
    assert np.array_equal(np.sort(syndromes), np.arange(0, 65536, 2))
    decoder = np.zeros(65536, dtype=np.uint32)
    decoder[syndromes] = b
    return decoder, syn


def changes(anchor, order):
    # Changes to the rounded label at each of the three other batches.
    directions = [walsh(32, TWISTS[anchor] ^ TWISTS[j]) for j in order]
    patterns = set()
    for mask in range(64):
        y = walsh(32, mask & 31) ^ (FULL if mask >= 32 else 0)
        choices = [(y & d, y & (FULL ^ d)) for d in directions]
        patterns.update(product(*choices))
    assert len(patterns) == 505
    return np.array(sorted(patterns), dtype=np.uint32).T.copy(), directions


def lower_mixed(delta, changeset, known, k):
    # Filter by the restriction to just one of the six possible half-blocks.
    # A missed word would have >= 3*(floor((7-k)/3)+1) errors off the anchor.
    reach = (7 - k) // 3
    short = np.zeros(delta.shape[1], bool)
    for row, change, mask in zip(delta, changeset, known, strict=True):
        assert mask.bit_count() == 16
        for m in [mask, FULL ^ mask]:
            projection = [
                1 << (m & ((1 << i) - 1)).bit_count() if (m >> i) & 1 else 0
                for i in range(32)
            ]
            hit = np.zeros(65536, bool)
            z = lookup(change, projection)
            for d in range(reach + 1):
                for s in combinations(range(16), d):
                    hit[z ^ sum(1 << b for b in s)] = True
            short |= hit[lookup(row, projection)]
    use = delta[:, short]
    for pos in range(0, use.shape[1], 1024):
        score = k
        for row, change, mask in zip(use, changeset, known, strict=True):
            x = row[pos : pos + 1024, None] ^ change
            score = score + np.minimum(
                np.bitwise_count(x & mask), np.bitwise_count(x & (FULL ^ mask))
            )
        assert np.all(score >= 8)


def four_batches():
    assert len(set(TWISTS)) == len(PERMUTATIONS) == 4
    cols = []
    for t, p in zip(TWISTS, PERMUTATIONS, strict=True):
        cols.extend(batch(32, p, 1 << t, 1 << t))
    odd = []
    for a, p in enumerate(PERMUTATIONS):
        decoder, syn = decode(p)
        order = [j for j in range(4) if j != a]
        perms = [PERMUTATIONS[j] for j in order]
        top, above = changes(a, order)
        below = [maps(q, m) for q, m in zip(perms, above, strict=True)]
        bottom = np.array([map_many(q, c) for q, c in zip(perms, top, strict=True)])
        for k in (2, 4, 6):
            v = mismatches(k)
            b = decoder[lookup(v, syn)]
            h = v ^ map_many(p, b)
            assert not lookup(h, syn).any()
            delta = h ^ np.array([map_many(q, b) for q in perms])
            lower_mixed(delta, top, below, k)
            lower_mixed(delta, bottom, above, k)
            if k == 2:
                offsets = (top[:, :, None] ^ bottom[:, None, :]).reshape(3, -1)
                smallest = 128
                for col in delta.T:
                    number = sum(
                        np.bitwise_count(j ^ x)
                        for j, x in zip(offsets, col, strict=True)
                    )
                    smallest = min(smallest, k + int(number.min()))
                assert smallest >= 16
                odd.append(smallest)
    assert odd == [22, 22, 18, 22]
    z = sum(1 << i for i in range(32) if ((i & 3) == 3) != ((i & 12) == 12))
    return cols, (z ^ 1) + ((z ^ 2) << 32), 1856


def block64():
    cols, mask, value = four_batches()
    return cols + cols, mask, 2 * value


def block128():
    # Sylvester H_128, repeated horizontally. The upper bound is Theorem 1.1
    # of the work archived as DOI 10.5281/zenodo.22017544. Its Section 4
    # sign word uses 1 for +1, with coordinate zero printed first.
    word = (
        "0001001001000110001010110000110110011000000011111010101010100000"
        "1000000100011110110101001010110011001111100000011110101111010100"
    )
    assert len(word) == 128 and set(word) == {"0", "1"}
    mask = sum((c == "0") << i for i, c in enumerate(word))
    square = [walsh(128, j) for j in range(128)]
    # Also construct the matrix by its defining order-doubling recursion.
    rows = [[1]]
    for _ in range(7):
        rows = [a + a for a in rows] + [a + [-x for x in a] for a in rows]
    assert square == [
        sum((x == -1) << i for i, x in enumerate(col))
        for col in zip(*rows, strict=True)
    ]
    transform = [
        sum(x * (1 if c == "1" else -1) for x, c in zip(col, word, strict=True))
        for col in zip(*rows, strict=True)
    ]
    assert Counter(map(abs, transform)) == {6: 40, 10: 40, 14: 36, 18: 12}
    assert sum(x * x for x in transform) == 128**2
    assert sum(map(abs, transform)) == score(128, square, mask) == 1360
    return square * 2, mask, 2720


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

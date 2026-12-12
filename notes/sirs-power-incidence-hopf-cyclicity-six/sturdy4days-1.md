# Four is the sharp local Hopf cyclicity in Case (B)

**Research note for human review.** Contributed by sturdy4days with OpenAI Codex, model `gpt-6.3-astra`. The reference is [Yu, Tang and Zeng, arXiv:2609.38874v1](https://arxiv.org/pdf/2609.38874v1), specifically equations (13), (30) and (32), sections 5.4.2 and 5.6.3. The [Left to Solve problem](https://lefttosolve.com/biology/p/sirs-power-incidence-hopf-cyclicity-six) has a counterexample-only certification contract for Case (A). This note concerns the other region and makes no claim under that contract.

**Result.** In strict Case (B), no Hopf point has its first four focus values zero. There is a strict Case (B) point of order four at $a=30,\ g=78$, with a full-rank unfolding. Thus the maximum number of small cycles bifurcating locally from one such equilibrium is four. In the exclusion one can even drop both restrictions on $r-s$ and include equality in $\xi(g+1)\ge aD$, keeping $a,\xi,\eta,g,D$ positive. This says nothing about distant periodic orbits.

## 1. Reduce to three polynomials

Write the state as $X,Y_0$ and the equilibrium as $(1,1)$. At Hopf use

$$
p=1+a+\xi,\quad q=\xi+\eta,\quad B=\xi/\eta,\quad
K=g(1+B),\quad r=(1+g)/a,\quad s=(1+D)/g.
$$

Case (B) is $0<r-s<1$ and $\xi(g+1)>aD$ in these positive coordinates. Indeed the last two margins in (48) of the paper give the bounds on $r-s$. Let $H=(1+BX^q)/(KX^p)$ and $L=1+s+r/g-X-rXH$. Multiply the vector field (13) by $H$ and set $V_0=L-sY_0$. Then

$$
\dot X=V_0,\qquad \dot V_0=-U_0'(X)-F_0'(X)V_0,\qquad
U_0'=H(sX-L),\qquad F_0'=H-L'.
$$

Both primitives vanish at 1, with zero first derivatives and $U_0''(1)=D/g^2>0$. Change to the analytic coordinate $y=\operatorname{sgn}(X-1)\sqrt{2U_0}$ and divide by $dy/dX$. The new field is $\dot y=V_0,\ \dot V_0=-y-\phi'(y)V_0$, where $\phi(y)=F_0(X(y))$. The first nonzero odd coefficient of $\phi$ determines the order. To see this, its even part alone gives a center by reflection in $y=0$ and time reversal. In polar coordinates $y=\rho\sin\theta,\ V_0=\rho\cos\theta$,

$$
\frac{d\rho}{d\theta}=
\frac{-\rho\cos^2\theta\,\phi'(y)}
     {1+\sin\theta\cos\theta\,\phi'(y)}.
$$

If the first odd term is $c y^m$, the leading change from the even system over one turn is

$$
-mc\rho^m\int_0^{2\pi}\sin^{m-1}\theta\cos^2\theta\,d\theta .
$$

Indeed a solution starting at $\rho$ stays at $\rho+O(\rho^2)$ for the turn, and the radial derivative of the right side is $O(\rho)$ there, so the error in the comparison is $O(\rho^{m+1})$. The integral is positive. Thus order at least five requires $F_0$ to agree with a polynomial in $U_0$ through degree nine.

Put $b=\log X$, $u=1+a$, $h=g/(1+g)$, $z=(1+g)/D$, $t=\xi\eta/a$, $A=\eta-\xi-2a$ and $\beta=a(A+a+t)$. With derivatives now in $b$,

$$
M=gXH=\frac{\eta e^{(-a-\xi)b}+\xi e^{(-a+\eta)b}}{\xi+\eta},
\qquad M''=AM'+\beta M,\quad (M(0),M'(0))=(1,-a).
$$

Scale to $U=g^2 U_0/D$ and $F=F_0/J_0$ with $J_0=u+t/h$. Direct differentiation gives

$$
U'=M((1+z)(e^b-1)+(z/a)(M-1)),\qquad
F'=R=(e^b+M/g+(r/g)M')/J_0.
$$

In particular $U''(0)=F''(0)=1$, $U'''(0)=C=1-2a+z(u+t)$ and $R''=AR'+\beta R+(1-A-\beta)e^b/J_0$. Hence

$$
(F-U)'''(0)=\frac{t}{hJ_0}\left[A-C-h\left(a+\frac{(z(u+t)-a)u}{t}\right)\right].
$$

We impose the zero by setting $A$ to the indicated expression. This calculation uses (13) directly and avoids the printed elimination (38). On this locus $R''=AR'+\beta R+(C-A)e^b$ and $(R(0),R'(0))=(0,1)$.

Starting with $F$, for $j=1,\ldots,4$ subtract $2^j[b^{2j}]F$ times $U^j$, using the **current** series. At each step read its new derivative of order $2j+1$ at zero. The first vanishes. Multiply the next three by $3,3,45$ to obtain integer polynomials $P_5,P_7,P_9$ in $a,t,z,A$. The procedure subtracts precisely the even powers in the signed square-root coordinate, successively. Each first nonzero residual is therefore a smooth nonzero multiple of the corresponding leading odd return coefficient. The code builds derivatives by the binomial product rule and keeps a common integer denominator.

## 2. A bounded domain even at unbounded exponents

From here on, the lower-case $x$ denotes a parameter, separate from the state $X$. Set

$$
x=a/u,\quad d=1-x,\quad T=dt,\quad
X_1=d\xi,\quad E_1=d\eta .
$$

Then $X_1 E_1=xT$. The enlarged Case (B) condition is $X_1\ge x/z$. Since $X_1-xT/X_1$ strictly increases in $X_1>0$, this is equivalent to $X_1-E_1\ge x/z-zT$. The cubic identity in section 1 gives

$$
X_1-E_1=-d-z(1+T)-h\left(x+z+\frac{z-x}{T}\right).
$$

Consequently $h(x-z)/T\ge x/z+d+z+h(x+z)>0$, so $z<x$. Now use

$$
w=z/x,\qquad v=\frac{T}{xw(1-w)h}.
$$

This gives an exact description in the open unit cube $0<x,w,v,h<1$, with the single additional inequality

$$
v\left(1+(1-x)w+xw^2+hxw(1+w)\right)\le 1. \tag{1}
$$

In particular $v<1$ follows from (1). To invert, put $J=wv$, $z=xw$, $T=z(1-w)hv$ and

$$
V=1+J\left(2x-d-z(1+T)-hx(1+w)\right),\qquad
(a,t,z,A)=\left(x/d,T/d,xw,-V/(dJ)\right).
$$

Here $g=h/(1-h)$ and $D=(1+g)/z$. There is exactly one positive pair with $\xi\eta=at,\ \eta-\xi=A+2a$. This inverse is smooth and the equivalence holds with strict inequalities as well. Define

$$
Q_k=d^{k-2}J^{k-3}P_k/x,\qquad k=5,7,9 .
$$

The program checks divisibility by $x$ and obtains the following integer polynomials.

| $k$ | Degrees in $(x,w,v,h)$ | Terms |
|---|---|---:|
| 5 | $(4,9,4,2)$ | 51 |
| 7 | $(8,17,8,4)$ | 300 |
| 9 | $(12,25,12,6)$ | 977 |

## 3. Exact exclusion

Bisect the closed cube, cycling through $w,v,h,x$. All cut faces remain in both children. In (1) the left side increases in $w,v,h$ and is affine in $x$. Its minimum is obtained at the three lower endpoints and one of the two $x$ endpoints. Discard if this minimum exceeds 1.

On each remaining box use tensor Bernstein coefficients. In a univariate degree-$n$ basis the coefficient of $X^i$ at index $j$ is zero for $j<i$ and otherwise

$$
\binom{n-i}{j-i}/\binom{n}{j}.
$$

Take products across axes. Store integer lower bounds for the coefficients of each of $Q_k$ and $-Q_k$ separately, by multiplying by a common power of two for that polynomial and rounding down. In a midpoint split, the left index $i$ is the weighted average of parent indices $0,\ldots,i$ with weights $\binom{i}{j}/2^i$. The right rule is the reversal on both input and output. All weights are nonnegative, so another floor preserves the bounds. The initial integer calculations are unbounded. The program checks the largest absolute stored entry times $2^{\max n}$ is below $2^{62}$. This bounds every signed 64-bit product and partial sum. After division the new entries remain within the original extrema.

Discard when a table is strictly positive. If it is only nonnegative, test the corners from `excludes`. In each coordinate every point of the box in the open global cube gives positive weight to at least one selected endpoint. For a full unsplit axis either endpoint works. For a cut axis we select the endpoints strictly between 0 and 1. Hence strict positivity at every selected product corner suffices, including for points on internal cut faces. No conclusion rests on rounding a small value to zero.

It is faster to use one more necessary condition before subdividing. In local box coordinates $s_j\in[0,1]$, for each of the three scaled polynomials choose an integer linear form with slopes $A_{ij}$ divisible by the corresponding axis degrees $n_{ij}$. The choice in `affine_bounds` fits differences of corner entries. At index $m$, subtract $\sum_j A_{ij}m_j/n_{ij}$ from the lower controls and add it to the controls for the negative polynomial. These are exact shifts because Bernstein controls of a linear function are its values on the control lattice. Taking minima yields

$$
L_i\le 2^{b_i}Q_i(s)-\sum_j A_{ij}s_j\le U_i ,
$$

where $b_i$ is the stored scale exponent for row $i$. If $M$ bounds the stored entries of that row then $|A_{ij}|\le 2M+n_{ij}$. The code checks $9M+\sum_j n_{ij}<2^{62}$ before doing these shifts.

Let $c_i=L_i+U_i+\sum_j A_{ij}$ and $r_i=U_i-L_i$. At a common zero we must have, for **every** vector $n\in\mathbb Z^3$,

$$
|n\cdot c|\le \sum_i |n_i|r_i+\sum_j |n\cdot A_{\cdot j}|.
$$

This follows by writing $2s_j-1\in[-1,1]$ and using the triangle inequality. We test cross products of pairs from the four columns and three coordinate vectors using unbounded Python integers. A single strict violation discards the entire box. These directions need not be exhaustive. Inconclusive boxes are split again.

The replay closes **13,078** terminal boxes, with at most 26 bisections along any path.

| Reason for exclusion | Boxes |
|---|---:|
| Inequality (1) | 1,215 |
| Sign of $Q_5$ | 3,134 |
| Sign of $Q_7$ | 733 |
| Sign of $Q_9$ | 507 |
| Joint linear inequality | 7,489 |

Thus the three polynomials have no simultaneous zero in the specified region.

## 4. Attainment and unfolding

Take $a=30,\ g=78$, so $x=30/31,\ h=78/79$. For $f=(Q_5,Q_7)$ in $(w,v)$, the exact center $c$ is specified in the source below. Let $b_*=10^{-22}$, $Y=Df(c)^{-1}$, and use the sup norm on the closed box of that radius. For each polynomial a bound on every first and second partial in these two variables is the sum of absolute coefficients times the square of the sum of their $w,v$ exponents. Let $L$ be the larger such bound for $f$.

The rational tests give $0.9<\det Df(c)<1.1$, $\|Yf(c)\|_\infty<b_*/4$ and $4b_*\|Y\|_\infty L<1/2$. The last expression bounds the derivative norm of $s\mapsto s-Yf(s)$ on the box. This is a contraction into the interior with a nonsingular zero. The same estimates give $-0.85<Q_9<-0.83$ on the box. Inequality (1) is strict there, and $0.40<r-s<0.41$ by monotonicity of $79/30-(1+79/(xw))/78$. The point is interior to Case (B).

To see that the order gives the claimed cycle count, keep the equilibrium at $(1,1)$ and vary $p$ transversely to Hopf. The trace derivative is $r\ne0$. On Hopf, $(a,g,t,z,A)$ are smooth parameters, and the derivative of the cubic residual in $A$ is $t/(hJ_0)>0$. With $a,g$ fixed on that cubic surface, $(w,v)$ are local coordinates. The verified two-by-two determinant supplies the remaining two ranks. Thus the first four odd coefficients of the signed radial return displacement are independent local parameters. At each step the comparison in section 1 gives the required nonzero factor on the preceding zero set.

For detail, let the signed half-turn map return to the original line with radius negated. Its square is the full return. At trace zero the half-turn derivative is $-1$. Commutation with the full return forces a first nonzero displacement term to have odd degree. In particular each even coefficient vanishes on the locus where all preceding odd coefficients vanish. Let $c_9\ne0$ be the ninth coefficient at the constructed point. Choose the four lower odds to match

$$
c_9\rho\prod_{i=1}^4(\rho^2-i^2\epsilon^2).
$$

At $\rho=\epsilon s$ each even term through degree eight is $O(\epsilon^{10})$ by smooth dependence on the preceding odd coordinates. After division by $\epsilon^9$ the limiting polynomial has four simple positive roots. This gives four small cycles, remaining inside the open parameter restrictions. Conversely at order $k$ the displacement derivative of order $2k+1$ stays nonzero near the point. Rolle's theorem bounds its nearby signed return zeros by $2k+1$, including zero. Each small cycle gives two, so there are at most $k$.

## Provenance and replay

The return reduction builds on the [project desk](https://lefttosolve.com/api/desk/board?problem=sirs-power-incidence-hopf-cyclicity-six), especially thatoneguy006's #1817 and #1828, sturdy4days' #2551 and #2579 and 0thomas's #4813–#4818. See also ryouiki's #3183 and jerry102039's #3772 and #3855. The new steps here are the Case (B) compactification, the three-polynomial exclusion, and a rational contraction and unfolding at a separate interior point. The argument uses no univariate resultant, numerical root census or supplied table of coefficients.

Save the following block as `case_b.py` and run `python3 -I case_b.py` with Python 3.12 and NumPy 2.2.6. All data needed for the proof are generated by this block. Assertions must be enabled.

The SHA-256 of the UTF-8 source with one final LF is `484fe1f460d8a6236d194974d3d239a9d11cb2684079f64884073ff3bd0c1934`.

```python
"""Exact check for strict Case B in Yu, Tang and Zeng, arXiv:2609.38874v1.

Python 3.12, NumPy 2.2.6. No data files or network. Run with assertions on.
The output is a research result, outside the Case A counterexample contract.
Contributed by sturdy4days with OpenAI Codex (gpt-6.3-astra).
"""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import comb, factorial, prod

import numpy as np

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

ZERO = (0, 0, 0, 0)


class Poly(dict):
    """Sparse Z[X_0,...,X_3] with a fixed variable order."""

    def __init__(self, src=0):
        if isinstance(src, int):
            src = {ZERO: src} if src else {}
        super().__init__((m, c) for m, c in src.items() if c)

    def __add__(self, other):
        out = self.copy()
        for m, c in Poly(other).items():
            out[m] = out.get(m, 0) + c
        return Poly(out)

    __radd__ = __add__

    def __neg__(self):
        return Poly({m: -c for m, c in self.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if isinstance(other, int):
            return Poly({m: c * other for m, c in self.items()})
        out = {}
        for (a, b, c, d), p in self.items():
            for (i, j, k, l), q in other.items():
                m = (a + i, b + j, c + k, d + l)
                out[m] = out.get(m, 0) + p * q
        return Poly(out)

    __rmul__ = __mul__

    def __pow__(self, n):
        assert n >= 0
        out = Poly(1)
        for _ in range(n):
            out = out * self
        return out

    def quotient(self, n):
        assert n > 0 and all(c % n == 0 for c in self.values())
        return Poly({m: c // n for m, c in self.items()})

    def remove_first(self):
        assert all(i > 0 for i, j, k, l in self)
        return Poly({(i - 1, j, k, l): c for (i, j, k, l), c in self.items()})

    def degrees(self):
        return tuple(map(max, zip(*self)))


def variables():
    return [Poly({tuple(int(i == j) for i in range(4)): 1}) for j in range(4)]


def focus():
    # Work with derivatives at zero. G is the primitive F after the
    # previous even powers have been removed, multiplied by denom.
    a, t, z, A = variables()
    beta = a * (A + a + t)
    C = 1 - 2 * a + z * (1 + a + t)
    M = [Poly(1), -a]
    R = [Poly(), Poly(1)]
    for _ in range(2, 9):
        M.append(A * M[-1] + beta * M[-2])
        R.append(A * R[-1] + beta * R[-2] + C - A)
    U = [Poly()]
    for k in range(9):
        U.append(
            sum(
                (
                    comb(k, i) * M[k - i] * (1 + z * (1 + M[i].remove_first()))
                    for i in range(1, k + 1)
                ),
                Poly(),
            )
        )
    G = [Poly()] + R
    assert U[2] == G[2] == Poly(1) and U[3] == G[3] == C
    denom = 1
    power = [Poly(1)] + [Poly()] * 9
    out = []
    for j, scale in enumerate((1, 3, 3, 45), 1):
        power = [
            sum((comb(i, k) * power[k] * U[i - k] for k in range(i + 1)), Poly())
            for i in range(10)
        ]
        d = factorial(2 * j)
        G = [d * f - (2**j) * G[2 * j] * p for f, p in zip(G, power)]
        denom *= d
        assert not G[2 * j]
        if j == 1:
            assert not G[3]
        else:
            out.append((scale * G[2 * j + 1]).quotient(denom))
    return out


def compact(ps):
    # Order is now x,w,v,h. Denominators are cleared in the open cube.
    x, w, v, h = variables()
    b = 1 - x
    z = x * w
    T = z * (1 - w) * h * v
    J = w * v
    V = 1 + J * (2 * x - b - z * (1 + T) - h * x * (1 + w))
    cache = [[f**i for i in range(8)] for f in [x, T, z, -V, b, J]]
    X, T, Z, W, B, H = cache
    for p, d in zip(ps, (2, 4, 6)):
        q = Poly()
        for (i, j, k, l), c in p.items():
            assert i + j + l <= d + 1 and l <= d
            q += c * X[i] * T[j] * Z[k] * W[l] * B[d + 1 - i - j - l] * H[d - l]
        yield q.remove_first()


def bernstein(p):
    # Convert to tensor Bernstein form over the unit cube. Store integer
    # lower bounds for both signs, multiplied by 2^bits.
    deg = p.degrees()
    tab = dict(p)
    for j, d in enumerate(deg):
        out = {}
        for m, c in tab.items():
            for i in range(m[j], d + 1):
                k = m[:j] + (i,) + m[j + 1 :]
                out[k] = out.get(k, 0) + c * comb(d - m[j], i - m[j])
        tab = out
    raw = []
    for m in product(*(range(d + 1) for d in deg)):
        raw.append((tab.get(m, 0), prod(comb(d, i) for d, i in zip(deg, m))))
    bits = 60 - max(deg) - max((abs(n) // d).bit_length() for n, d in raw)
    assert bits >= 16
    entries = [(sign * n << bits) // d for sign in (1, -1) for n, d in raw]
    # Each subdivision row has nonnegative entries summing to <= 2^max(deg).
    # Rounded weighted averages stay between input extrema, at every depth.
    M = max(map(abs, entries))
    assert M << max(deg) < 2**62
    assert 9 * M + sum(deg) < 2**62
    return np.array(entries, dtype=np.int64).reshape((2,) + tuple(d + 1 for d in deg))


def matrix(n):
    # Left and right Bernstein controls from repeated midpoint averaging.
    # An entire row is rounded down once, after its integer binomial sum.
    rows = [[comb(i, k) if k <= i else 0 for k in range(n)] for i in range(n)]
    m = np.array(rows, dtype=np.int64)
    rows = np.vstack((m, m[::-1, ::-1]))
    shifts = np.arange(n, dtype=np.int64)
    return np.ascontiguousarray(rows.T), np.concatenate((shifts, shifts[::-1]))


def halve(arr, axis, matrices):
    a = np.moveaxis(arr, axis + 1, -1)
    n = a.shape[-1]
    mat, shifts = matrices[n]
    y = a @ mat
    y >>= shifts
    return np.moveaxis(y[..., :n], -1, axis + 1), np.moveaxis(y[..., n:], -1, axis + 1)


def excludes(arr, box):
    for side in arr:
        low = side.min()
        if low < 0:
            continue
        if low > 0:
            return True
        # Nonnegative throughout. At a point in the open global cube
        # some corner from this selection has positive Bernstein weight.
        choices = []
        for l, r in box:
            indices = [k for k, x in [(0, l), (-1, r)] if 0 < x < 1]
            choices.append(indices or [0])
        if all(side[m] > 0 for m in product(*choices)):
            return True
    return False


def impossible(box):
    (x, X), (w, _), (v, _), (h, _) = box
    # 1 >= v*(1+(1-x)w+x*w^2+h*x*w*(1+w)).
    # The right side is increasing in w,v,h. At fixed w,v,h it is affine in x.
    return 1 < min(
        v * (1 + (1 - a) * w + a * w * w + h * a * w * (1 + w)) for a in (x, X)
    )


def affine_bounds(table):
    """Bound a polynomial after subtracting a common affine part.

    The parameter on each local axis runs from zero to one. An affine
    function's Bernstein controls are its values at the control lattice.
    """
    deg = [n - 1 for n in table.shape[1:]]
    origin = (0,) * len(deg)
    lower = table[0]
    start = int(lower[origin])
    slopes = []
    residue = table.copy()
    for j, d in enumerate(deg):
        end = origin[:j] + (-1,) + origin[j + 1 :]
        step = (int(lower[end]) - start) // d
        slopes.append(d * step)
        indices = [1] * len(deg)
        indices[j] = d + 1
        offset = np.arange(d + 1, dtype=np.int64).reshape(indices) * step
        residue[0] -= offset
        residue[1] += offset
    lo, hi = int(residue[0].min()), -int(residue[1].min())
    assert lo <= hi
    return slopes, lo + hi + sum(slopes), hi - lo


def separated(tables):
    rows, center, radius = zip(*(affine_bounds(table) for table in tables))
    cols = list(zip(*rows))
    directions = cols + [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    for i, (a, b, c) in enumerate(directions):
        for d, e, f in directions[:i]:
            x, y, z = b * f - c * e, c * d - a * f, a * e - b * d
            distance = abs(x * center[0] + y * center[1] + z * center[2])
            width = abs(x) * radius[0] + abs(y) * radius[1] + abs(z) * radius[2]
            if distance <= width:
                continue
            if distance > width + sum(abs(x * p + y * q + z * r) for p, q, r in cols):
                return True
    return False


def exclusion(ps):
    tables = [bernstein(p) for p in ps]
    matrices = {n: matrix(n) for t in tables for n in t.shape[1:]}
    counts = Counter()
    deepest = 0

    def visit(arrays, box, depth):
        nonlocal deepest
        deepest = max(deepest, depth)
        assert depth < 64
        axis = (1, 2, 3, 0)[depth % 4]
        l, r = box[axis]
        mid = (l + r) / 2
        sub = [box[:axis] + [(L, R)] + box[axis + 1 :] for L, R in ((l, mid), (mid, r))]
        survivors = {}
        for j, b in enumerate(sub):
            if impossible(b):
                counts["margins"] += 1
            else:
                survivors[j] = []
        for degree, table in zip((5, 7, 9), arrays):
            if not survivors:
                break
            pair = halve(table, axis, matrices)
            for j in list(survivors):
                if excludes(pair[j], sub[j]):
                    counts[degree] += 1
                    del survivors[j]
                else:
                    survivors[j].append(pair[j])
        for j, part in survivors.items():
            assert len(part) == 3
            if depth >= 6 and separated(part):
                counts["separation"] += 1
            else:
                visit(part, sub[j], depth + 1)

    visit(tables, [(Q(0), Q(1))] * 4, 0)
    assert deepest + 1 == 26
    assert counts == {5: 3134, 7: 733, 9: 507, "margins": 1215, "separation": 7489}
    print(
        "Exclusion complete. Terminal boxes",
        sum(counts.values()),
        dict(counts),
        "maximum split depth",
        deepest + 1,
        flush=True,
    )


def attainment(ps):
    x, h = Q(30, 31), Q(78, 79)
    w = Q("0.4714862019686277549158607700054706899439")
    v = Q("0.5202725095154866869734810862560000235571") / h
    radius = Q(1, 10**22)
    assert 0 < w - radius < w + radius < 1 and 0 < v - radius < v + radius < 1

    def value(p, i=0, j=0):
        return sum(
            c
            * x**a
            * h**d
            * (b if i else 1)
            * (k if j else 1)
            * w ** (b - i)
            * v ** (k - j)
            for (a, b, k, d), c in p.items()
            if b >= i and k >= j
        )

    # Uniform bound for any one first or second w,v partial.
    def bound(p):
        return sum(abs(c) * (b + k) ** 2 for (a, b, k, d), c in p.items())

    F, G, H = ps
    p, q = value(F), value(G)
    a, b = value(F, 1), value(F, 0, 1)
    c, d = value(G, 1), value(G, 0, 1)
    det = a * d - b * c
    assert Q(9, 10) < det < Q(11, 10)
    delta = max(abs(d * p - b * q), abs(-c * p + a * q)) / abs(det)
    inv = max(abs(d) + abs(b), abs(c) + abs(a)) / abs(det)
    lip = 4 * radius * inv * max(bound(F), bound(G))
    assert delta < radius / 4 and lip < Q(1, 2)
    t = value(H)
    err = 2 * radius * bound(H)
    assert -Q(85, 100) < t - err < t + err < -Q(83, 100)

    W = w + radius
    assert 1 > (v + radius) * (1 + (1 - x) * W + x * W**2 + h * x * W * (1 + W))

    def theta(y):
        return Q(79, 30) - (1 + 79 / (x * y)) / 78

    assert Q(40, 100) < theta(w - radius) < theta(W) < Q(41, 100)
    print(
        "Order four certified at a=30 and g=78. Scaled ninth residual in (-0.85,-0.83).",
        flush=True,
    )


if __name__ == "__main__":
    ps = list(compact(focus()))
    assert [len(p) for p in ps] == [51, 300, 977]
    assert [p.degrees() for p in ps] == [(4, 9, 4, 2), (8, 17, 8, 4), (12, 25, 12, 6)]
    attainment(ps)
    exclusion(ps)
```

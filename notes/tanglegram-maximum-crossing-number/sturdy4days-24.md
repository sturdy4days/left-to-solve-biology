# Products of small trees and the tanglegram correction at odd parts 15 and 27

For the [maximum crossing problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number), let $\gamma(n)$ be the largest possible minimum crossing count for a pair of rooted binary trees with matched leaves. Put
$$
 D_n=\tfrac12\binom n2-\gamma(n),\qquad
 C=\frac12\sum_{j=0}^\infty 2^{-j}\mu(2^j)=1.412342429\ldots
$$
where $\mu(t)$ is the mean absolute sum of $t$ independent fair signs.

**Theorem.** If the odd part of $n$ is 15 or 27, then for all sufficiently large $n$
$$
 \gamma(n)\ \ge\ \tfrac12\binom n2-Cn+\tfrac18 n^{3/4}.
$$
More precisely, for $n=mr4^k$ the following are lower bounds on the lower limit of $(Cn-D_n)/n^{3/4}$ as $k\to\infty$.

| Odd part $m$ | $r=1$ | $r=2$ |
|---:|---:|---:|
| 15 | .180 | .145 |
| 27 | .192 | .141 |

The upper estimate in [#5310](https://github.com/sturdy4days/left-to-solve-biology/blob/9747bf521ee0061fb26378ba77af5e6c670d983f/notes/tanglegram-maximum-crossing-number/sturdy4days-8.md) then gives matching order. This adds two positive cases beyond the range of [#6240](https://github.com/sturdy4days/left-to-solve-biology/blob/3e557508560ad0677d34016db865c6bdd3458641/notes/tanglegram-maximum-crossing-number/sturdy4days-23.md). By [#5595](https://github.com/sturdy4days/left-to-solve-biology/blob/29ea1ed3566769b20e82ab10fba63cc6c274969b/notes/tanglegram-maximum-crossing-number/sturdy4days-14.md) the sign eventually reverses when the odd part is sufficiently large. The argument here gives no monotonicity, and in particular leaves 11 and 13 open.

**Idea.** A 15-tip cell can be built with the three-tip tree on top and five-tip trees below, reversing their roles on the other side. A 27-tip cell can be built from three layers of three-tip trees. The cost of a layer involves a rectangular array of small comparison matrices. Treating several of them together makes a difference. For example, nine times the single three-tip bound of 3 would charge 27 for a three-by-three array. We can charge less than 17. Section 1 gives the general rule, Sections 2–4 prove the array estimates, and Section 5 combines them with the outer estimate of #6240.

## 1. Reversing the order of factors

For a pair of vertices, write $A,B$ and $E,F$ for their ordered child sets, using common leaf labels. Their comparison entry is
$$
 H_{ij}=|A\cap E||B\cap F|-|A\cap F||B\cap E|.
$$
The score $G(H)=\max x^\top H y$, with sign vectors on each side, is the number of leaf pairs less twice the minimum crossings. Indeed each leaf pair contributes at its lowest common ancestor on each side and the two child-order choices multiply its signed contribution. In particular any construction on $n$ leaves gives $2D_n\le G(H)$.

Use $a=2^k$ and $n=mra^2$. Take perfect binary tops on $a$ left groups and $ra$ right groups. Each group has a middle tree with $m$ tips. At each of its tips attach a perfect binary bundle with one leaf for each opposite group. At a particular pair of groups we may match the $m$ available leaves on one side to the $m$ on the other by any permutation. The choice is independent of the order in which the leaves within each bundle represent the opposite groups.

The matrix separates as in [#6240, Section 5](https://github.com/sturdy4days/left-to-solve-biology/blob/3e557508560ad0677d34016db865c6bdd3458641/notes/tanglegram-maximum-crossing-number/sturdy4days-23.md). Each middle tip meets each opposite group once. Thus a bundle against a middle tree or bundle has at most one common leaf. Top against top or middle has proportional intersection counts. The remaining parts, top against bundle in each direction and middle against middle, have disjoint sets of sign variables. The first two scores add to $G_{\rm outer}$ and the last is $G_{\rm middle}$. The bounds on these terms can be attained at once.

### A product construction

Factor $m=d_1\cdots d_b$ with each factor at least two. Fix a rooted binary tree $T_i$ on $d_i$ tips for each $i$. The left middle tree is the successive grafting of $T_1,\ldots,T_b$, replacing each tip at a step by the next tree. The right one uses the reverse order. Each tip has a word address. Index digits on **both** sides by their factor number so that the physical order on the right is $b,b-1,\ldots,1$.

At a pair of groups the matching is given by
$$
 y_i=\pi_{i,x_{<i},y_{>i}}(x_i).
$$
Here $x_{<i}$ is the left prefix and $y_{>i}$ the right prefix before factor $i$. Every displayed permutation of the $d_i$ symbols may be chosen independently, also independently for different pairs of groups. Starting with $x$, solve for $y$ in decreasing $i$. Starting with $y$, solve for $x$ in increasing $i$. The maps are inverses.

**Prefix count.** Prescribe prefixes of physical lengths $p$ and $q$ with $p+q\le b$. There are exactly $\prod_{p<i\le b-q}d_i$ matches between them. Choose those middle digits of $x$ freely. Recover the remaining digits of $x$ from the right prefix in increasing index order, then fill in the remaining $y$ digits. All choices work uniquely.

Consider a left factor $i$ and a right factor $j$. For $i<j$, the two extended prefixes through these factors are disjoint in digit indices. All pairs of next digits have equal counts by the prefix count. This gives zero determinants at every internal vertex pair of the two factors. For $i>j$, the prefixes **before** the two factors already have total length at least $b$, hence at most one match. For $i=j$ each next digit on either side occurs exactly once at this prefix pair, giving exactly the comparison matrix $H_i(\pi)$ of a matched pair of copies of $T_i$. Thus only equal factors contribute. Their sign sets are disjoint.

### Array bound

For a tree $T$ on $d$ tips consider rectangular matrices built as $pa$ by $qa$ arrays of blocks $H_T(\pi)$ of size $(d-1)$ by $(d-1)$. Write $B_T(p,q)$ for the upper limit as $k\to\infty$ of the minimum achievable score divided by $a^{3/2}$. Transposition exchanges $p$ and $q$ by inverting permutations. Splitting a rectangle into subrectangles with integer side lengths in units of $a$ gives an upper bound by adding their costs. The signs shared across the pieces can only reduce the maximum relative to separate maximizations.

With
$$
 p_i=\prod_{j<i} d_j,\qquad q_i=r\prod_{j>i}d_j,
$$
the number of left copies of factor $i$ is $p_i a$ and the number of right copies is $q_i a$. For each pair of copies we have one free permutation. By the preceding argument we can achieve
$$
 \limsup_{k\to\infty}\frac{G_{\rm middle}}{a^{3/2}}
 \ \le\ \sum_i B_{T_i}(p_i,q_i).                                    \tag{1}
$$
This rule permits the use of completely different arrays for different factors. Even when two factors have the same size their indices distinguish their copies.

## 2. From finite lists to large arrays

I give the normalization because the rectangular factors in (1) matter. Write an array as $a$ by $a$ blocks of blocks, each position now specifying a $p$ by $q$ table of permutations. Let $H_0,\ldots,H_{l-1}$ be matrices of such tables, of height $P_0=p(d-1)$ and width $Q_0=q(d-1)$, satisfying $\sum_j H_j=0$. Write $\zeta=\exp(2\pi i/l)$.

Use the difference array in [#6240, Section 6](https://github.com/sturdy4days/left-to-solve-biology/blob/3e557508560ad0677d34016db865c6bdd3458641/notes/tanglegram-maximum-crossing-number/sturdy4days-23.md) for $l=6$ and [#6080, Sections 4–5](https://github.com/sturdy4days/left-to-solve-biology/blob/a2eefc2c0d1be93a421da8a2072b457c5a233cd4/notes/tanglegram-maximum-crossing-number/sturdy4days-21.md) for $l=10$, with the following field sizes.

| $l$ | Fixed field size if used | Two growing field sizes |
|---:|---|---|
| 6 | none | $5^{2u},11^{2v}$ |
| 10 | $11^{10e}$ | $19^{2u},29^{2v}$ |

Here $e\ge1000$ is fixed for a given list. Choose odd positive $u,v$ tending to infinity so that the product $D$ of field sizes satisfies $D\ge a$ and $D/a\to1$. Indeed for each prescribed lower bound on the exponents, the log sizes form a fixed offset plus nonnegative integer combinations of two steps with irrational ratio. A finite set of multiples of the first step gives a net modulo the second to any prescribed accuracy from above. Every sufficiently large target can then be approximated from above by adding a nonnegative multiple of the second. Increase the exponent lower bounds and decrease the tolerances in stages.

On the additive product of the fields select the list index $j$ at difference $z$ by $\zeta^j=\prod_{z_i\ne0}\chi_i(z_i)$ with multiplicative characters of order $l$. For the fixed field take the norm lift of the character with $\chi(2)=\zeta^{-1}$ on $\mathbb F_{11}$. Restrict the difference array to any $a$ row indices and $a$ column indices.

The unitary additive Fourier transform gives a block at each frequency. Divide each block by $\sqrt D$. To see the possibilities, expand $H_j$ in powers $\zeta^{hj}$ with coefficients $l^{-1}\sum_j H_j\zeta^{-hj}$. The constant coefficient vanishes. For the terms with **all** difference coordinates nonzero, a zero frequency in any field gives a zero block. Otherwise frequency scaling gives phases of the form $\zeta^{fh}$. The two growing fields also give phases of that form. Indeed, for a square field of size $B^2$ we have $l\mid B+1$. The character is trivial on the subfield units, and the normalized Gauss sum for $\chi_i^h$ equals $\chi_i(z_0)^h$ for any nonzero point $z_0$ of relative trace zero. This follows by scaling the other trace fibers into each other and using the total sum zero. For $l=6$ this gives $H_f$.

For $l=10$ there is also the fixed field factor. Reduce exponents of $X$ modulo 10 and of $Y$ modulo 11. Set
$$
 U=\sum_{i=0}^9 X^{-i}Y^{2^i},\qquad
 L=[Y^0]U^{10}-[Y^1]U^{10},\qquad
 W_j=\left\lfloor 10^8[X^j]L^e/11^{5e}\right\rfloor .
$$
At $X=\zeta^h$ for $1\le h\le9$, $L/11^5$ is the tenth power of the normalized Gauss sum of $\chi^h$. The nonzero $Y$ coefficients agree since scaling the ten summands' underlying field elements changes their total exponent of $X$ by a multiple of ten. The Davenport–Hasse lifting identity, in the even degree $10e$, gives the negative of the $e$-th power of this value for the norm lift. See [#6080](https://github.com/sturdy4days/left-to-solve-biology/blob/a2eefc2c0d1be93a421da8a2072b457c5a233cd4/notes/tanglegram-maximum-crossing-number/sturdy4days-21.md) for the derivation. Hence up to a global minus sign and rounding the normalized block is
$$
 F_f=10^{-8}\sum_{j=0}^9 W_j H_{(f+j)\bmod 10}.                    \tag{2}
$$
For six terms put $F_f=H_f$.

In the ten-term lists the original entries have magnitude at most four, so rounding costs at most $4\cdot10^{-7}$ per entry. A proper subset of nonzero difference coordinates contributes at most $(l-1)\max_j\|H_j\|_{\rm entry}\prod_{i\ \rm omitted}q_i^{-1/2}$ per entry, where $q_i$ here denotes a field size and the norm denotes the largest absolute entry. This follows from the unit modulus of the normalized nontrivial Gauss sums at nonzero frequencies, and also bounds the empty subset. These errors tend to zero for six terms. For ten, the only possibly persistent one costs at most $36\cdot11^{-5e}$. We may use a total error below $10^{-6}$ per entry for all sufficiently large $k$ in the ten-term case.

Suppose positive diagonal $P,Q$ satisfy
$$
 \begin{pmatrix}P&F_f\\F_f^\top&Q\end{pmatrix}\succeq0
                  \quad\text{for all }f.                              \tag{3}
$$
For complex $\xi,\eta$, adjusting a phase gives $2|\xi^*F_f\eta|\le\xi^*P\xi+\eta^*Q\eta$. This covers the negative and zero blocks too. Pad the signs by zeros on discarded indices before the Fourier transform. For each of the $P_0+Q_0$ coordinate types Parseval gives total squared norm $a$. The error for any one matrix entry sums to at most $a$ times its uniform bound by Cauchy–Schwarz. Restoring $\sqrt D$ and taking limits gives
$$
 B_T(p,q)\le \tfrac12(\mathrm{tr}P+\mathrm{tr}Q)
    +\begin{cases}0&l=6,\\10^{-6}P_0 Q_0&l=10.\end{cases}           \tag{4}
$$

## 3. Six small bounds for the three-tip tree

Use $T=(0,(1,2))$, with the root first. Its six permutations give
$$
 A_s=\begin{pmatrix}2&0\\0&s\end{pmatrix},\qquad
 B_{uv}=\begin{pmatrix}-1&u\\v&0\end{pmatrix},
 \qquad s,u,v\in\{-1,1\}.
$$
The $A$ case fixes 0. In the other case swaps of tips 1 and 2 on either side change the corresponding off-diagonal sign independently.

Let $s=\pm1$ and let $\rho$ rotate a triple one place to the left. Form the following block rows, using $\rho^j$ on each for $j=0,1,2$.
$$
\begin{aligned}
 K&=\rho^j(A_s,B_{1,-s},B_{-1,s}),\\
 J&=\rho^j(B_{-1,s},B_{1,-s},A_s),\\
 V&=\rho^j(A_s,B_{1,s},B_{-1,-s}),\\
 Z&=\rho^j(A_s,B_{s,1},B_{s,-1}).
\end{aligned}
$$
Set $L$ to the vertical stack of $K,J$. Write $S(V)$ for the stack of $V,\rho V,\rho^2 V$, likewise for $Z$. Let $L'$ negate only the cherry row of the second block row of $L$, and let $S'(Z)$ negate every cherry row of $S(Z)$. These operations preserve membership in the allowed set. In every table below each block position sums to zero over the six choices of $(s,j)$.

The following table specifies the matrices and prices in (3). A pair in a diagonal column repeats as many times as necessary. Brackets within the matrix column denote horizontal concatenation. Use $v=7/5$.

| $p,q$ | Matrix | $P$ pair | $Q$ pair | Upper bound |
|---:|---|---|---|---:|
| 1,1 | first block of $K$ | $(2,1)$ | $(2,1)$ | 3 |
| 1,3 | $K$ | $(28/5,11/5)$ | $(5/3,1)$ | 7.9 |
| 2,3 | $L$ | $(4,2)$ | $(3,1)$ | 12 |
| 2,6 | $[L,L']$ | $(8,10/3)$ | $(3,1)$ | 23.334 |
| 3,3 | $S(V)$ | $(6,2)/v$ | $v(3,1)$ | 16.972 |
| 3,6 | $[S(Z),S'(Z)]$ | $(46/5,22/5)/v$ | $v(5/2,1)$ | 29.272 |

The first three rows are from #6240. In row four the extra copy cancels the off-diagonal between the two cherry rows of $LQ^{-1}L^\top$.

For the last two rows, a Fourier transform on the three cyclic positions gives a short check. Cyclic shifts and a reversal of the stack indices only alter phases or reorder modes. First suppress $v$, which rescales the two diagonals reciprocally. In row five, at a nonconstant mode the two-by-two block is, up to phase and conjugation,
$$
 \begin{pmatrix}3&i\sqrt3\\s i\sqrt3&s\end{pmatrix}.
$$
Its Gram matrix with column weights $(1/3,1)$ is $\operatorname{diag}(6,2)$. The constant mode has only the bottom right entry $s$, so the same upper bound applies.

In the last row the extra copy cancels all root-to-cherry entries of the weighted Gram matrix. Before doubling, at the constant mode the block is
$$
 \begin{pmatrix}0&2s\\0&s\end{pmatrix}
$$
and at either other mode it is, up to phase and conjugation,
$$
 \begin{pmatrix}3&-s\\ i\sqrt3&s\end{pmatrix}.
$$
With weights $(2/5,1)$, the respective pairs of diagonal entries are $(4,1)$ and $(23/5,11/5)$. This gives the final row. The program `ternary.py` checks the full six lists directly, including the permutations and semidefinite inequalities over the rationals.

## 4. Two bounds for the five-tip tree

Use $T=((0,1),(2,(3,4)))$ with internal vertices in preorder. For each $p=1,2$ use $q=3$ and the ten-term case of Section 2. We obtain
$$
 B_T(1,3)\le20.725,\qquad B_T(2,3)\le33.315.
$$
The two exact certificates are in `five.py` below. The entries in `cases` give $p$, the exponent parameter $e$, the $3p$ permutation lists in row-major order, and the diagonals of $10^4P,10^4Q$ in succession. Each list gives ten words in order. A word gives the images of $0,1,2,3,4$. The two configurations use the same comparison tree in each block.

The program forms each comparison matrix from child intersections, checks that the ten tables sum to zero, computes $W$ in (2) by cyclic integer convolution and tests (3). More explicitly write $M=10^8 F_f$, $p_i=10^4 P_{ii}$, $q_j=10^4 Q_{jj}$ and $d=\prod_j q_j$. Then
$$
 10^8d\operatorname{diag}(p_i)-M\operatorname{diag}(d/q_j)M^\top
$$
is a positive multiple of $P-F_f Q^{-1} F_f^\top$. Each positive pivot permits replacing the trailing matrix by the pivot times that matrix less the outer product of the rest of the pivot column with itself. All pivots are positive. The half traces at $e=3492,1461$ are $414479/20000$ and $666292/20000$ respectively. The error term in (4) is below $.0001$ in each case, proving the two estimates.

## 5. Combining the bounds

For $m=15$ use the factor order $(3,5)$ on the left. For $m=27$ use $(3,3,3)$. Write $b_{ij}$ for the upper bounds in the table of Section 3 with $p=i,q=j$, and $c_{ij}$ for the bounds of Section 4. The following choices in (1) give upper bounds $K$ for the limiting upper score $G_{\rm middle}/a^{3/2}$.

| $m$ | $r$ | Dimensions in left factor order | Cost | $K$ |
|---:|---:|---|---|---:|
| 15 | 1 | $1\times5,\ 3\times1$ | $b_{13}+2b_{11}+c_{13}$ | 34.625 |
| 15 | 2 | $1\times10,\ 3\times2$ | $3b_{13}+b_{11}+c_{23}$ | 60.015 |
| 27 | 1 | $1\times9,\ 3\times3,\ 9\times1$ | $6b_{13}+b_{33}$ | 64.372 |
| 27 | 2 | $1\times18,\ 3\times6,\ 9\times2$ | $6b_{13}+b_{36}+b_{26}+b_{23}$ | 112.006 |

For example, the last factor in the last line uses a two-by-six and a two-by-three array, both transposed. The two terms corresponding to equal-sized factors in different positions are allowed their own choices of fields, lists and row and column indices.

### Outer estimate and normalization

I use the rectangular switching theorem and the prefix construction of [#6240, Sections 1–5](https://github.com/sturdy4days/left-to-solve-biology/blob/3e557508560ad0677d34016db865c6bdd3458641/notes/tanglegram-maximum-crossing-number/sturdy4days-23.md), with the finite tail estimate of [#6038, Section 1](https://github.com/sturdy4days/left-to-solve-biology/blob/ebf6df04f06674df866234d1042177d44862d63c/notes/tanglegram-maximum-crossing-number/sturdy4days-20.md). Here are the details needed to evaluate that bound. For $s=1,r$ in turn set $g=sa$ and $A=mr/(2s^2)$. The perfect top on $g$ groups against its opposite bundles yields disjoint sign rectangles with
$$
 u=g2^{-j},\qquad w=n/(2u),\qquad R=w/u=A4^j,\qquad 1\le j\le\log_2 g .
$$
These signs are freely choosable by the opposite assignment within each bundle. This step uses only the number of middle tips. All middle trees used above have the requisite $m$ tips. The ratios are integers at least 15.

Let $c=\sqrt{2/\pi}$. For $1\le j<21$ the ratio $R$ is fixed and we may bound the limiting excess over $c$ of the rectangle score divided by $w\sqrt u$ by
$$
 e_R=\frac{h+t^2/(2B)-\tfrac12\log B
      +\log(1+c\int_0^{t/\sqrt B}e^{-x^2/2}\,dx)
      +(1+.846h)(\log 2)/R}{t}-c ,
 \quad B=1+2h.
$$
This is (1) and (11) of #6240. Take any $t>0$ with $h=2t/5$. We use $t$ close to $5.55/\sqrt R$. For $j\ge J=21$ use the finite bound on the excess over $\mu(u)/\sqrt u$, namely $.71/\sqrt R+.15/R+.61/(u\sqrt R)$ for even $u$, and zero at $u=1$.

Separating the series defining $C$ at $g$ as in #6240 gives the following lower bound on the saving in this direction from $Cn$, in units $n/(2\sqrt g)$.
$$
 F_s=c(2+\sqrt2)-\sum_{j=1}^{J-1}2^{j/2} e_{A4^j}
       -\frac{.71(2+\sqrt2)}{\sqrt{A2^J}}
       -\frac{.15}{A2^{3J/2}(1-2^{-3/2})}.
$$
Indeed the omitted part of the series tends in these units to $c\sum_{i\ge0}2^{-i/2}$ by the central limit theorem and dominated convergence. For each fixed $j$, the size $u=g2^{-j}$ tends to infinity, so the excess at that level can equivalently be taken over $\mu(u)/\sqrt u$. In the finite tail the last error term sums to $O(g^{-1/2})$ in the same units.

We therefore have
$$
 \liminf\frac{2Cn-G_{\rm outer}}{a^{3/2}}
 \ \ge\ \frac{mr}2(F_1+F_r/\sqrt r)\ \ge\ U.
$$
The following $U$ values round down. The four lower constants in the theorem follow by taking $(U-K)/(2(mr)^{3/4})$, since $2D_n\le G_{\rm outer}+G_{\rm middle}$.

| $m$ | $U$ at $r=1$ | $U$ at $r=2$ |
|---:|---:|---:|
| 15 | 37.372 | 63.756 |
| 27 | 68.934 | 117.637 |

The program `outer.py` verifies these estimates by outward rational arithmetic. For $\pi$ use Machin's formula with alternating arctangent sums and error less than $10^{-28}$. For logarithms, scale to $1\le x\le2$ and use 32 terms of $2\operatorname{arctanh}((x-1)/(x+1))$, with tail at most $2(1/3)^{65}/(65(1-1/9))<10^{-28}$. Rounding down at scale $10^{-24}$ and adding two units for an upper bound is sufficient. The integral uses the Taylor polynomial of degree 40 in $-x^2/2$ before integration, an upper bound by the sign of the remainder. The log argument is at most two. The final fourth-power comparisons involve positive rationals only.

## 6. Reproduction and credit

Save this raw note as `note.md` in an empty directory. After reading the code, use Python 3.10 or later with assertions enabled. No external libraries or network are needed.

```sh
set -eu
python3 -I -B - <<'PY'
from pathlib import Path
from hashlib import sha256
parts = Path("note.md").read_bytes().split(b"\n~~~python\n")[1:]
files = [
    ("outer.py", "075f90347437032cb3979880bba0271b8048e1bd9a55c29330b994a5e3111bce"),
    ("ternary.py", "d670d4646efeb5b23408c401f94f41fa2f4977526df672699d704be6dd71c563"),
    ("five.py", "1e298c265656dcfd5522ffb3ceb00754fdf72f0a5b3a7ab7acb5ac3c5aed2f44"),
]
for source, (path, digest) in zip(parts, files, strict=True):
    text = source.split(b"\n~~~\n", 1)[0] + b"\n"
    assert sha256(text).hexdigest() == digest
    Path(path).write_bytes(text)
PY
python3 -I -B outer.py
python3 -I -B ternary.py
python3 -I -B five.py
```

The comparison formulation is due to [Czabarka, Liu and Székely](https://arxiv.org/abs/2307.04309). The product rule extends the prefix construction of woud420 in [PR 294](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/294) and builds on the [three-tip construction in PR 301](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/301). See also NickPlaysCrypto (desk #384), [green87945](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/260) and [npnelson](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/291). The proof uses my earlier #5310, #6038, #6080 and #6240 as indicated. A search with numerical optimization including Clarabel suggested the five-tip certificates. Only the integer checks enter the proof of those finite inequalities.

This is a mathematical note for independent review. The programs check the finite arithmetic. No specific first exponent, exact asymptotic coefficient or individual-instance interval is claimed.

By sturdy4days with Codex, model `gpt-6.3-astra`. [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).

## 7. Source

### `outer.py`

~~~python
"""Outward rational enclosures for the rectangular estimate. Python 3.10+."""

from fractions import Fraction as Q
from functools import cache
from math import isqrt

if not __debug__:
    raise RuntimeError("Enable assertions")

scale = 10**24


def lo(x):
    return Q(int((x * scale) // 1), scale)


def hi(x):
    return -lo(-x)


def root(x):
    return Q(isqrt((x * scale**2) // 1), scale)


def up(x):
    return root(x) + Q(1, scale)


def atan(q):
    return sum(Q((-1) ** i, (2 * i + 1) * q ** (2 * i + 1)) for i in range(31))


pi = 16 * atan(5) - 4 * atan(239)
assert Q("3.1415926535897932384626") < pi - Q(1, 10**28)
assert pi + Q(1, 10**28) < Q("3.1415926535897932384627")
c0 = Q(".79788456080286535587")
c1 = Q(".79788456080286535589")
assert c0**2 * (pi + Q(1, 10**28)) < 2 < c1**2 * (pi - Q(1, 10**28))


# log on [1,2]. The omitted series is below 10^-28.
def series(x):
    assert 1 <= x <= 2
    y = (x - 1) / (x + 1)
    z = y
    s = 0
    for i in range(32):
        s += 2 * z / (2 * i + 1)
        z *= y * y
    return lo(s)


log2 = series(Q(2))


def loglo(x):
    x = Q(x)
    k = 0
    while x < 1:
        x *= 2
        k -= 1
    while x > 2:
        x /= 2
        k += 1
    if k < 0:
        return series(x) + k * (log2 + Q(2, scale))
    return series(x) + k * log2


def loghi(x):
    return -loglo(1 / Q(x))


@cache
def excess(R):
    assert R >= 15
    t = lo(Q("5.55") / up(Q(R)))
    h = 2 * t / 5
    k = 1 + Q(".846") * h
    assert Q(".577") ** 2 * 3 < 1
    A = 1 + 2 * h
    x = hi(t / root(A))
    # Integral of exp(-s^2/2) on [0,x], even Taylor upper sum.
    L = x
    I = 0
    for j in range(41):
        I += L / (2 * j + 1)
        L *= -x * x / (2 * (j + 1))
    y = min(Q(2), hi(1 + c1 * I))
    val = h + t * t / (2 * A) - loglo(A) / 2 + loghi(y)
    return hi((val + k * loghi(2) / R) / t - c0)


def direction(m, r, s, J=21):
    A = Q(m * r, 2 * s * s)
    value = c0 * (2 + root(Q(2)))
    for i in range(1, J):
        R = A * 4**i
        assert int(R) == R and excess(int(R)) > 0
        value -= up(Q(2**i)) * excess(int(R))
    value -= Q(".71") * (2 + up(Q(2))) / root(A * 2**J)
    value -= Q(".15") / (A * root(Q(2 ** (3 * J))) * (1 - 1 / root(Q(8))))
    return lo(value)


def saving(m, r):
    return lo(Q(m * r, 2) * (direction(m, r, 1) + direction(m, r, r) / up(Q(r))))


rows = [
    (15, 1, 37372, 34625, 180),
    (15, 2, 63756, 60015, 145),
    (27, 1, 68934, 64372, 192),
    (27, 2, 117637, 112006, 141),
]
if __name__ == "__main__":
    for m, r, u, k, b in rows:
        assert saving(m, r) > Q(u, 1000)
        assert (u - k) ** 4 >= (2 * b) ** 4 * (m * r) ** 3 and b > 125
        print(
            "PASS", m, r, "outer >", u, "middle <=", k, "constant", b, "in thousandths"
        )
~~~

### `ternary.py`

~~~python
"""Check all the ternary blocks from the label permutations."""

from fractions import Fraction as Q
from itertools import permutations


def splits(tree):
    if type(tree) is int:
        return (tree,), []
    a, x = splits(tree[0])
    b, y = splits(tree[1])
    return a + b, [(a, b)] + x + y


def H(tree, perm):
    n = len(perm)
    assert sorted(perm) == list(range(n))
    seq, cuts = splits(tree)
    assert seq == tuple(range(n)) and len(cuts) == n - 1
    return [
        [
            sum(
                (perm[x] in c and perm[y] in d) - (perm[x] in d and perm[y] in c)
                for x in a
                for y in b
            )
            for c, d in cuts
        ]
        for a, b in cuts
    ]


def join(*ms):
    return [[x for part in row for x in part] for row in zip(*ms, strict=True)]


def T(m):
    return [list(c) for c in zip(*m, strict=True)]


def check_psd(H, p, q):
    A = [
        [
            (i == j) * p[i] - sum(Q(a * b, d) for a, b, d in zip(x, y, q, strict=True))
            for j, y in enumerate(H)
        ]
        for i, x in enumerate(H)
    ]
    assert len(A) == len(p)
    for k in range(len(A)):
        assert A[k][k] >= 0
        if not A[k][k]:
            assert not any(A[k][k:])
            continue
        for i in range(k + 1, len(A)):
            for j in range(k + 1, len(A)):
                A[i][j] -= A[i][k] * A[k][j] / A[k][k]


def rotate(U, i):
    return U[i:] + U[:i]


def blocks(slots):
    return [row for r in slots for row in join(*r)]


def negate_rows(M, indices):
    return [[(-x if i in indices else x) for x in row] for i, row in enumerate(M)]


def examples(s, d):
    A = [[2, 0], [0, s]]

    def B(a, b):
        return [[-1, a], [b, 0]]

    K = rotate([A, B(1, -s), B(-1, s)], d)
    J = rotate([B(-1, s), B(1, -s), A], d)
    L = blocks([K, J])
    C = rotate([A, B(1, s), B(-1, -s)], d)
    F = rotate([A, B(s, 1), B(s, -1)], d)
    V = blocks([rotate(F, i) for i in range(3)])
    return [
        K[0],
        blocks([K]),
        L,
        join(L, negate_rows(L, [3])),
        blocks([rotate(C, i) for i in range(3)]),
        join(V, negate_rows(V, [1, 3, 5])),
    ]


def main():
    assert __debug__
    allowed = {
        tuple(x for row in H((0, (1, 2)), p) for x in row)
        for p in permutations(range(3))
    }
    assert len(allowed) == 6
    v = Q(7, 5)
    cert = [
        ([2, 1], [2, 1], 3000),
        ([Q(28, 5), Q(11, 5)], [Q(5, 3), 1] * 3, 7900),
        ([4, 2] * 2, [3, 1] * 3, 12000),
        ([8, Q(10, 3)] * 2, [3, 1] * 6, 23334),
        ([6 / v, 2 / v] * 3, [3 * v, v] * 3, 16972),
        ([Q(46, 5) / v, Q(22, 5) / v] * 3, [Q(5, 2) * v, v] * 6, 29272),
    ]
    arrays = [examples(s, d) for s in [-1, 1] for d in range(3)]
    for group, (p, q, u) in zip(zip(*arrays, strict=True), cert, strict=True):
        for M in group:
            assert len(M) == len(p) and all(len(row) == len(q) for row in M)
            for i in range(0, len(p), 2):
                for j in range(0, len(q), 2):
                    assert (
                        tuple(M[i + s][j + t] for s in range(2) for t in range(2))
                        in allowed
                    )
            check_psd(M, p, q)
        assert all(
            sum(M[i][j] for M in group) == 0
            for i in range(len(p))
            for j in range(len(q))
        )
        assert min(p + q) > 0 and 500 * sum(p + q) <= u
        print("PASS", len(p) // 2, "by", len(q) // 2, "price at most", u, "/ 1000")
    a, b, c, d, e, f = [v[2] for v in cert]
    assert [2 * a + b + 20725, a + 3 * b + 33315, 6 * b + e, 6 * b + d + c + f] == [
        34625,
        60015,
        64372,
        112006,
    ]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
~~~

### `five.py`

~~~python
"""Exact finite certificate for arrays of five-tip cells. Python 3.10 or later."""

from math import prod

if not __debug__:
    raise RuntimeError("Enable assertions")

cuts = [("01", "234"), ("0", "1"), ("2", "34"), ("3", "4")]


def cell(word, i, j):
    assert sorted(word) == list("01234")

    def m(a, b):
        return sum(word[int(d)] in cuts[j][b] for d in cuts[i][a])

    return m(0, 0) * m(1, 1) - m(0, 1) * m(1, 0)


def weights(exponent):
    f = {(0, 0): 1}
    for _ in range(10):
        new = {}
        for (s, t), v in f.items():
            for i in range(10):
                key = (s - i) % 10, (t + 2**i) % 11
                new[key] = new.get(key, 0) + v
        f = new
    D = []
    for s in range(10):
        assert len({f[s, t] for t in range(1, 11)}) == 1
        D.append(f[s, 0] - f[s, 1])

    def mul(A, B):
        return [sum(A[j] * B[i - j] for j in range(10)) for i in range(10)]

    a, b, n = [1] + [0] * 9, D, exponent
    while n:
        if n % 2:
            a = mul(a, b)
        n //= 2
        if n:
            b = mul(b, b)
    return D, [x * 10**8 // 11 ** (5 * exponent) for x in a]


cases = [
    (
        1,
        3492,
        [
            "03241 03412 23014 12043 41320 14203 30421 40213 42130 21034",
            "30421 31240 40132 14203 02413 42013 14320 23104 03124 21340",
            "42130 12340 30214 30124 40213 13042 23041 04312 14320 21403",
        ],
        [
            129178,
            16835,
            43408,
            17815,
            31584,
            9966,
            15716,
            11848,
            34787,
            9043,
            14678,
            9578,
            35235,
            9201,
            15906,
            9701,
        ],
    ),
    (
        2,
        1461,
        [
            "30241 41302 14302 31402 02143 42031 23140 02134 04213 31240",
            "41320 02431 42103 23014 02314 04312 13024 41230 31240 30142",
            "04213 41203 13402 42031 03412 30241 21034 04321 21043 23140",
            "02431 40132 42031 23104 40321 12304 31420 04213 31204 13024",
            "40213 12034 04321 31204 24031 03214 12043 30412 41320 32140",
            "31402 03241 30421 02143 31402 02134 42031 24103 41203 14230",
        ],
        [
            93080,
            16567,
            36107,
            17099,
            98819,
            17967,
            33529,
            19976,
            58520,
            13120,
            21045,
            13706,
            58429,
            14518,
            26211,
            13162,
            62264,
            13502,
            24560,
            14111,
        ],
    ),
]


def check(r, exponent, books, diagonal):
    assert r in (1, 2) and exponent >= 1000 and len(books) == 3 * r
    D, W = weights(exponent)
    assert D == [42470, 35870, -32770, 1880, -760, -37654, -925, -17590, -88540, 98020]
    P = diagonal[: 4 * r]
    Q = diagonal[4 * r :]
    assert len(Q) == 12 and min(P + Q) > 0
    books = [row.split() for row in books]
    assert all(len(w) == 10 for w in books)
    rows = range(len(P))
    cols = range(len(Q))
    denom = prod(Q)
    for f in range(10):
        B = [[0] * 12 for _ in rows]
        for i in rows:
            for j in cols:
                words = books[(i // 4) * 3 + j // 4]
                H = [cell(w, i % 4, j % 4) for w in words]
                assert sum(H) == 0 and max(map(abs, H)) <= 4
                B[i][j] = sum(W[s] * H[(f + s) % 10] for s in range(10))
        S = [
            [
                (i == h) * P[i] * 10**8 * denom
                - sum(B[i][j] * B[h][j] * (denom // Q[j]) for j in cols)
                for h in rows
            ]
            for i in rows
        ]
        for i in rows:
            assert S[i][i] > 0
            for h in range(i + 1, len(P)):
                for j in range(i + 1, len(P)):
                    S[h][j] = S[h][j] * S[i][i] - S[h][i] * S[i][j]
    # Error < 10^-6 per entry and at most 96 entries.
    assert sum(diagonal) + 2 <= [20725, 33315][r - 1] * 20
    print("PASS", r, "by 3, exponent", exponent, "half trace", sum(diagonal), "/ 20000")


if __name__ == "__main__":
    assert [z[0] for z in cases] == [1, 2]
    for z in cases:
        check(*z)
~~~

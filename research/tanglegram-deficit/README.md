# A lower bound for the crossing deficit of every tanglegram

For two rooted binary trees on the same $n$ labels, allow the two children of each internal node to be ordered independently. Let $\operatorname{crt}(T)$ be the fewest disagreements between the two resulting leaf orders, and $\gamma(n)$ its maximum over tanglegrams. I obtain, for **every integer $n\ge7$**,

$$
\boxed{\quad \tfrac12\binom n2-\gamma(n)\ \ge\
  0.8935\, n - 0.6785\sqrt{2n}.\quad}
$$

In particular the liminf of the deficit divided by $n$ is at least **0.8935**. The finite argument also gives **$\gamma(22)\le98$ and $\gamma(23)\le108$**. The earlier [PR 307](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/307) gives 99 and 109. These are universal upper bounds on crossings. Neither equality nor a new record witness is asserted. This is independent research for review on the [combinatorial question](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number). It is outside the desk's automatic single-witness test.

The proof has a mathematical part and a small integer calculation. A sibling pair wholly inside one child of a split can force a coefficient of weight two even when the pair is not common to the two trees. Accounting for both children simultaneously gives a useful lower bound on the variance. Counting these pairs inside a subtree also gives an effective size that works in an induction over **all** orders.

## 1. Credit and setting

The signed ancestor matrix is from [Czabarka, Liu and Székely](https://arxiv.org/abs/2307.04309). See also [Anderson et al.](https://arxiv.org/abs/1709.08119). The public discussions at Left to Solve supply important ingredients.

- [t-choudhury, 128](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/128) and [307](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/307) use determinant mass, splitting integer coefficients into independent signs, cherry optimization and two directional screens.
- [TheBeems, 233](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/233) enforces disjoint child capacities. [ajghergich, 305](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/305) and [t-choudhury, 308](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/308) and [309](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/309) use projected colour profiles. The latter two give 120 and 130 at 24 and 25, also recovered below.
- [npnelson, 291](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/291) gives a deficit lower bound of $(n-1)/2$ alongside a construction in the other direction. Only the lower-bound direction is treated here.

These links identify prior work, without assigning acceptance status to an open review. The scripts here were written for this argument. They require no contributed code, external data or network.

Fix reference child orders. The coefficient $D_{uv}$ for left and right internal nodes $u,v$ is the determinant of the $2\times2$ table of matched leaf counts between their children. It counts agreeing minus disagreeing pairs with precisely those two lowest common ancestors. A flip changes only its node's sign. Thus

$$
B=\max_{x_u,y_v=\pm1}\sum D_{uv}x_uy_v,\qquad
\operatorname{crt}(T)=(\tbinom n2-B)/2 .
$$

A **cherry** is a pair of sibling leaves. Write $H$ and $C$ for their counts in the left and right trees. Each left cherry row has exactly one nonzero entry of magnitude one. Choose independent fair signs for the other rows. Each cherry row can now align its single entry with the rest of its column. Optimizing the column signs gives

$$
B\ge H+\sum_v \mathbb E\left|\sum_{u\text{ not a cherry}}D_{uv}\varepsilon_u\right|.
\tag{1}
$$

Dependence between columns is harmless by linearity. This counts a shared cherry just once.

## 2. A split with two colours

Fix a right node and colour its two children red and blue, with sizes $a,b$. Ignore other labels. Write $i,j$ for the numbers of left cherries entirely in the red and blue sets and $z$ for those crossing the split. The total number wholly in this subtree is $h=i+j+z$ and

$$
0\le z\le\min(a-2i,b-2j).
$$

Let $W(m,k)$ be the expected absolute sum of $k$ independent signs of magnitude two and $m-2k$ of magnitude one. Write $w(m)=W(m,0)$. A lower bound for this column's expectation in (1) is

$$
p(a,b,i,j,z)=W(m,i+j),\qquad
m=\max\{a+b-\gcd(a,b)-z,\ 2(i+j),\ a-z+j,\ b-z+i\}.
\tag{2}
$$

Here is the argument. Let the remaining absolute coefficients be $d_u$. First, $\sum d_u\ge a+b-\gcd(a,b)-z$. For a split of two colour-count vectors with gcds $g_1,g_2$ and parent gcd $g$, the determinant magnitude is at least $g_1+g_2-g$. For parallel vectors the difference is zero, including the zero vector with gcd zero. Otherwise the magnitude is at least $g_1g_2\ge g_1+g_2-1$. Telescope and remove the $z$ crossing cherry entries.

For the other bounds contract each left cherry. A contracted leaf can carry two red marks, two blue, one of each, just one mark, or none. Exactly $z$ carry both colours. For each red or blue mark outside those $z$ leaves, go upwards to its **first ancestor with both colours present**. This exists and the incoming child carrying the mark is monochromatic after ignoring unmarked leaves. In particular a double travels together. At such an ancestor consider just the marks arriving for the first time.

- For one monochromatic child with $r$ arriving red marks facing a mixed child, the determinant magnitude is at least $r$. This covers two units for each arriving red double. The same holds with the colours exchanged.
- For two monochromatic children of opposite colours with $r,s>0$ marks and $i',j'$ doubles, the coefficient is $rs$. It covers $2(i'+j')$. If both counts of doubles are positive, use $4i'j'\ge2(i'+j')$. If one is zero, use $rs\ge\max(r,s)$. Also $rs\ge r+j'$ and $rs\ge s+i'$ since $r(s-1)\ge\lfloor s/2\rfloor$ and symmetrically.
- For two mixed children there are no first arrivals. No charge is required.

Thus each coefficient can reserve a separate weight two for every double arriving there. The overall mass is at least both $a-z+j$ and $b-z+i$ by summing the separate inequalities. These mass bounds are alternatives, not cumulative charges.

Conditional on the other terms, a fair sign of magnitude $d$ has at least as large an expected absolute sum as any mean-zero replacement supported on $[-d,d]$, by the chord inequality for a convex function. Split each coefficient into its reserved twos and the remaining ones with independent signs. Discard excess unit signs by Jensen's inequality. This proves (2).

## 3. Finite bounds from both directions

Let $S(n,h,c)$ be the least sum of (2) in the following relaxation. A right tree on $n$ leaves has $c$ cherries and $h$ wholly contained opposite cherries. Start with $S(1,0,0)=0$. Minimize

$$
S(a,i,c_1)+S(b,j,c_2)+p(a,b,i,j,z)
$$

over $a+b=n$, $a,b\ge1$, $h=i+j+z$, $c=c_1+c_2+[n=2]$ and the capacity constraint in §2. All realized trees and matchings induce feasible assignments. Some abstract assignments may be unrealizable, which can only lower the minimum. By applying (1) on both sides,

$$
B\ge \min_{H,C}\max\{H+S(n,H,C),\ C+S(n,C,H)\}.
$$

[finite.py](finite.py) uses integer convolutions with a common denominator $2^{64}$ for $n\le64$. The number of signs in (2) is $m-i-j\le n$. For example $a-z+j-i-j\le a$ and the other terms have the same bound by $n$.

| Leaves | Lower bound for $B$ | Upper bound for $\gamma$ |
|---:|---:|---:|
| 22 | 34183/1024 | 98 |
| 23 | 72737/2048 | 108 |
| 24 | 141/4 | 120 |
| 25 | 39625/1024 | 130 |
| 26 | 327397/8192 | 142 |

[controls.py](controls.py) independently enumerates both sets of child orders through six leaves. It checks (2) against each exact column average and both directions against the actual minimum crossings. It uses one right tree of each unlabelled shape, all left trees on the fixed labels, and unordered children before taking all layouts. The 6,019 cases give maxima 0, 0, 1, 2 and 4 for sizes 2 through 6.

## 4. A walk estimate

Give the two children **effective sizes** $A=a+2i$ and $G=b+2j$, exchanging children to ensure $A\ge G$. The parent's effective size is $X=n+2h=A+G+2z$. Set $v=A-z$. From (2), retaining the $i$ red doubles and splitting blue doubles as needed gives

$$
p\ge W(a-z,i),\qquad (a-z-2i)+4i=v.
\tag{3}
$$

When $A=G$ and $i+j>0$ the variance of the walk in (2) is at least $\max(A-z+3j,G-z+3i)\ge v+3$. This follows from its two mass terms $a-z+j$ and $b-z+i$. We will use the weaker $v+2$. When $A=G$ and $i+j=0$, $p\ge w(v)$.

For any sum of $r$ single signs and $k$ double signs of variance $v=r+4k\ge8$, put $q=\lfloor v/8\rfloor$. Its expected absolute value is at least

$$
L(v)=2w(2q)\left(1+\frac{v-8q}{16q}\right).
\tag{4}
$$

To see this, use the elementary integral for absolute value. With the positive normalization $K=(\int_0^\infty(1-\cos t)t^{-2}dt)^{-1}$, a change of scale gives $|x|=K\int_0^\infty (1-\cos(tx))t^{-2}dt$. Write $F(s)=K\int_0^\infty(1-|\cos t|^s)t^{-2}dt$. This is increasing and concave in $s>0$ and $F(2m)=w(2m)$. Replacing the product of cosines by its absolute value and applying weighted arithmetic–geometric mean with weights $r/v,4k/v$ gives the lower bound

$$
\frac r v F(v)+\frac{4k}{v}\,2 F(v/4).
$$

Indeed the weighted geometric mean of $|\cos t|^v$ and $|\cos 2t|^{v/4}$ is the absolute product. Zero weights may be omitted. For even integers $w(2m)=2m\binom{2m}m/4^m$ by the binomial formula. It follows that $w(2m+2)=(1+1/(2m))w(2m)$, so $w(2m)/\sqrt{2m}$ increases. At each endpoint $v=8q$ we have $F(v)=w(8q)\ge2w(2q)$ and $2F(v/4)=2w(2q)$. Interpolate between the endpoints for each concave term to obtain (4).

The chords in (4) increase. Also $1+x/2\ge\sqrt{1+x}$ for $x\ge0$, hence $L(v)/\sqrt v\ge w(2q)/\sqrt{2q}$. In particular, for $v\ge272$,

$$
L(v)\ge\frac{w(68)}{\sqrt{68}}\sqrt v
\ge 1.357(2-\sqrt{2})\sqrt v .
\tag{5}
$$

The last comparison is checked with rational arithmetic using $\sqrt2\ge1.41421$. For $0\le v<56$ the program uses the minimum of $W(v-2k,k)$ over $0\le4k\le v$ in place of $L(v)$. It checks $L(v)\ge\sqrt{v/2}$ for all $0\le v<272$ under this convention.

## 5. From finite arithmetic to every order

Orient the trees so $H\ge C$. Charge one for each right cherry and sum (2) at all internal nodes. This total $T$ is at most $B$ by (1). Put $\alpha=1.787$ and $\beta=1.357$. We show

$$
T\ge\alpha n-\beta\sqrt{X},\qquad X=n+2H
$$

for $n\ge7$. Intermediate subtrees can have opposite cherries paired with leaves outside them. In those subtrees only wholly contained opposite cherries are counted.

**Finite part.** [bound.py](bound.py) first minimizes $T$ for $n\le64$ at each $h$ by the split recurrence in §3, dropping the $c$ index and adding $[n=2]$ at the current node. This proves the desired comparison directly for $7\le n\le64$. For effective sizes $X\le64$, minimize $T-\alpha n$ at fixed $X$ across this table. For $65\le X<1360$, extend this array of lower bounds $M$ by minimizing

$$
M(A)+M(G)+L(A-z)
$$

over $X=A+G+2z$ with $1\le G\le A$ and $0\le z\le G$. This contains all feasible decompositions. For $A=G$ and $v\ge56$, substitute $\min(w(v),L(v+2))$ for $L(v)$ using §4. Every entry is rounded **down** on a scale of $10^{12}$. The test uses integer square roots rounded down in $M(X)+\beta\sqrt X$.

Only $X=1,3,12$ have a negative comparison, always by less than $1/2$. Above 64 the smallest scaled margin is 49,829,841 at 128. The size-12 exception is covered for raw $n\ge7$ by the first table.

**Induction.** Suppose $X\ge1360$. Then $A\ge X/4\ge340$. By the child estimates it suffices to pay

$$
\beta(\sqrt A+\sqrt G-\sqrt X)
\le \beta(2\sqrt A-\sqrt{4A-2v})
=\frac{\beta v}{\sqrt A+\sqrt{A-v/2}}
$$

out of the column contribution. For fixed $A,z$ the left expression increases in $G$ up to $G=A$.

- If $v\ge272$, then $A\ge v$ and the right expression is at most $\beta(2-\sqrt2)\sqrt v$, covered by (3) and (5).
- If $0<v<272$, then $A/v\ge5/4$. The denominator divided by $\sqrt v$ is at least $\sqrt{5/4}+\sqrt{3/4}>1.97>\sqrt2\,\beta$. Use $L(v)\ge\sqrt{v/2}$. Zero needs no payment.
- If a child has an exceptional effective size, it must be $G\le12$. Include its loss of at most $1/2$ in the payment. The total needed is at most $\beta\sqrt{12}+1/2<6$, while $v\ge328$ gives more than 6 from (5).

This closes the induction. At the root $X\le2n$. Divide by two in the signed agreement formula to obtain the stated deficit bound.

## Reproduction

From this directory, with Python 3.10 or later and assertions enabled, run

```sh
python3 -I -B bound.py
python3 -I -B finite.py
python3 -I -B controls.py
```

These computations certify the finite inequalities in the mathematical argument. The analytic steps require mathematical review. No proof assistant or production acceptance is claimed.

Prepared for sturdy4days with OpenAI Codex, model `gpt-6.3-astra`, 12 December 2026.

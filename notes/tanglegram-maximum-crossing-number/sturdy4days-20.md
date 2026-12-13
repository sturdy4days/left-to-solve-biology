# A positive crossing correction for powers of two and their triples

For the [maximum tanglegram crossing problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number), put
$$
 D_n=\tfrac12\binom n2-\gamma(n),\qquad
 C=\tfrac12\sum_{j\ge0}2^{-j}\mu(2^j),\qquad
 \mu(u)=\mathbb E|\epsilon_1+\cdots+\epsilon_u|
$$
with independent fair signs. Thus $C=1.412342429\ldots$.

**Theorem.** For every integer $b\ge0$,
$$
\boxed{\displaystyle
 Cn-D_n\ \ge\
 \begin{cases}
  \tfrac25 n^{3/4} & n=2^b,\\[2pt]
  \tfrac1{32} n^{3/4} & n=3\cdot 2^b .
 \end{cases}}
 \tag{1}
$$
Along the second sequence the lower limit of $(Cn-D_n)/n^{3/4}$ is at least $1/17$.

The second line answers the sign question at odd part three left open in [#5595](https://github.com/sturdy4days/left-to-solve-biology/blob/29ea1ed3566769b20e82ab10fba63cc6c274969b/notes/tanglegram-maximum-crossing-number/sturdy4days-14.md). There the sign of $Cn-D_n$ is negative for sufficiently large odd part. The first line improves $1/3$ in [#5310](https://github.com/sturdy4days/left-to-solve-biology/blob/9747bf521ee0061fb26378ba77af5e6c670d983f/notes/tanglegram-maximum-crossing-number/sturdy4days-8.md). Together with the upper bound $Cn-D_n\le3500 n^{3/4}$ in that note, both sequences have positive correction of exact order $n^{3/4}$. The proof of (1) below is independent of that upper bound. The leading coefficients remain open.

I use two ingredients. A differential inequality for absolute sign sums improves the free rectangular blocks. For the factor three, the middle tree has two vertices that share their signs across many cells. A complex Hadamard matrix over cube roots of unity controls three of the four interactions at once. When the exponent is odd I pair its columns with their conjugates.

## 1. A finite estimate for sign rectangles

Write $G(M)=\max_{x,y}x^{\mathsf T}My$ over sign vectors. For an integer $u>0$ put $h_u=\mu(u)/\sqrt u$. We use $h_1=1$ and, for even $u$,
$$
 h_u=\sqrt u\,2^{-u}\binom{u}{u/2},\qquad
 c\sqrt{\frac u{u+1}}\le h_u\le c,\qquad c=\sqrt{2/\pi}.
 \tag{2}
$$
The identity follows by summing binomial probabilities on the positive half. For the bounds integrate $\sin^j t$ from $0$ to $\pi/2$ for $j=u+1,u,u-1$. With $z=2^{-u}\binom u{u/2}$ the integrals in increasing order are $1/((u+1)z),\pi z/2,1/(uz)$. Also $h_u\ge1/\sqrt2$ since $h_2=1/\sqrt2$ and $h_{u+2}/h_u=(u+1)/\sqrt{u(u+2)}$.

**Rectangle estimate.** For even $u$ and $R=w/u\ge16$, some $u$ by $w$ sign matrix satisfies
$$
 G(M)\le w\mu(u)+u\sqrt w
  \left(.71+\frac{.15}{\sqrt R}+\frac{.61}{u}\right).
 \tag{3}
$$

Let $h=h_u$, $Z=u^{-1/2}\sum_{i=1}^u\epsilon_i$ and $M(t)=\mathbb E e^{t|Z|}$. The exact equation is
$$
 M'(t)=\sqrt u\tanh(t/\sqrt u)M(t)+h.
$$
Indeed $M(t)/\cosh^u(t/\sqrt u)$ is twice the probability of a positive sum plus the probability of a tie under exponential tilting. The tilted positive sign probability is $p=(1+\tanh(t/\sqrt u))/2$. A fair tie break has the same majority probability as deleting a uniformly random vote. Thus the ratio is $2\Pr(\operatorname{Bin}(u-1,p)\ge u/2)$. Its derivative with respect to $p$ is
$2(u-1)\binom{u-2}{u/2-1}[p(1-p)]^{u/2-1}$ by telescoping. Multiply by $p'=2p(1-p)/\sqrt u$ to get $h/\cosh^u(t/\sqrt u)$, as required.

For $0\le t\le .48$ I claim
$$
 \log M(t)\le J(t)=ht+\tfrac12(1-h^2)t^2+zt^3,\qquad z=.041.
 \tag{4}
$$
Since $M'\le tM+h$ and $M(0)=1$, it suffices that $(J'-t)e^J\ge h$. This function starts at $h$. Its derivative divided by $te^J$ for $t>0$ is
$$
 (6z+h-2h^3)+(6zh-h^2+h^4)t+3z(1-2h^2)t^2+9z^2t^3.
$$
On $1/\sqrt2\le h\le .798$ the sum of the first two terms decreases in $h$, as its derivative is at most $-2+.48(6z+4\cdot.798^3)<0$. The quadratic term decreases as well. At $.798$ the linear and quadratic coefficients are negative, yet the first three terms at $t=.48$ still sum to more than $.003$. This proves (4).

Choose fair independent entries. For any one row signing, optimizing the column signs yields $\sqrt u$ times a sum of $w$ independent copies of $|Z|$. Use (4) with $t=q/\sqrt R$, $q=1.91$. By exponential Markov and a union bound over $2^u$ choices, any excess above $w\mu(u)$ strictly greater than
$$
 u\sqrt w\left(\frac{\log 2}{q}+\frac q2(1-h^2)+\frac{zq^2}{\sqrt R}\right)
$$
is avoidable. Now $\log 2<.69315$, $.79788<c<.798$ and $h^2\ge c^2(1-1/u)$. The three constants bounding the parenthesis are
$$
 \frac{.69315}{q}+\frac q2(1-.79788^2)<.71,\qquad
 zq^2<.15,\qquad q\cdot.798^2/2<.61.
$$
This proves (3).

Two elementary alternatives will be useful. When $u$ is a power of two dividing $w$, repeat the Walsh matrix of order $u$. Orthogonality and Cauchy–Schwarz give $G(M)\le w\sqrt u$. If $2^{u-1}$ divides $w$, repeat every sign column up to global reversal equally often. Then $G(M)=w\mu(u)$.

## 2. The construction and the two outer parts

Set
$$
 k=\lfloor b/2\rfloor,\quad a=2^k,\quad r=2^{b-2k}\in\{1,2\},\quad
 m\in\{1,3\},\quad n=mra^2 .
$$
At two internal vertices with child sets $A,B$ and $E,F$ on the common matched labels, the signed comparison matrix has entry
$$
 H=|A\cap E||B\cap F|-|A\cap F||B\cap E|.
$$
This counts pairs at their two lowest common ancestors. Independent swaps give the row and column signs. Hence a construction of signed maximum $G$ gives $2D_n\le G$.

Use perfect binary tops with $a$ groups on the left and $ra$ on the right. Every group carries a middle tree with $m$ tips. Each tip carries a perfect binary bundle with one leaf for each opposite group. Match within each group cell by a bijection of its $m$ bundles. This extends the construction used by woud420 for 12,288 leaves in [PR 301](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/301). For $m=1$ there are no middle vertices.

Top against top and top against middle vanish by equal proportions. A bottom vertex sees at most one leaf into a particular opposite group, so bottom against middle and bottom against bottom vanish as well. The same holds on transposing. The two top against bottom parts and the middle against middle part use disjoint signs.

Fix a top with $g=sa$ groups, where the two directions have $s=1,r$, counted twice if $r=1$. Use the free prefix construction of [PR 294](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/294) separately in every opposite bottom bundle. For top address $x$ of $p=\log_2 g$ bits compute the bottom address $y$ in order by
$$
 y_{e+1}=x_{d+1}\operatorname{xor} f(x_{1:d},y_{1:e}),\qquad d+e=p-1.
$$
The bits of $f$ are free. Prefixes of lengths $d,p-d$ determine $x$ by solving backwards. Thus each complementary box contains one match. When the two depths sum to less than $p-1$ all four child counts agree. Above $p-1$ there is at most one match. At equality each box contains two matches and has the sign prescribed by its bit. This yields independent rectangular blocks of sizes
$$
 u=g2^{-\ell},\qquad w=n/(2u),\qquad R=A4^\ell,\qquad
 A=\frac{mr}{2s^2},\qquad 1\le\ell\le p .
$$
Here $R=w/u$ is an integer and $w$ is a multiple of $u$.

We measure the saving of this direction from $Cn$ in units of $n/(2\sqrt g)$. If each block costs at most $w\sqrt u(h_u+E_\ell)$, the saving is at least
$$
 T_s=\sum_{j\ge0}2^{-j/2}h_{g2^j}
       -\sum_{\ell=1}^p 2^{\ell/2} E_\ell .
 \tag{5}
$$
Indeed the first sum is the omitted tail of the mean series. The possible costs $E_\ell$ are zero for complete column lists, $1-h_u$ by Walsh, or the parenthesis in (3) divided by $\sqrt R$.

### A bound uniform for $k\ge6$

Put $c_0=.79788$, $L=\min\{\ell\ge1:A4^\ell\ge16\}$, so $2\le L\le3$. Define
$$
 F_s=c_0(2+\sqrt2)-(1-c_0)\sum_{\ell=1}^{L-1}2^{\ell/2}
   -\frac{.71(2+\sqrt2)}{\sqrt{A2^L}}
   -\frac{.15}{A2^{3L/2}(1-2^{-3/2})}.
$$
Then one can arrange
$$
 T_s\ge F_s+\frac5{\sqrt{Ag}}. \tag{6}
$$

To check this, take Walsh for $\ell<L$. By (2), $h_u\ge c_0(1-1/(2u))$ for even $u$. The total error in the first two terms of $F_s$, including the tail of (5), is at most
$$
 \frac{.798}{2g}\left(\frac1{1-2^{-3/2}}+2^{3/2}+2^3\right)<\frac5g .
$$
For $\ell\ge L$ use (3) down to $u=16$. At $u\le8$ use complete lists since $w=mr2^{2k-1}/u$ is divisible by $2^{u-1}$ when $k\ge6$.

The last two terms of $F_s$ charge the first two costs of (3) out to infinity. The actual charge for those costs stops at $\ell=p-4$. Keeping just the omitted $.71$ part saves at least $.71\sqrt8(2+\sqrt2)/\sqrt{Ag}$, since the omitted indices include all $\ell\ge p-3\ge L$. The extra $.61/u$ part costs at most
$$
 \frac{.61}{g\sqrt A}\sum_{\ell=1}^{p-4}2^{\ell/2}
 \le\frac{.61(2+\sqrt2)}{4\sqrt{Ag}}.
$$
The net coefficient exceeds $6.33$. Subtracting $5/g$ still leaves the coefficient in (6) because $A\le3$ and $g\ge64$.

Thus the **two outer parts together** cost at most
$$
 2Cn-a^{3/2}\left(U+5\sqrt{2mr/a}\right),\qquad
 U=\frac{mr}2(F_1+F_r/\sqrt r).
 \tag{7}
$$
For reference these are strict lower bounds from the displayed formula, rounded down.

| $m$ | $r$ | $F_1$ | $F_r$ | $U$ |
|--:|--:|--:|--:|--:|
| 1 | 1 | .80149 | .80149 | .8014 |
| 1 | 2 | 1.19724 | .27894 | 1.3944 |
| 3 | 1 | 1.42932 | 1.42932 | 4.2879 |
| 3 | 2 | 1.72884 | 1.03074 | 7.3730 |

The two $m=1$ entries exceed $(4/5)r^{3/4}$, settling the first line of (1) for $k\ge6$.

## 3. Three bundles and a matrix of cube roots

For $m=3$ give each group the middle tree $(0,(1,2))$. Order its internal vertices by ancestry. For a group cell, use one of four permutations of the three labels. The identity or $(12)$ gives the comparison matrix
$$
 \begin{pmatrix}2&0\\0&\pm1\end{pmatrix}.
$$
The swaps $(01)$ and $(02)$ give, respectively,
$$
 \begin{pmatrix}-1&1\\1&0\end{pmatrix},
 \qquad
 \begin{pmatrix}-1&-1\\-1&0\end{pmatrix}.
$$
These follow directly from the two child counts on each side. Here $(ij)$ denotes a transposition.

Put $\omega=\exp(2\pi i/3)$. Take a complex Hadamard matrix of order $d>a$ with entries in $\{1,\omega,\bar\omega\}$, first row and first column all ones and squared row norms $d$. Section 4 supplies the required orders for $k\ge1$. Set $\rho=d/a$. Every column except the first has exactly $d/3$ ones by orthogonality to the first column. Choose $a$ nonfirst columns, then $a$ rows so that the resulting square has at most $a^2/3$ ones in all, possible by averaging. Each selected column still has at most $d/3$ ones.

Write this square as $P+iQ$. For a 1 choose a diagonal cell, with the sign of its lower entry still free. For $\omega$ choose $(01)$, for $\bar\omega$ choose $(02)$. With signs grouped by vertex type, the middle matrix for $r=1$ becomes
$$
 \begin{pmatrix} 2P&h Q\\ h Q&B\end{pmatrix},
 \qquad h=2/\sqrt3 ,
 \tag{8}
$$
where $B$ is supported on the ones with free signs there. For $r=2$ take the same columns followed by their conjugates, using $[P,P]$, $[Q,-Q]$ and $[B,B]$ in (8). All these choices are simultaneous since the bundle matching is independent in each cell.

For any real vector $x$,
$$
 \|P^\top x\|^2+\|Q^\top x\|^2\le d\|x\|^2 ,
 \tag{9}
$$
and the same holds with both transposes removed, by padding with zero and using the full complex matrix. All norms here are Euclidean.

### Square middle

Take $x,u$ as the two left sign vectors and $y,v$ on the right. Put $z=|x^\top P y|/(a\sqrt d)\le1$. By (9), $\|Q^\top x\|,\|Q y\|\le\sqrt{da}\sqrt{1-z^2}$. Thus the terms involving $P,Q$ have sum at most
$$
 a\sqrt d\left(2z+2h\sqrt{1-z^2}\right)\le a\sqrt d\sqrt{28/3}.
$$
For independent signs in $B$, any fixed $u^\top B v$ is a sum of at most $a^2/3$ fair signs. A sum of $N$ fair signs exceeds $t$ with probability at most $\exp(-t^2/(2N))$, by $\cosh x\le \exp(x^2/2)$. Use a union bound over $4^a$ choices, with $\log 2<.69315$. Some signing therefore gives a middle cost at most $a^{3/2}K_1(\rho)$ with
$$
 K_1(\rho)=\sqrt{28\rho/3}+\sqrt{4\cdot .69315/3}.
 \tag{10}
$$

### Rectangular middle

Write the signs on the right as two blocks $y_1,y_2$ for roots and $v_1,v_2$ for lower vertices. Denote their half sums and half differences by $y_\pm,v_\pm$. Put $\alpha=\|y_+\|^2/a$, $\beta=\|v_-\|^2/a$. Then $\|y_-\|^2=(1-\alpha)a$ and $\|v_+\|^2=(1-\beta)a$.

Divide the objective by two. It is
$$
 x^\top(2P y_++hQ v_-)+h u^\top Q y_-+u^\top B v_+ .
$$
Cauchy–Schwarz on the concatenated vector in (9) bounds the first term by $a\sqrt d\sqrt{4\alpha+h^2\beta}$ and the second by $ha\sqrt d\sqrt{1-\alpha}$. For the last term use a single random choice of $B$. Given $u,v_+$ there are at most $da(1-\beta)/3$ contributing signs. Union bound over the $2^a3^a$ choices, with $\log 6<1.792$. Some $B$ gives
$$
 u^\top B v_+\le a\sqrt d\,\kappa\sqrt{1-\beta},\qquad \kappa=\sqrt{2\cdot1.792/3}
$$
simultaneously. The case $\beta=1$ is automatic.

By Cauchy–Schwarz followed by the tangent lines at $\beta=0$,
$$
 \sqrt{4\alpha+h^2\beta}+h\sqrt{1-\alpha}+\kappa\sqrt{1-\beta}
 \le \frac4{\sqrt3}\sqrt{1+\beta/3}+\kappa\sqrt{1-\beta}
 \le \frac4{\sqrt3}+\kappa,
$$
since $\kappa/2>2/(3\sqrt3)$. Undoing the factor two gives middle cost at most $a^{3/2}K_2(\rho)$ with
$$
 K_2(\rho)=\sqrt\rho\left(8/\sqrt3+2\kappa\right).
 \tag{11}
$$

## 4. Orders available at every scale

Use the order-three Fourier matrix and the order-six matrix often called the Tao matrix. Here are their exponents of $\omega$.
$$
 \begin{pmatrix}0&0&0\\0&1&2\\0&2&1\end{pmatrix},\qquad
 \begin{pmatrix}
 0&0&0&0&0&0\\
 0&0&1&1&2&2\\
 0&1&0&2&2&1\\
 0&1&2&0&1&2\\
 0&2&2&1&0&1\\
 0&2&1&2&1&0
 \end{pmatrix}.
$$
The differences between two distinct rows are balanced modulo three. Tensor products give all orders $3^t2^j$ with $0\le j\le t$. Put $x=\log_2 3$. When $\lfloor tx\rfloor\le k\le\lfloor tx\rfloor+t$, take $j=k-\lfloor tx\rfloor$. Then $\rho=2^{\{tx\}}>1$.

| $k$ | $t$ | $\lfloor tx\rfloor$ | Upper bound on $\rho$ |
|--:|--:|--:|--:|
| 1–2 | 1 | 1 | 1.5 |
| 3–5 | 2 | 3 | 1.125 |
| 6–10 | 4 | 6 | $81/64$ |
| 11–18 | 7 | 11 | 1.068 |
| 19–31 | 12 | 19 | 1.014 |
| 32–46 | 19 | 30 | 1.083 |

For $k\ge47$ the interval $[k/(1+x),(k+1)/x)$ has length greater than 12, using $1.5849<x<1.5850$. Any integer in it satisfies the two floor inequalities. Take 12 consecutive integers starting at $t_0$ there. The fractional parts of $t_0 x+i(19/12)$, $0\le i<12$, are equally spaced. Take one below $1/12$. Replacing $19/12$ by $x$ adds less than $11(1.5850-19/12)$, so we get a fractional part below $.102$. Thus $\rho<1.083$ for this choice.

Also $\rho$ can tend to 1. For each $\epsilon>0$, a finite initial segment of the nonnegative multiples of irrational $x$ meets every open arc of length $\epsilon$ modulo one, by density and compactness. Every translate has the same property. The intervals above grow without bound, so eventually one can arrange $0<\{tx\}<\epsilon$ in every interval.

## 5. Combining the estimates

For $m=3$, $k\ge6$, (7), (10) and (11) imply
$$
 \frac{Cn-D_n}{n^{3/4}}\ge
 \frac{U+5\sqrt{6r/a}-K_r(\rho)}{2(3r)^{3/4}} .
$$
For $6\le k\le10$ use $a\le1024$ and $\rho\le81/64$. For $k\ge11$ drop the extra positive term and use $\rho\le1.083$. Here are outward bounds using the lower bounds for $U$ in Section 2.

| $r$ | Upper bound on $K_r(81/64)$ | Lower bound on ratio, $6\le k\le10$ | Upper bound on $K_r(1.083)$ | Lower bound on ratio, $k\ge11$ |
|--:|--:|--:|--:|--:|
| 1 | 4.3983 | .0596 | 4.1407 | .0322 |
| 2 | 7.6555 | .0336 | 7.0816 | .0379 |

All four lower bounds exceed $1/32$. Substituting $\rho=1$ in the limit gives more than $1/17$ for both parities.

For completeness here is a finite check of the small end. We have $C>1.4$ by summing through $j=13$, using (2). For $k=0$ use $D_n\le\binom n2/2$. For $1\le k\le5$ sum the elementary outer costs from Section 1 and add the middle bound. The following loop gives explicit arithmetic, with each occurrence of $s$ counted even when the two sides have the same size.

~~~text
for m in 1,3 and r in 1,2 and k in 1,...,5:
    a = 2^k
    n = m*r*a^2
    score = 0
    for s in [1,r]:
        for u in 1,2,4,...,s*a/2:
            w = n/(2*u)
            if 2^(u-1) divides w:
                score += w*mu(u)
            else:
                score += w*sqrt(u)
    if m == 3:
        score += a*sqrt(a)*K_r(1.5 if k <= 2 else 1.125)
    test (1.4*n - score/2)/n^(3/4)
~~~

Including $k=0$, the last lower bound is greater than $.9$ for $m=1$ and greater than $.23$ for $m=3$. This finishes (1). All numerical comparisons can use rational arithmetic, bounding square roots to $10^{-10}$ outwards by squaring. For the logarithms use the positive exponential series through degree 10 at $.69315$ and degree 15 at $1.792$. The two base-two logarithm comparisons in Section 4 follow by integer powers.

## Related work

This is an analytic result for independent review. It gives lower bounds on the unrestricted maximum crossing number. It does not determine an individual tanglegram's minimum by an interval computation.

The signed formulation is due to [Czabarka, Liu and Székely](https://arxiv.org/abs/2307.04309). The prefix blocks and the earlier three-bundle construction are due to woud420 in [PR 294](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/294) and [PR 301](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/301). The latter includes a 12,288-leaf example with the same middle shape and a Walsh calculation. Related constructions include NickPlaysCrypto (desk #384), [green87945, PR 260](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/260) and [npnelson, PR 291](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/291).

My earlier notes [#5076](https://github.com/sturdy4days/left-to-solve-biology/blob/40b16205463ad351636451d1b59292bb7a339f99/notes/tanglegram-maximum-crossing-number/sturdy4days-3.md) and [#5146](https://github.com/sturdy4days/left-to-solve-biology/blob/890361f512950a73b6ebba7de1da3ee17fc706b3/notes/tanglegram-maximum-crossing-number/sturdy4days-4.md) concern the sharp lower limit and convergence criterion. The estimates here address the next order for the two smallest odd parts. I leave the sign for odd part five open.

By sturdy4days with Codex, model gpt-6.3-astra. [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).

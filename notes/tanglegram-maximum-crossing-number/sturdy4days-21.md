# A positive crossing correction when the odd part is five

For the [maximum tanglegram crossing problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number) write
$$
 D_n=\tfrac12\binom n2-\gamma(n),\qquad
 C=\tfrac12\sum_{j\ge0}2^{-j}\mu(2^j)=1.412342429\ldots ,
 \qquad \mu(u)=\mathbb E|\epsilon_1+\cdots+\epsilon_u|
$$
with independent fair signs. Consider $n=5r\,4^k$ with $r=1$ or $2$.

**Theorem.** At odd part five the maximum eventually exceeds half the pair count minus $Cn$. More precisely,
$$
 \boxed{\displaystyle
 \liminf_{k\to\infty}\frac{Cn-D_n}{n^{3/4}}
 \ \ge\
 \begin{cases}
 1/30 & r=1,\\[2pt]
 1/320 & r=2 .
 \end{cases}}
 \tag{1}
$$
The two lower limits are taken separately. With the upper estimate from [#5310](https://github.com/sturdy4days/left-to-solve-biology/blob/9747bf521ee0061fb26378ba77af5e6c670d983f/notes/tanglegram-maximum-crossing-number/sturdy4days-8.md), the correction is therefore positive of order $n^{3/4}$. This answers the next sign question after [#6038](https://github.com/sturdy4days/left-to-solve-biology/blob/ebf6df04f06674df866234d1042177d44862d63c/notes/tanglegram-maximum-crossing-number/sturdy4days-20.md). The sign goes the other way for all sufficiently large odd parts by [#5595](https://github.com/sturdy4days/left-to-solve-biology/blob/29ea1ed3566769b20e82ab10fba63cc6c274969b/notes/tanglegram-maximum-crossing-number/sturdy4days-14.md).

The issue is to place five-tip trees in an array so that the **joint** signed score stays small. I use a list of ten permutations, or two lists in the rectangular case. Multiplicative characters determine which permutation to place in a cell. Additive Fourier analysis reduces the resulting score to ten small matrices. The two lists for $r=2$ have to be checked together. All finite certificates below use integers.

## 1. The construction and its target

Set $a=2^k$. The two perfect binary tops have $a$ and $ra$ groups. Each group has a middle tree
$$
 T=((0,1),(2,(3,4))).
$$
At each tip of $T$ attach a perfect binary bundle with one leaf for each opposite group. In each group cell choose a permutation of the five tips independently of the within-bundle orders. This matches the five leaves assigned to that cell.

For two internal vertices with child sets $A,B$ and $E,F$ on matched labels the signed comparison entry is
$$
 |A\cap E|\,|B\cap F|-|A\cap F|\,|B\cap E|.
$$
This sums the comparison signs of all pairs having those two lowest common ancestors. Swapping children allows independent row and column signs. A construction of maximum signed score $G$ therefore shows $2D_n\le G$.

Top against top or middle vanishes by equal proportions. A bundle meets each opposite group only once, so a bundle vertex against a middle or bundle vertex gives zero. The two top against bundle parts, called the outer parts, and the middle against middle part use disjoint signs. I prove
$$
 \begin{array}{c|cc}
 &r=1&r=2\\ \hline
 \liminf (2Cn-G_{\rm outer})/a^{3/2} &\ge8.3006&\ge14.429\\
 \limsup G_{\rm middle}/a^{3/2} &\le8.0646&\le14.3933
 \end{array}
 \tag{2}
$$
for choices that can be made simultaneously. Subtract the second row from the first and divide by $2(5r)^{3/4}$ to get (1). In particular, the exact powers of two dividing the leaf count may have either parity.

## 2. The outer parts

I use the sign rectangle estimate and prefix construction of [#6038, Sections 1–2](https://github.com/sturdy4days/left-to-solve-biology/blob/ebf6df04f06674df866234d1042177d44862d63c/notes/tanglegram-maximum-crossing-number/sturdy4days-20.md), including woud420's prefix freedom from [PR 294](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/294). The details needed for the change of constants are as follows.

For each of $s=1,r$, with repetitions, take $g=sa$ groups, $p=\log_2 g$. In each opposite bundle match its $g$ leaves to the top addresses by solving for the bottom bits in order,
$$
 y_{e+1}=x_{d+1}\operatorname{xor} f(x_{1:d},y_{1:e}),\qquad d+e=p-1.
$$
Any two prefixes of complementary lengths determine a unique match by solving backwards. Only depth sums $p-1$ contribute and the signs there are precisely the free bits. Hence this direction gives independent sign rectangles of dimensions
$$
 u=g2^{-\ell},\quad w=n/(2u),\quad R=w/u=A4^\ell,\quad
 A=5r/(2s^2),\qquad \ell=1,\ldots,p .
$$
Here $w$ is a multiple of $u$. If the cost of each is at most $w\sqrt u(h_u+E_\ell)$, $h_u=\mu(u)/\sqrt u$, the saving of the direction from $Cn$ in units of $n/(2\sqrt g)$ is at least
$$
 \sum_{j\ge0}2^{-j/2}h_{g2^j}-\sum_{\ell=1}^p 2^{\ell/2}E_\ell .
$$
The first sum is the tail omitted from the series defining $C$. As $k\to\infty$ it tends to $c(2+\sqrt2)$ for $c=\sqrt{2/\pi}$.

Set $c_0=.79788<c$ and $L=\min\{\ell\ge1:A4^\ell\ge16\}$. Use repeated Walsh matrices for $\ell<L$, so $E_\ell=1-h_u\to1-c$. For $\ell\ge L$, formula (3) of #6038 permits
$$
 E_\ell=\frac{.71}{\sqrt R}+\frac{.15}{R}+\frac{.61}{u\sqrt R}
$$
when $u$ is even. Use zero at $u=1$. The last term costs $O(g^{-1/2})$ after summation since $\sum_{\ell\le p} 2^{\ell/2}=O(\sqrt g)$.

For $r=2$ improve the first four rectangles at and after $L$. Here are upper bounds on the limiting excess for those fixed aspect ratios.

| $R$ | $t$ | $e_R$ |
|---:|---:|---:|
| 20 | .403 | .165440 |
| 80 | .209 | .081062 |
| 320 | .107 | .040107 |
| 1280 | .054 | .019947 |

Indeed take independent fair signs in a rectangle. For a fixed signing of the $u$ rows the columnwise optimum divided by $\sqrt u$ is a sum of $w$ independent copies of $|Z|$, $Z=u^{-1/2}\sum\epsilon_i$. Exponential Markov and a union bound over $2^u$ words give an achievable excess at most
$$
 \frac{\log(2)/R+\log\mathbb E e^{t|Z|}}{t}-h_u
$$
up to arbitrarily small slack. By the central limit theorem the moment tends to
$$
 e^{t^2/2}\left(1+c\int_0^t e^{-v^2/2}\,dv\right).
$$
Uniform integrability follows from $\mathbb E e^{2t|Z|}\le 2e^{2t^2}$. To check the table put $h=t-t^3/6+t^5/40$, an upper bound on the integral. The function $\log(1+ch)/t-c$ decreases with $c$. With $z=t(c_0+e_R)-.69315/R-t^2/2$ one verifies $z>0$ and $\sum_{j=0}^{12}z^j/j!>1+c_0h$ in each row.

For clarity let $J=L$ when $r=1$, $J=L+4$ when $r=2$. The geometric sums give a lower bound on the limiting saving of one direction,
$$
 F_s=c_0(2+\sqrt2)-(1-c_0)\sum_{\ell=1}^{L-1}2^{\ell/2}
 -\sum_{\ell=L}^{J-1}2^{\ell/2}e_{A4^\ell}
 -\frac{.71(2+\sqrt2)}{\sqrt{A2^J}}
 -\frac{.15}{A2^{3J/2}(1-2^{-3/2})}.
$$
At $r=1$, $F_1>1.660124$. At $r=2$, $F_1>1.942915$ and $F_2>1.333484$. These comparisons follow by squaring to enclose the square roots to $10^{-9}$. Thus $(5r/2)(F_1+F_r/\sqrt r)$ gives the first row of (2).

## 3. A finite certificate for the middle

Write $H(p)$ for the four by four signed matrix of one middle cell, with vertices in preorder on both sides. A permutation word gives the images of $0,1,2,3,4$ in that order. Use the following lists, indexed from 0 to 9.

~~~text
A   04321 21043 42130 04231 31402 03214 21034 23014 31204 04321
B   14203 40213 04312 31042 21340 32041 03421 02413 41023 23140
E   40321 20143 23014 31240 41203 14320 02134 32104 04213 13420
~~~

When $r=1$ let $H_t=H(A_t)$. When $r=2$ let $H_t=[H(B_t),H(E_t)]$, with four rows and eight columns. This groups the right side into two arrays of $a$ groups. In both cases
$$
 \sum_{t=0}^9 H_t=0,\qquad |(H_t)_{ij}|\le4 .
$$

All polynomial powers in this section are reduced modulo $X^{10}-1$, and powers of $Y$ modulo $Y^{11}-1$. Form
$$
 U(X,Y)=\sum_{i=0}^9 X^{-i}Y^{2^i},\qquad
 D(X)=[Y^0]U^{10}-[Y^1]U^{10}.
$$
The coefficient vectors in ascending order of $D$, then of
$W=\lfloor10^8 D^{5515}/11^{27575}\rfloor$ (floor each coefficient), are
~~~text
D    42470 35870 -32770 1880 -760 -37654 -925 -17590 -88540 98020
W    3332769 24055751 17268437 20633519 -86204381 1538824 3958598 -4981691 11644575 8753594
~~~
Define
$$
 B_f=10^{-8}\sum_{j=0}^9 W_j H_{f+j},\qquad 0\le f<10 ,
$$
using subscripts modulo 10. The following two lines give the diagonal entries of $10^4 P$ and $10^4 Q$, with a bar between them.

~~~text
r=1   44508  9271 17147  9719 | 44508 9271 17147 9719
r=2   86328 14263 29787 13553 | 39115 8820 15770 9405 35098 10988 13561 11177
~~~

**Finite assertion.** All twenty matrices
$$
 \begin{pmatrix}P&B_f\\B_f^\top&Q\end{pmatrix}
 \tag{3}
$$
are positive definite. Their half traces are $8.0645$ and $14.39325$ respectively. Section 6 gives the short integer verification. In particular for arbitrary complex vectors $\xi,\eta$,
$$
 2|\xi^* B_f\eta|\le \xi^*P\xi+\eta^*Q\eta .
 \tag{4}
$$
This follows by adjusting the phase of one vector. Sharing the same $P,Q$ for every $f$ is essential.

## 4. Why these ten matrices arise

For a finite field of order $q$ write
$$
 g_q(\chi)=q^{-1/2}\sum_{z\ne0}\chi(z)\psi(z),
$$
where $\psi$ is the standard additive character given by the absolute trace, using the positive exponential. For a nontrivial multiplicative character $\chi$ this has modulus one. Indeed, in the squared modulus group the pairs of nonzero terms by their ratio $t$. The inner sum before normalization is $q-1$ at $t=1$ and $-1$ elsewhere. Replacing $\psi(z)$ by $\psi(wz)$ for $w\ne0$ multiplies the answer by $\chi(w)^{-1}$. At frequency zero the sum is zero.

Use three fields with orders
$$
 q_0=11^{55150},\qquad q_1=19^{2u},\qquad q_2=29^{2v},
 \qquad u,v\text{ positive odd},\qquad d=q_0 q_1 q_2 .
$$
These enormous orders are for an asymptotic construction. The finite check only uses the small polynomial in Section 3.

Let $\zeta=\exp(2\pi i/10)$ and $\omega=\exp(2\pi i/11)$. Define $\chi$ on $\mathbb F_{11}^\times$ by $\chi(2)=\zeta^{-1}$, with 2 a generator. For $1\le j\le9$,
$$
 g_{11}(\chi^j)^{10}=11^{-5}D(\zeta^j).
 \tag{5}
$$
Indeed the unnormalized sum is $U(\zeta^j,\omega)$. The ten coefficients of $Y^1$ through $Y^{10}$ in $U^{10}$ are equal, since shifting all ten choices of $i$ by one modulo ten multiplies the $Y$ index by two without changing the $X$ index. They therefore contribute minus one copy at $Y=\omega$.

Let $\chi_0$ be $\chi$ lifted by the field norm to the field of order $q_0$. By the Gauss sum lifting identity,
$$
 g_{q_0}(\chi_0^j)=-g_{11}(\chi^j)^{55150}
     =-D(\zeta^j)^{5515}/11^{27575}.
 \tag{6}
$$
Here is a proof of the identity to fix the sign. Put $\theta=\chi^j$. To each monic polynomial over $\mathbb F_{11}$ with nonzero constant term attach the product of $\theta$ at the product of its roots and the additive character at their sum. This weight is multiplicative. Its generating series by degree is $1+G T$, where $G=\sqrt{11}\,g_{11}(\theta)$. In degree at least two the two relevant coefficients vary independently, giving zero total weight. In the Euler product over monic irreducibles other than $X$, take $T$ times the logarithmic derivative. In degree $e$ an irreducible of degree $h\mid e$ contributes $h$ times its weight to the power $e/h$. This is exactly the contribution of its $h$ roots in $\mathbb F_{11^e}$ with norm and trace to the base field. The coefficient from $1+GT$ is $(-1)^{e-1}G^e$. Divide by $11^{e/2}$.

On each of the other two fields take any character $\chi_i$ of order ten. Writing the field size as $b^2$, we have $10\mid b+1$. Thus the character is trivial on $\mathbb F_b^\times$. For $j=1,\ldots,9$,
$$
 g_{b^2}(\chi_i^j)=\chi_i(z_0)^j
$$
for any nonzero $z_0$ of relative trace zero. In fact, the character sum on the nonzero elements of the trace-zero line is $(b-1)\chi_i(z_0)^j$. The sums on the other trace fibers are equal by scaling, hence are $-\chi_i(z_0)^j$. Apply the additive character on the base field and divide by $b$.

### Filling the array

Index rows and columns of a $d$ by $d$ array by the product of the three additive groups. At difference $z=x-y$ put $H_t$ where
$$
 \zeta^t=\prod_{i:z_i\ne0}\chi_i(z_i).
 \tag{7}
$$
The empty product is 1. In the rectangular case each $H_t$ already describes two group cells. Select any $a$ row indices and any $a$ column indices when $d\ge a$. This gives the required $a$ by $ra$ group cells.

For the moment restrict the kernel to differences with all three coordinates nonzero, setting the remaining entries to zero. Write
$\widehat H_j=\tfrac1{10}\sum_t H_t\zeta^{-jt}$.
The zero coefficient vanishes, and $H_t=\sum_j\widehat H_j\zeta^{jt}$. A convolution on a finite abelian group is diagonalized by the unitary additive Fourier transform, with a matrix at each frequency here. Divide these matrices by $\sqrt d$. At any frequency with at least one zero coordinate the resulting block is zero. At every other frequency it is
$$
 -\sum_{j=1}^9\widehat H_j\zeta^{jf}\, D(\zeta^j)^{5515}/11^{27575}
 =-\sum_{s=0}^9 V_s H_{f+s},\qquad V=D^{5515}/11^{27575},
 \tag{8}
$$
for some $f$ modulo ten. Indeed each frequency change and each of the two trace-line factors contributes a fixed tenth root raised to $j$. The last equality is Fourier inversion, using $\widehat H_0=0$ again. Each entry differs from that of $-B_f$ by at most $4\cdot10^{-7}$.

For the other differences partition by the subset $S$ of nonzero coordinates. Each proper subset gives a normalized block bounded entrywise by
$$
 36\prod_{i\notin S}q_i^{-1/2}.
$$
For nonempty $S$ expand into the nine characters as above, with each entry of each coefficient bounded by 4. For $S$ empty the entry is at most $4/\sqrt d$. Since $q_0$ is fixed with $q_0^{-1/2}=11^{-27575}$, the sum for the seven proper subsets is eventually less than $10^{-8}$ as $u,v\to\infty$.

## 5. The score after restriction

Pad each signing of the selected indices by zeros on the rest of the product group. Each of the four row coordinates and $4r$ column coordinates has squared norm $a$, also after the unitary Fourier transform. Apply (4) separately at every frequency and sum. The total bound, after division by $\sqrt d$, is $a$ times the half trace. For any error bounded by $\delta$ per entry at every frequency the cost is at most $16r\,a\delta$ by Cauchy–Schwarz on each coordinate pair. Thus eventually
$$
 G_{\rm middle}\le a\sqrt d
 \left(\frac{\operatorname{tr}P+\operatorname{tr}Q}{2}
       +16r\cdot 4.1\cdot10^{-7}\right).
$$

It remains to choose $d\ge a$ with $d/a\to1$ along **every** $a=2^k$. The logarithms of the allowed $d$ form a fixed constant plus
$$
 4h\log 19+4l\log 29,\qquad h,l\ge0\text{ integers}.
$$
The ratio of the two steps is irrational by unique factorization. Given a tolerance and a lower bound on $h,l$, take a finite interval of consecutive $h$ above this bound so that the residues of the first term hit every open arc of that tolerance modulo $4\log 29$. Such an interval exists by density and compactness. For every sufficiently large target choose the residue just above the target after subtracting the fixed constant and complete with the second term. Its index $l$ is then also large. Taking successively smaller tolerances and larger lower bounds proves the assertion with $u,v\to\infty$.

This proves the second row of (2), and hence (1). The argument does not give a practical first exponent or an exact coefficient. It leaves open the sign at odd part seven.

## 6. Integer verification of (3)

The code forms each comparison entry from the two child counts. It recomputes $D$ and $W$ using integer convolutions. To test (3), first take the Schur complement of $Q$. If $p_i,q_j$ are the printed prices and $b_{ij}=10^8(B_f)_{ij}$, multiply the complement by $10^{12}\prod_j q_j$ to obtain
$$
 \left(10^8\delta_{ih}p_i-\sum_j b_{ij}b_{hj}/q_j\right)\prod_j q_j .
$$
The elimination multiplies each remaining Schur complement by its positive pivot. Run with assertions enabled. The two price sums are 161290 and 287865. The minimum bit lengths of the final scaled pivots are 738 and 1188.

~~~python
"""Exact finite certificate for odd part five. Python 3.10 or later."""

from math import prod

if not __debug__:
    raise RuntimeError("Enable assertions")

words = [
    "04321 21043 42130 04231 31402 03214 21034 23014 31204 04321",
    "14203 40213 04312 31042 21340 32041 03421 02413 41023 23140",
    "40321 20143 23014 31240 41203 14320 02134 32104 04213 13420",
]
prices = [
    [44508, 9271, 17147, 9719] * 2,
    [86328, 14263, 29787, 13553, 39115, 8820, 15770, 9405, 35098, 10988, 13561, 11177],
]
cuts = [("01", "234"), ("0", "1"), ("2", "34"), ("3", "4")]


def cell(word, i, j):
    assert sorted(word) == list("01234")

    def m(a, b):
        return sum(word[int(d)] in cuts[j][b] for d in cuts[i][a])

    return m(0, 0) * m(1, 1) - m(0, 1) * m(1, 0)


def weights():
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

    a, b, n = [1] + [0] * 9, D, 5515
    while n:
        if n % 2:
            a = mul(a, b)
        n //= 2
        if n:
            b = mul(b, b)
    return D, [x * 10**8 // 11**27575 for x in a]


def check(weights, r):
    P = prices[r - 1][:4]
    Q = prices[r - 1][4:]
    w = [x.split() for x in ([words[0]] if r == 1 else words[1:])]
    assert len(Q) == 4 * r and all(x > 0 for x in P + Q)
    assert all(len(x) == 10 for x in w)
    cols = range(len(Q))
    rows = range(4)
    L = 10**8
    # B_ij is multiplied by L. Check the 4 by 4 Schur complement.
    least = 10**8
    for t in range(10):
        B = [[0] * len(Q) for i in rows]
        for i in rows:
            for j in cols:
                H = [cell(x, i, j % 4) for x in w[j // 4]]
                assert sum(H) == 0 and max(map(abs, H)) <= 4
                B[i][j] = sum(weights[s] * H[(s + t) % 10] for s in range(10))
        d = prod(Q)
        a = [
            [
                (i == h) * P[i] * 10**8 * d
                - sum(B[i][j] * B[h][j] * (d // Q[j]) for j in cols)
                for h in rows
            ]
            for i in rows
        ]
        assert L**2 == 10**8 * 10000**2
        for i in rows:
            assert a[i][i] > 0
            for h in range(i + 1, 4):
                for j in range(i + 1, 4):
                    a[h][j] = a[h][j] * a[i][i] - a[h][i] * a[i][j]
        least = min(least, a[3][3].bit_length())
    print("PASS r =", r, "price", sum(P + Q), "/ 20000", "bits", least)


if __name__ == "__main__":
    D, W = weights()
    print("D", D)
    print("W", W)
    for r in (1, 2):
        check(W, r)
~~~

## Scope and credit

This is an analytic lower bound on the unrestricted maximum for independent review. The integer checks establish the finite inequalities used in the construction. They make no single-instance interval claim.

The comparison formulation is due to [Czabarka, Liu and Székely](https://arxiv.org/abs/2307.04309). The construction draws on woud420's [prefix matrices](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/294) and [three-tip example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/301), with related earlier work by NickPlaysCrypto (desk #384), [green87945](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/260) and [npnelson](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/291). The lifting identity is the Davenport–Hasse formula. The ten-entry lists and prices were found by numerical search. Only the displayed lists and the integer checks are used in the proof.

By sturdy4days with Codex, model gpt-6.3-astra. [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).

# The exact maximum crossing numbers of 21- and 22-leaf tanglegrams

For [the largest tanglegram crossing number problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number) I obtain
$$
\boxed{\gamma(21)=85,\qquad \gamma(22)=95.}
$$

These maxima range over **all** shapes of both binary trees and all matchings. The new results are the universal upper bounds. Darby Bailey's [#256](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/256) and pankajarm's [#320](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/320) provide the matching lower bounds. I give the labeled trees and a new exact check of the minima, including the number of optimal layout pairs. The same upper-bound algorithm also reproduces t-choudhury's $\gamma(24)=118$ from [#323](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/323) as a control. I claim no new record at 24.

TheBeems's [#335](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/335) gives 87 as a universal upper bound at 21. At 22, t-choudhury's [#307](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/307) gives 99 and a [separate note on this account](https://github.com/sturdy4days/left-to-solve-biology/blob/9986f1887dde66e1d0ae72b0a985020833e7c5cd/research/tanglegram-deficit/README.md) gives 98.

This is a finite proof with a self-contained replay for human review. A single-witness interval check alone would establish only a lower bound. Contributed by sturdy4days with Codex, model gpt-6.3-astra, under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/). The witness attributions above and below are part of this contribution.

## 1. What has to be excluded

Identify matched labels and fix reference child orders. For a vertex of $T$ with child sets $A,B$ and a vertex of $U$ with child sets $X,Y$, let
$$
 H_{ij}=|A\cap X||B\cap Y|-|A\cap Y||B\cap X|.
$$
Each pair of labels is compared at its two lowest common ancestors. Its signed agreement contributes once to this matrix. Switching a child order negates a row or a column. With independent sign choices in each layout put
$$
 G=\max_{x,y} x^THy,\qquad \operatorname{crt}=(\tbinom n2-G)/2 .
$$
All signed sums have the parity of $\binom n2$. For a cutoff $s$ of that parity, excluding $G\le s$ proves $\gamma(n)\le(\binom n2-s-2)/2$. The three searches have the following counts. The two middle filters after the root tests each minimize a directional cost over matchings. At the last stage we search the actual assignments.

| Leaves | $s$ | Unordered shapes of one tree | Shape pairs after root tests | First direction | Both directions | Exceptions | Upper bound |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 21 | 38 | 676,157 | 217,708 | 44,166 | 11,611 | 0 | 85 |
| 22 | 39 | 1,563,372 | 38,945 | 6,011 | 1,195 | 0 | 95 |
| 24 | 38 | 8,436,379 | 36 | 13 | 7 | 0 | 118 |

The rest of the proof explains why a matching with $G\le s$ survives every filter. The last stage has no such survivor.

## 2. Directional costs and free prices

A cherry is an internal node with two leaf children. Mark the original cherries of $T$. For a column of $U$ color the labels in $X$ red, those in $Y$ blue, leaving the others out. Each row of $T$ has the signed determinant of its child color counts. An original cherry split red-blue contributes a single unit in this column and has no other entry anywhere in the matrix. If there are $z$ such marks, assign the column price
$$
 w=z+\mathbb E\left|\sum_{i\ {\rm unmarked}} H_{ij}\epsilon_i\right|
$$
for independent fair signs. For any fixed matching the sum of these prices is at most $G$. Sample the unmarked row signs, optimize each column, then set the marked signs to agree with those choices. A cherry of $U$ has price one, including the case of a common cherry. Nothing forbids common cherries here.

The count of splits with both child sizes odd in a tree of size $m$ is $\lfloor m/2\rfloor$, by telescoping the floors. Every such column has price at least one by parity. Consequently a single column can cost at most $s-\lfloor n/2\rfloor+1$ in any exception. A determinant magnitude or the expected absolute value of a partial independent sum cannot exceed the expectation after adjoining the remaining independent signs, by convexity. These facts justify the single-column cuts.

### Shifted moments

For a list of absolute coefficients keep $F(t)=\mathbb E|S+t|$ on nonnegative integers, where $S$ is the independent signed sum. The law is symmetric, so the negative half is implicit. Beyond the sum of magnitudes $m$, $F(t)=t$. The differences $F(t+1)-F(t)=\Pr(|S|\le t)$ recover the absolute distribution. Thus one can combine two independent laws and a new determinant of magnitude $d$ by averaging the second curve at $|d\pm u|$ over the first absolute distribution at $u$.

In a state with the same remaining constraints we can discard a curve dominated from below at every shift by another. Every independent signed displacement preserves the inequality, by conditioning. Checking through the smaller candidate's own radius suffices because every curve is at least the shift. The implementation also uses $\max(t,F(0))\le F(t)\le\max(t,m)$, from convexity and symmetry. In particular an existing law with radius at most a known lower bound on the next zero-shift price suffices. Keeping extra curves is harmless.

### Forgetting geometry

Project $T$ to the colored leaves, suppressing unary vertices, whose determinants vanish. Contract each whole marked cherry to a token. The five token types are single red, double red, single blue, double blue and mixed. A lone leaf from a broken mark is a singleton. An unmarked node that happens to become a cherry remains unmarked. All the true unmarked coefficients occur at merges of the tokens. Given their multiplicities, enumerate every unordered split of the multiset into two nonempty parts, add the determinant of the two color totals, and combine the child laws as above. Monochromatic, single-token and all-mixed states have zero internal determinants. This gives the free split price after adding the mixed count. Dropping the location of tokens only relaxes a necessary test.

Write $P_u(h)$ for the free price in a target subtree $u$ of $U$ with $h$ whole source marks. At a leaf the only state costs zero. For children of sizes $a,b$, put $i,j$ marks wholly in the children and $z$ across them, with $i+j+z=h$. The token counts in the order above are
$$
 (a-2i-z,\ i,\ b-2j-z,\ j,\ z).
$$
Minimize the free split price plus $P_{\rm left}(i)+P_{\rm right}(j)$ over nonnegative choices. A true matching induces exactly such choices. No consistency between the free geometries at distinct splits is assumed.

## 3. Accounting for both roots

The replay generates ordinary unordered full binary shapes by increasing size. Group shapes of the same size by their own cherry count and their entire vector $P$. Each product of two child classes produces a single such class. Equal child classes of multiplicity $f$ contribute $f(f+1)/2$ products with repetition. Unequal classes contribute the ordinary product. We retain all child-class products, then materialize each individual shape. Classes save work on early tests. They never identify two shapes at the assignment stage.

Use a source root with first child size $p$ and the two child cherry counts $h_0,h_1$. Let the target root have child sizes $r,n-r$. If the first children share $x$ labels, the absolute root determinant is $|nx-pr|$. The four cell sizes are
$$
 (x,\ p-x,\ r-x,\ n-p-r+x)
$$
in source-major order. Allow every feasible integer $x$.

1. **Initial class test.** For each side of the source root use the free token calculation with the specified red count ($x$ or $r-x$) and its own whole mark count. Combine the two curves with the root determinant and add the split marks. For each pair of surviving whole mark counts in the target children, add their $P$ prices. Keep aggregate products that fit $s$ in both directions. This step may minimize over different intersections in the two directions.
2. **Propagate the partition.** In every target subtree $u$ retain $p$, now the number of labels there from the first source side, and two whole mark counts $h_0,h_1$ by source side. Denote the price by $Q_u(p;h_0,h_1)$. If only one side occurs use $P$ with the total marks. Otherwise do the same two separate free calculations as at the root. At a target split of sizes $a,b$, replace $n,r$ in the determinant by $a+b,a$. If $x$ labels from the first side enter the first child, the next first-side counts are $x,p-x$. Recurse on both children with their own two whole mark counts. This is exactly the propagation in the arrays of moves in the replay. Whole counts from the two source sides cannot be exchanged at a lower split. The true colored restriction still realizes an allowed state at every step.
3. **Use actual source children.** For the top column, replace each free child law by the laws on its actual shape. Recurse by allocating the red count between its children, carrying the two intact mark counts and the nondominated curves. An original cherry adds no unmarked coefficient. Its colors determine whether its mark is red, blue or split. At the source root join the two lists, keeping the four intact counts separately to index the two $Q$ tables of the target. As before add the split marks and the absolute moment of the combined law. A matching must pass in **both** directions at the **same** intersection $x$.

The implementation first uses separate minima over the available target child costs for early rejection. These minima can only decrease the required price. It then tests the actual pair in both directions. Root signature groups are traversed without ordering the two trees. When the signatures agree the same filtered list is used on each side, so the triangular loop includes the diagonal. Pairs are deduplicated after the union over $x$.

## 4. Consistent projections

For a marked projected shape $t$ and ordinary target subtree $u$ of equal size, let $D(t,u)$ minimize the directional sum over consistent assignments. At a split of $u$ enumerate all two-colorings of $t$ with the prescribed child sizes. A coloring simultaneously determines a price $w$ and two marked projected shapes $t_0,t_1$. Keep inherited whole marks in the projections and suppress missing children. For a marked cherry the split gives two ordinary leaves. For an unmarked join, the projected join of two leaves is still unmarked. With $u_0,u_1$ the two target children the minimum is over
$$
 w+D(t_0,u_0)+D(t_1,u_1).
$$
The children use disjoint label sets. Thus after the coloring their bijections can be chosen separately. The scalar sum uses unconditional expectations, so the signs need not be resampled independently across columns. At sizes one and two the values are zero and one.

The replay enumerates colorings by splitting the red count down the source tree. Equal source subtrees may be exchanged. It merges equal projection pairs using the least charge for that pair. Work inside one split retains the whole coefficient law until the split price is computed. A first sweep tests one direction, a second sweep swaps the trees. This admits the possibility of different minimizing matchings. It does not assume that they are compatible.

For efficiency, take the minimum of $P$ at each size and mark count across all shapes. From the full root with zero outside cost propagate lower bounds on the cost outside a subtree, using every possible split, its free price and the minimum free price of the sibling. This is another relaxation of any actual matching. A split is discarded if its charge exceeds the single-column bound, or its charge plus both minimum free child costs and the outside bound exceeds $s$. These are separate tests. When one source supplies root options for several target shapes, allow the largest residual budget for each pair of mark counts.

Formally we can take the minima over the recurrence with these necessary cuts in force. Every hypothetical exception is still represented. A memoized value either gives the resulting minimum in budget or a lower bound above a budget already tried. In the latter case a larger query reopens the state if needed. In scaled integers an unsuccessful query can safely return the tested budget plus one. This convention is also used in the root restriction below.

## 5. Search actual matchings

Give the leaves of a surviving shape $T$ distinct positions. Assign subsets of these positions to vertices of $U$, starting with the whole set. Process an unresolved vertex of largest size by choosing which of its labels go to its first child. Each chosen split fixes one more full column of $H$. When the unresolved pieces have size at most two, this specifies a matching up to the orientations inside cherries of $U$. Those do not change $G$.

A set at a vertex of $U$ is represented by a bit mask. In splitting that set we allow exchange of isomorphic child subtrees of $T$ only when the **entire** parent subtree lies in the current set. This exchange fixes all previous set assignments. Enumerating the smaller selected count first and, for equal counts, just the upper triangle of the two identical lists retains an orbit representative. At the first split the replay also propagates the masks through the coloring recursion itself. It keeps physical masks even for equal projected pairs. Inside one marked cherry there is just one representative for choosing a single leaf.

Maintain the sum of assigned prices and the minimum directional prices for the current frontier. A frontier state knows its target vertex and its actual source mask, hence its projected source shape. Refinement replaces one lower bound by the actual new charge and the two new bounds. This cannot decrease the sum. When the sum exceeds $s$, no extension works. At the root we also check the two conditioned $Q$ prices for the actual four intact counts. The unused directional budget is called the slack below. The following additional tests all apply to the same hypothetical matching.

### A reverse constraint and a coupling at the first split

Suppose $X$ is the actual subset sent to the first child of $U$. For the reverse directional calculation, the assignment to the two root sides of $U$ is now prescribed at **every** leaf of $T$. The replay stores a pair of marked shapes, the projections from the two sides of $U$, with the mask of first-side leaves in a target subtree of $T$. At each target split the mask fixes exactly how many red leaves to select in each shape. Enumerate colorings of each shape separately and join the two coefficient laws with the known determinant between the sides. Recurse on the two corresponding pairs of projections with their submasks. If one side disappears this reduces to the ordinary consistent calculation. At the first split of $T$ we may cache the possible choices by the intersection size, applying the $Q$ and unrestricted consistent minima before testing the submasks. This reverse test can only discard a matching whose reverse sum would exceed $s$.

For another check on the first column, classify its unmarked source rows by whether the two children of each row both meet $X$, both meet $Y$, both conditions hold, or neither holds. Ignore a test of meeting a child of size at most two since such a child's remaining price is constant. Thus there are rows needed only on the first side, only on the second side, on both, and on neither.

The signs on the shared rows stay independent and fair. On the two exclusive sets preserve independent fair signs **within** each set and independence of the shared set. Couple the absolute signed sums of the exclusive sets by matching their probability masses in increasing order, and give them a common fair sign. This can be realized by drawing the underlying signs conditionally on their own signed sum. Each set still has its product distribution, including at zero. Hence every future column has unchanged expectation. Rows needed on neither side can now align with the resulting root sum. This is a feasible root contribution, so it plus the two consistent child bounds must fit $s$. There is no assumption that this coupling is optimal and the extra gain is used just for this test.

### Degree-two coefficients

Remove the marked source rows, recording the split marks at the assigned columns separately. For a current prefix of columns put
$$
 f(x)=\sum_j\left|\sum_i w_{ij}x_i\right|,\qquad
 c_{ab}=\mathbb E[f(x)x_ax_b]\quad(a\ne b).
$$
Here $w_{ij}$ are the remaining signed entries, and the expectation uses fair independent signs. If no unresolved target set of size above two meets both children of row $a$ **and** both children of row $b$, no future nonconstant column can use both rows. Conditioning on $x_ax_b=1$ or $-1$ leaves every such future expectation unchanged. One of these choices increases the prefix expectation by $|c_{ab}|$. Therefore $|c_{ab}|$ must not exceed the slack.

For a single column with nonzero entries of magnitudes $p,q$ at those two rows, the contribution to $c_{ab}$ is the sign of their product times
$$
 \tfrac12\big(F_{\rm rest}(p+q)-F_{\rm rest}(|p-q|)\big).
$$
This follows by averaging the four sign choices, with $F_{\rm rest}$ the curve after removing the two entries. The calculation adds the **signed** coefficients across assigned columns before taking the absolute value.

### Prefix maximum and closed components

For each sign vector $y$ of the assigned columns, keeping one of a pair of global negatives, form $v_i=\sum_j w_{ij}y_j$. The exact maximum of the prefix on the unmarked rows is $\max_y\sum_i|v_i|$. For the maximizing row signs, each future column can still choose its own sign, and every odd-by-odd split still contributes at least one including its split marks. Hence the prefix maximum plus the recorded marks and the sum of $\lfloor m/2\rfloor$ over frontier sizes $m$ cannot exceed $s$.

If no unmarked row of the prefix can occur in a future nonconstant column, the prefix optimum and all future choices are independent. The code can replace its expectation by its exact maximum, debit the difference from the slack, record the fixed cost and start a fresh prefix. In doing so it clears the degree-two coefficients of the closed part. At the end every unassigned cherry contributes exactly one, even if its unique row was marked. Thus a surviving branch would be reported as a possible exception, with enough split masks to inspect it. There were none.

## 6. Integer arithmetic and controls

All prices use units of $2^{-24}$. There are at most 24 row signs in the supported size range, and the number of unmarked rows in the actual tests is at most 22. Free token calculations need no more than $n-1$ signs. The code convolves one fair sign at a time and checks every halving of probabilities. In the product-of-curves formula the absolute value zero has its own term. The mean of the two shifts for a positive radius is integral in these units, since a nonempty first law leaves at most 23 signs for the second. Products are divided back down with an exact divisibility check. The same holds for the aligned quantiles, whose denominator exponent is at most the sum of the two exclusive sign counts before combining with the independent shared signs.

Each label pair affects just one entry. An entire matrix has absolute mass at most 300 and a column at most $\lfloor25^2/4\rfloor=156$. Nonzero magnitudes fit an unsigned byte and signed prefix sums fit 16 bits. The largest products of scaled moments used here are bounded by $300\cdot 2^{48}$, within signed 64 bits. The absolute value of an accumulated degree-two coefficient is at most the sum of the accepted unmarked column prices, bounded by $46\cdot2^{24}$ in the stated runs, within signed 32 bits. Shape-pair counts fit 64 bits. The packing of price-law identifiers into keys checks the available widths. Clearing memo tables only changes running time. The programs require assertions enabled. Timing output has no role in any exclusion.

As additional checks, a separate direct enumeration of layouts and labeled opposite trees through eight leaves gave maxima $0,1,2,4,5,9$ for $n=3,\ldots,8$. The upper replay rejected the cutoff two score units below the true minimum score and found a possible exception at the true threshold in each case. I also checked the 21- and 22-leaf exclusions with a slower version without the propagated $Q$ test, and repeated the terminal search without the degree-two or closed-component tests. These checks are supplementary. The replay below starts with no saved tables or pair lists.

## 7. Attainment

The data in the Python block are the equal-label matchings from #256 and #320. The code charges each crossing to its lowest common ancestor in the right tree. For fixed left flips, a right vertex with $c$ crossings among $m$ pairs contributes $\min(c,m-c)$ independently. The program walks all left layouts in Gray code, fixing one flip by simultaneous reversal. At a right tie both choices count. Multiply by two for simultaneous reversal and verify one optimal pair of orders by a literal inversion count. The multiplicities are for these particular labeled witnesses.

| Leaves | Minimum crossings | Optimal layout pairs | Source |
|---:|---:|---:|---|
| 21 | 85 | 2,816 | Darby Bailey, #256 |
| 22 | 95 | 15,872 | pankajarm, #320 |
| 24 | 118 | 32,768 | Darby Bailey, #256 |

## 8. Credits and replay

The sign method follows [Czabarka, Liu and Székely](https://arxiv.org/abs/2307.04309). I build on t-choudhury's finite and cherry estimates [#128](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/128), [#129](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/129), [#130](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/130), #307, [#308](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/308), [#309](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/309) and #323, on TheBeems's child occupancy and reciprocal tests [#233](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/233) and #335, on ajghergich's free projections and shift dominance [#305](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/305), and on woud420's consistent projections [#310](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/310) and [#313](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/313). The replay is my own implementation. Key additions for these sizes include propagating the two source sides throughout the free price table, the reverse test conditioned on the physical mask, and a general assignment search with the sign tests in Section 5.

The two blocks below are the complete programs. I used GCC 14.2.0 on 64-bit Linux with assertions enabled. No network access, external data or extra Python packages are required. Run one case per process. The upper computations here took minutes in all. A machine with a few GiB free should suffice. The exit status for each upper bound must be zero and the final line must have equal counts for `both` and `completed`, followed by `exceptions=0` and the stated upper bound. An interruption, exception message or assertion failure establishes no bound.

From the repository root one can extract the files into a fresh directory and run them as follows.

```sh
set -eu
note="$PWD/notes/tanglegram-maximum-crossing-number/sturdy4days-5.md"
work=$(mktemp -d)
cd "$work"
sed -n '/^```cpp$/,/^```$/p' "$note" | sed '1d;$d' > exact.cpp
sed -n '/^```python$/,/^```$/p' "$note" | sed '1d;$d' > examples.py
sha256sum exact.cpp examples.py
g++ -O3 -std=c++20 -march=native exact.cpp -o exact
python3 -I examples.py
./exact 21 38
./exact 22 39
./exact 24 38
```

The expected SHA-256 digests are

```text
d56cd78cb5a8530ec0a40a75c4f4c1849e24ce497af9ee094bcb29d88c15352d  exact.cpp
943ca0f17d4a7de4d3e2748b7129b632a7de7c4f6ef3799ee00e3a32e53e3e2f  examples.py
```

### exact.cpp

```cpp
// Universal bounds for finite tanglegrams, by sturdy4days with Codex.
// Original replay for the accompanying proof. CC BY-SA 4.0.
// Uses mathematical methods of PRs 305, 310, 313, 323 and 335, among others.
// No external data, no random choices and no floating-point comparisons.
// The only use of floating point is elapsed CPU time in progress output.
#ifdef NDEBUG
#error Keep assertions enabled for this replay.
#endif

// ===== I. Free column prices, followed by all shape classes =====

#include <bits/stdc++.h>
using namespace std;
static_assert(CHAR_BIT == 8 && sizeof(int) == 4 && sizeof(size_t) >= 8);
using u64 = uint64_t;
using I = int64_t;
static constexpr I unit = I(1) << 24, INF = 1000 * unit;
static constexpr int MAXN = 25, MAXH = MAXN / 2 + 1;
using Coeff = string; // unsigned bytes of positive magnitudes
unsigned coeff(char x) {
    return static_cast<unsigned char>(x);
}
// Law of a symmetric sum, fully encoded by the shifted first moments.
// Values include the factor unit.
struct Pay {
    Coeff terms;
    vector<I> F;
    I mass;
    I val(int x = 0) const { return x < (int)F.size() ? F[x] : unit * x; }
    bool le(const Pay &q) const {
        if (mass > q.mass || val() > q.val())
            return false;
        for (int x = 1; x < (int)F.size(); x++)
            if (val(x) > q.val(x))
                return false;
        return true;
    }
    Pay(const Coeff &s) : terms(s) {
        int len = 0;
        // Palindromic distribution on the absolute value.
        array<I, 165> p{}, q{};
        p[0] = unit;
        assert(s.size() < 25);
        for (char b : s) {
            int v = coeff(b);
            assert(len + v < 165 && v);
            fill(q.begin(), q.begin() + len + v + 1, 0);
            for (int i = 0; i <= len; i++)
                if (p[i]) {
                    assert((p[i] & 1) == 0);
                    q[i + v] += p[i] / 2;
                    q[abs(i - v)] += p[i] / 2;
                }
            p = q;
            len += v;
        }
        mass = len;
        F.resize(len + 1);
        I cum = 0;
        for (int i = 0; i <= len; i++)
            F[0] += i * p[i];
        for (int t = 0; t < len; t++) {
            cum += p[t];
            F[t + 1] = F[t] + cum;
        }
        assert(F.back() == len * unit);
    }
};
Coeff mergeC(Coeff a, const Coeff &b, int v) {
    a += b;
    if (v)
        a.push_back((char)v);
    sort(a.begin(), a.end(), [](char x, char y) { return coeff(x) > coeff(y); });
    return a;
}
// One admissible list of pointwise nondominated laws.
struct Front {
    vector<Pay> f;
    I least() const {
        I v = INF;
        for (auto &a : f)
            v = min(v, a.val());
        return v;
    }
    void put(Pay &&p) {
        for (auto &q : f)
            if (q.le(p))
                return;
        erase_if(f, [&](Pay &q) { return p.le(q); });
        f.push_back(move(p));
    }
    void merge(const Pay &a, const Pay &b, int v) {
        int m = a.mass + b.mass + v;
        I base = max({v * unit, a.val(), b.val()});
        for (auto &q : f)
            if (q.mass <= m && q.val() <= base && q.mass * unit <= base)
                return;
        auto z = mergeC(a.terms, b.terms, v);
        for (auto &q : f)
            if (q.terms == z)
                return;
        put(Pay(z));
    }
};
using Tokens = array<int, 5>; // R RR B BB RB
int encode(Tokens x) {
    int q = 0;
    for (int v : x)
        q = q * 32 + v;
    return q;
}
Tokens swapT(Tokens x) {
    return {x[2], x[3], x[0], x[1], x[4]};
}
unordered_map<int, Front> freeCache;
int nr(Tokens x) {
    return x[0] + 2 * x[1] + x[4];
}
int nb(Tokens x) {
    return x[2] + 2 * x[3] + x[4];
}
int maxf = 0;
const Front &free_curves(Tokens x) {
    if (nr(x) > nb(x))
        x = swapT(x);
    auto [it, inserted] = freeCache.try_emplace(encode(x));
    Front &ans = it->second;
    if (!inserted)
        return ans;
    int red = nr(x), blue = nb(x);
    int total = accumulate(x.begin(), x.end(), 0);
    assert(total > 0);
    if (red == 0 || total == 1 || x[4] == total) {
        ans.put(Pay(""));
        return ans;
    }
    Tokens a{};
    int last = encode(x);
    while (true) {
        int j = 4;
        for (; j >= 0 && a[j] == x[j]; --j)
            a[j] = 0;
        if (j < 0)
            break;
        a[j]++;
        int ix = encode(a);
        if (ix + ix > last)
            break;
        Tokens b;
        for (int i = 0; i < 5; i++)
            b[i] = x[i] - a[i];
        int v = abs(nr(a) * blue - nb(a) * red);
        auto &l = free_curves(a);
        auto &r = free_curves(b);
        for (auto &p : l.f)
            for (auto &q : r.f)
                ans.merge(p, q, v);
    }
    assert(!ans.f.empty());
    maxf = max((int)ans.f.size(), maxf);
    return ans;
}
struct Edge {
    int i, j, z;
    I fee;
};
map<pair<int, int>, vector<Edge>> cache_edge;
const vector<Edge> &edges(int n, int m) {
    auto [it, b] = cache_edge.try_emplace({n, m});
    auto &v = it->second;
    if (!b)
        return v;
    for (int i = 0; 2 * i <= n; i++)
        for (int j = 0; 2 * j <= m; j++)
            for (int z = 0; z <= min(n - 2 * i, m - 2 * j); z++) {
                Tokens x{n - 2 * i - z, i, m - 2 * j - z, j, z};
                v.push_back({i, j, z, z * unit + free_curves(x).least()});
            }
    return v;
}
using Fees = array<I, MAXH>;
Fees leafprice() {
    Fees p;
    p.fill(INF);
    p[0] = 0;
    return p;
}
Fees combine_price(int a, int b, const Fees &A, const Fees &B) {
    Fees p;
    p.fill(INF);
    for (auto [i, j, z, fee] : edges(a, b))
        p[i + j + z] = min(p[i + j + z], fee + A[i] + B[j]);
    return p;
}
// Every shape in a class has the same free price for every incoming mark count.
struct Cat {
    int n, h;
    Fees fee;
    u64 count;
    // Distinct products of two child classes that have this profile.
    vector<pair<int, int>> prod;
};
vector<Cat> cats;
vector<int> at[MAXN + 1];
u64 productCount(int i, int j) {
    u64 x = cats[i].count, y = cats[j].count;
    return i == j ? x * (x + 1) / 2 : x * y;
}
// Class membership depends on the whole free-price vector and cherry count.
void categories(int n) {
    cats.reserve(1000000);
    cats.push_back(Cat{1, 0, leafprice(), 1, {}});
    at[1].push_back(0);
    for (int m = 2; m <= n; m++) {
        map<pair<int, Fees>, int> mp;
        int w = 0;
        u64 size = 0;
        for (int u = 1; 2 * u <= m; u++)
            for (int i : at[u])
                for (int j : at[m - u]) {
                    if (2 * u == m && j < i)
                        continue;
                    int h = (m == 2) + cats[i].h + cats[j].h;
                    Fees p = combine_price(u, m - u, cats[i].fee, cats[j].fee);
                    auto [it, ok] = mp.emplace(pair{h, p}, (int)cats.size());
                    if (ok) {
                        at[m].push_back(it->second);
                        cats.push_back(Cat{m, h, p, 0, {}});
                    }
                    Cat &t = cats[it->second];
                    u64 c = productCount(i, j);
                    t.count += c;
                    t.prod.emplace_back(i, j);
                    w++;
                    size += c;
                }
        cout << "size " << m << " shapes " << size << " classes " << mp.size() << " products "
             << w << " curves " << freeCache.size() << " width " << maxf << " cpu "
             << double(clock()) / CLOCKS_PER_SEC << endl;
    }
}

// ===== II. Intersect both inexpensive root tests =====

// Group by root child sizes and original cherry counts.
using Sig = array<int, 3>;
using Pair = pair<int, int>;
using Plane = array<array<I, MAXH>, MAXH>;
struct Group {
    Sig sig;
    vector<Pair> products;
};
int N, CUT;
vector<Group> pools;

void buildpool(int n) {
    categories(n);
    N = n;
    map<Sig, int> m;
    for (int i : at[n])
        for (auto [l, r] : cats[i].prod) {
            auto [u, v] = pair{l, r};
            if (cats[l].n == cats[r].n && cats[l].h > cats[r].h)
                swap(u, v);
            Sig s{cats[u].n, cats[u].h, cats[v].h};
            auto [it, ins] = m.emplace(s, (int)pools.size());
            if (ins)
                pools.push_back(Group{s, {}});
            pools[it->second].products.emplace_back(u, v);
        }
    cout << "pools " << pools.size() << endl;
}
struct Part {
    int i, j;
    const Front *f;
};
map<array<int, 3>, vector<Part>> tab;
const vector<Part> &free_part(int n, int h, int red) {
    auto [it, b] = tab.try_emplace(array<int, 3>{n, h, red});
    auto &ans = it->second;
    if (!b)
        return ans;
    for (int z = 0; z <= h; z++)
        for (int i = 0; i <= h - z; i++) {
            int j = h - i - z;
            int r = red - z - 2 * i, bl = n - red - z - 2 * j;
            if (r < 0 || bl < 0)
                continue;
            auto &F = free_curves({r, i, bl, j, z});
            ans.push_back({i, j, &F});
        }
    return ans;
}
I shiftcost(const Pay &x, const Pay &y, int v) {
    if (v >= x.mass + y.mass)
        return v * unit;
    if (x.terms.empty())
        return y.val(v);
    if (y.terms.empty())
        return x.val(v);
    // F(s+1)-2 F(s)+F(s-1)=Pr(|S|=s) for s>0.
    auto &a = x.mass <= y.mass ? x : y;
    auto &b = x.mass <= y.mass ? y : x;
    I num = (a.val(1) - a.val(0)) * b.val(v);
    for (int s = 1; s <= a.mass; s++) {
        I prob = a.val(s + 1) - 2 * a.val(s) + a.val(s - 1);
        num += prob * ((b.val(v + s) + b.val(abs(v - s))) / 2);
    }
    assert(num % unit == 0);
    return num / unit;
}
map<pair<Sig, int>, Plane> relaxed;
const Plane &relaxed_root(Sig s, int r) {
    auto [it, init] = relaxed.try_emplace({s, r});
    auto &q = it->second;
    if (!init)
        return q;
    for (auto &r : q)
        r.fill(INF);
    auto [p, h1, h2] = s;
    int h = h1 + h2;
    for (int y = max(0, p + r - N); y <= min(p, r); y++) {
        int d = abs(N * y - p * r);
        if (d > CUT)
            continue;
        for (auto u : free_part(p, h1, y))
            for (auto v : free_part(N - p, h2, r - y)) {
                int i = u.i + v.i, j = u.j + v.j;
                for (auto &l : u.f->f)
                    for (auto &b : v.f->f)
                        q[i][j] = min(q[i][j], shiftcost(l, b, d) + (h - i - j) * unit);
            }
    }
    return q;
}
struct Good {
    vector<Pair> list;
    u64 count = 0;
};
// Select products of child classes for a fixed opposite root signature.
Good filter(const Group &g, Sig opposite) {

    auto p = g.sig[0];
    vector<tuple<int, int, I>> keys;
    auto &q = relaxed_root(opposite, p);
    for (int i = 0; i <= p / 2; i++)
        for (int j = 0; j <= (N - p) / 2; j++) {
            if (q[i][j] <= CUT * unit)
                keys.emplace_back(i, j, CUT * unit - q[i][j]);
        }
    Good ans;
    if (keys.empty())
        return ans;
    for (auto uv : g.products) {
        auto &x = cats[uv.first];
        auto &y = cats[uv.second];
        for (auto [i, j, k] : keys)
            if (x.fee[i] + y.fee[j] <= k) {
                ans.count += productCount(uv.first, uv.second);
                ans.list.push_back(uv);
                break;
            }
    }
    return ans;
}

void relaxed_pairs(int n, int s, const function<void(int, int, const Good &, const Good &)> &cb) {
    CUT = s;
    relaxed.clear();
    u64 nd = 0, nc = 0, groups = 0;
    for (int i = 0; i < pools.size(); i++)
        for (int j = 0; j <= i; j++) {
            auto &U = pools[i];
            auto &V = pools[j];

            auto a = filter(U, V.sig);
            if (!a.count)
                continue;
            auto b = filter(V, U.sig);
            if (!b.count)
                continue;
            u64 cnt = i == j ? a.count * (a.count + 1) / 2 : a.count * b.count;
            nd += cnt;
            nc += (i == j ? a.list.size() * (a.list.size() + 1) / 2
                          : a.list.size() * b.list.size());
            groups++;
            cb(i, j, a, b);
        }
    cout << "relax " << n << " " << s << " pairs " << nd << " products " << nc << " groups "
         << groups << " cpu " << double(clock()) / CLOCKS_PER_SEC << endl;
}

// ===== III. Materialize ordinary shapes and test the actual roots =====

struct Shape {
    int a, b, cl, n, h;
};
vector<Shape> tr;
unordered_map<u64, Pair> bundles;
u64 key(int x, int y) {
    return (u64(x) << 32) | unsigned(y);
}
void materialize() {
    size_t expected = 0;
    for (auto &c : cats)
        expected += c.count;
    tr.reserve(expected);
    vector<Pair> range(cats.size());
    tr.push_back({-1, -1, 0, 1, 0});
    range[0] = {0, 1};
    for (int n = 2; n <= N; n++)
        for (int id : at[n]) {
            int start = tr.size();
            auto &cat = cats[id];
            for (auto [x, y] : cat.prod) {
                if (n == N && cats[x].n == cats[y].n && cats[x].h > cats[y].h)
                    swap(x, y);
                int j = tr.size();
                for (int a = range[x].first; a < range[x].second; a++)
                    for (int b = x == y ? a : range[y].first; b < range[y].second; b++)
                        tr.push_back({a, b, id, n, cat.h});
                if (n == N)
                    bundles.emplace(key(x, y), Pair{j, int(tr.size())});
            }
            assert(cat.count == tr.size() - start);
            range[id] = {start, int(tr.size())};
        }
    cout << "materialized " << tr.size() << " shapes" << endl;
}
string describe(int x) {
    if (!x)
        return ".";
    return "(" + describe(tr[x].a) + describe(tr[x].b) + ")";
}

// Intern the nondominated laws at each actual child.
namespace slim {
deque<Pay> pay{Pay("")};
unordered_map<u64, int> memo;
unordered_map<Coeff, int> ids{{"", 0}};
int merge(int a, int b, int v) {
    if (a > b)
        swap(a, b);
    if (!v && !a)
        return b;
    assert(unsigned(b) < 0x1000000);
    auto [it, inserted] = memo.try_emplace((u64(a) << 32) | (u64(b) << 8) | u64(v), -1);
    if (!inserted)
        return it->second;
    auto z = mergeC(pay[a].terms, pay[b].terms, v);
    auto [x, fresh] = ids.try_emplace(z, pay.size());
    if (fresh)
        pay.emplace_back(z);
    return it->second = x->second;
}
struct Output {
    vector<int> q;
    void put(int i) {
        auto &p = pay[i];
        for (int j : q)
            if (i == j || pay[j].le(p))
                return;
        erase_if(q, [&](int j) { return p.le(pay[j]); });
        q.push_back(i);
    }
};
} // namespace slim
struct PartF {
    int i, j, c;
};
using ListF = vector<PartF>;
unordered_map<u64, ListF> exactCache;
const ListF &exact_sub(int idx, int r) {
    auto [u, v, cl, n, h] = tr[idx];
    auto [it, init] = exactCache.try_emplace(key(idx, r));
    auto &ans = it->second;
    if (!init)
        return ans;
    if (!r || r == n || n <= 2) {
        ans.push_back({r == n ? h : 0, !r ? h : 0, 0});
        return ans;
    }
    if (2 * r > n) {
        ans = exact_sub(idx, n - r);
        for (auto &f : ans)
            swap(f.i, f.j);
        return ans;
    }
    slim::Output best[MAXH][MAXH];
    auto p = tr[u].n;
    for (int x = max(0, p + r - n); x <= min(p, r); x++) {
        int d = abs(n * x - r * p);
        if (d > CUT)
            continue;
        auto &A = exact_sub(u, x);
        auto &B = exact_sub(v, r - x);
        for (auto &l : A)
            for (auto &b : B) {
                int i = l.i + b.i, j = l.j + b.j;
                best[i][j].put(slim::merge(l.c, b.c, d));
            }
    }
    for (int i = 0; i <= h; i++)
        for (int j = 0; i + j <= h; j++) {
            for (int c : best[i][j].q)
                ans.push_back({i, j, c});
        }
    return ans;
}

// ===== Additional reciprocal test with fixed root partitions =====
int feeLimit;
// Track the two sides of the opposite root at every level.
// Indices in blue-major order for h0 whole marks in root-left and h1 in root-right.
namespace bi {
int offset(int p, int i, int j) {
    return i + (p / 2 + 1) * j;
}
using Costs = vector<I>;
struct Move {
    unsigned char x, l, r, k;
    I w;
};
vector<Move> choices[26][26][26];
// Enumerate three sorts of whole marks in each side of the
// source root: fully in the target left child, fully in the right
// child, or crossing the split. Flatten the two intact counts at
// each child to an offset in its conditioned price table.
const vector<Move> &moves(int a, int b, int p) {
    auto &mv = choices[a][b][p];
    if (!mv.empty())
        return mv;
    int n = a + b, q = n - p;
    int cap = CUT - (N / 2 - 1);
    for (int x = max(0, p - b); x <= min(a, p); x++) {
        int d = abs(n * x - a * p);
        if (d > cap)
            continue;
        for (int h = 0; 2 * h <= p; h++)
            for (int k = 0; 2 * k <= q; k++) {
                for (auto z : free_part(p, h, x))
                    for (auto y : free_part(q, k, a - x)) {
                        int s = h + k - z.i - z.j - y.i - y.j;
                        I val = INF;
                        if (s + d > cap)
                            continue;
                        for (auto &l : z.f->f)
                            for (auto &r : y.f->f)
                                val = min(val, s * unit + shiftcost(l, r, d));
                        int left = offset(x, z.i, y.i), right = offset(p - x, z.j, y.j),
                            res = offset(p, h, k);
                        assert(max({left, right, res}) < 256);
                        if (val <= cap * unit)
                            mv.push_back({(unsigned char)x, (unsigned char)left,
                                          (unsigned char)right, (unsigned char)res, val});
                    }
            }
    }
    return mv;
}
unordered_map<u64, Costs> qp;
long long evals = 0, trans = 0;
// Q_u(p) relaxes geometry within the two sides of the source root.
// It propagates the number p of leaves from the first side.
const Costs &table(int u, int p) {
    auto [it, make] = qp.try_emplace(key(u, p));
    auto &Q = it->second;
    if (!make)
        return Q;
    evals++;
    auto [a, b, cl, n, h] = tr[u];
    assert(p >= 0 && p <= n);
    if (!p || p == n) {
        auto &v = cats[cl].fee;
        Q.assign(v.begin(), v.begin() + n / 2 + 1);
        return Q;
    }
    Q.assign((p / 2 + 1) * ((n - p) / 2 + 1), INF);
    auto &mv = moves(tr[a].n, tr[b].n, p);
    const I *l[26] = {}, *r[26] = {};
    trans += mv.size();
    for (auto [x, i, j, k, v] : mv) {
        if (!l[x]) {
            l[x] = table(a, x).data();
            r[x] = table(b, p - x).data();
        }
        Q[k] = min(Q[k], v + l[x][i] + r[x][j]);
    }
    return Q;
}
struct RootOpt {
    I w;
    unsigned char x, i, j;
};
using RootList = vector<RootOpt>;
Fees price[26];
long long nlist = 0, popt = 0;
unordered_map<u64, RootList> rl;
// Enumerate mark counts separately within the two actual
// source children. x is the first-child intersection size.
const RootList &list(int t, int r) {
    auto [it, m] = rl.try_emplace(key(t, r));
    auto &v = it->second;
    if (!m)
        return v;
    auto [a, b, cl, n, h] = tr[t];
    assert(n == N);
    int p = tr[a].n;
    nlist++;
    for (int x = max(0, r + p - n); x <= min(p, r); x++) {
        int d = abs(n * x - r * p);
        if (d > feeLimit)
            continue;
        auto &A = exact_sub(a, x);
        auto &B = exact_sub(b, r - x);
        for (auto &l : A)
            for (auto &q : B) {
                int i = l.i + q.i, j = l.j + q.j, z = h - i - j;
                I limit = unit * CUT - price[r][i] - price[n - r][j];
                if ((z + d) * unit > limit)
                    continue;
                I w = z * unit + shiftcost(slim::pay[l.c], slim::pay[q.c], d);
                if (w > limit)
                    continue;
                v.push_back({w, (unsigned char)x, (unsigned char)offset(x, l.i, q.i),
                             (unsigned char)offset(p - x, l.j, q.j)});
            }
    }
    sort(v.begin(), v.end(), [](auto &l, auto &r) { return l.w < r.w; });
    popt += v.size();
    return v;
}
void prepare() {
    for (int n = 1; n <= N; n++) {
        price[n].fill(INF);
        for (int j : at[n])
            for (int k = 0; 2 * k <= n; k++)
                price[n][k] = min(price[n][k], cats[j].fee[k]);
    }
    feeLimit = CUT - N / 2 + 1;
}
void recycle() {
    if (rl.size() > 320000 || exactCache.size() > 460000 || popt > 4500000) {
        rl.clear();
        popt = 0;
        exactCache.clear();
        slim::pay.clear();
        slim::pay.emplace_back("");
        slim::memo.clear();
        slim::ids.clear();
        slim::ids[""] = 0;
    }
    if (qp.size() > 1100000)
        qp.clear();
}
void stats() {
    cout << " tables " << evals << " mp " << qp.size() << " trans " << trans << " lists " << nlist
         << " saved " << popt << " CPU " << double(clock()) / CLOCKS_PER_SEC << endl;
}
} // namespace bi
namespace reciprocal {
using namespace bi;
struct View {
    int id;
    const I *a, *b;
};
using Parts = vector<View>;
struct Side {
    Parts arr[MAXH];
};
u64 groups = 0, shown = 0, passed = 0, raw = 0, tried = 0, nroot = 0;
int available(int w, int q) {
    return (w / 2 + 1) * (q / 2 + 1);
}
// Both tests use the same x. First relax the shapes within
// the opposite root children. No shape-pair products needed yet.
Side relaxed_side(const Good &a, Sig sig, int bound) {
    Side out;
    auto [p, h0, h1] = sig;

    int r = cats[a.list.front().first].n;
    int k = offset(p, h0, h1);
    array<vector<Move>, MAXH> W;
    for (auto &m : moves(r, N - r, p))
        if (m.k == k)
            W[m.x].push_back(m);
    vector<int> xs;
    for (int x = 0; x <= min(r, p); x++)
        if (!W[x].empty()) {
            sort(W[x].begin(), W[x].end(), [](auto &a, auto &b) { return a.w < b.w; });
            xs.push_back(x);
        }
    for (auto [i, j] : a.list) {
        auto [start, end] = bundles.at(key(i, j));
        auto &l = cats[i].fee, &q = cats[j].fee;
        for (int x : xs) {
            if (!(bound & (1 << x)))
                continue;
            auto &V = W[x];
            bool ok = false;
            for (auto m : V) {
                int y = m.l % (x / 2 + 1) + m.l / (x / 2 + 1);
                int z = m.r % ((p - x) / 2 + 1) + m.r / ((p - x) / 2 + 1);
                if (m.w + l[y] + q[z] <= CUT * unit) {
                    ok = true;
                    break;
                }
            }
            if (!ok)
                continue;
            for (int t = start; t < end; t++) {
                shown++;
                auto &s = tr[t];
                auto &A = table(s.a, x), &B = table(s.b, p - x);
                for (auto m : V)
                    if (m.w + A[m.l] + B[m.r] <= CUT * unit) {
                        passed++;
                        out.arr[x].push_back({t, A.data(), B.data()});
                        break;
                    }
            }
        }
    }
    return out;
}
int support(const Side &S) {
    int q = 0;
    for (int j = 0; j < MAXH; j++)
        if (!S.arr[j].empty())
            q |= 1 << j;
    return q;
}
struct Actual {
    View v;
    vector<RootOpt> opts;
};
using Actuals = vector<Actual>;
// A target shape offering both child costs would have to
// meet at least the coordinatewise minima of the whole collection.
Actuals material(const Parts &a, const Parts &op, int p, int r, int x) {
    int nA = available(x, r - x), nB = available(p - x, N - r - p + x);
    vector<I> maa(nA, INF), mbb(nB, INF);
    for (auto v : op) {
        for (int i = 0; i < nA; i++)
            maa[i] = min(maa[i], v.a[i]);
        for (int i = 0; i < nB; i++)
            mbb[i] = min(mbb[i], v.b[i]);
    }
    Actuals res;
    for (auto &v : a) {
        auto &w = bi::list(v.id, r);
        Actual u{v, {}};
        for (auto &q : w)
            if (q.x == x && q.w + maa[q.i] + mbb[q.j] <= CUT * unit)
                u.opts.push_back(q);
        if (!u.opts.empty())
            res.push_back(move(u));
    }
    return res;
}
inline bool feasible(const Actual &t, const View &u) {
    for (auto &m : t.opts)
        if (u.a[m.i] + u.b[m.j] + m.w <= CUT * unit)
            return true;
    return false;
}
template <class F> void find_roots(int n, int cut, F cb) {
    CUT = cut;
    prepare();
    long long last = 0;
    relaxed_pairs(n, cut, [&](int i, int j, const Good &a, const Good &b) {
        groups++;
        if (clock() - last > 8LL * CLOCKS_PER_SEC) {
            cout << "group " << groups << " shown " << shown << " passed " << passed << " raw "
                 << raw << " tried " << reciprocal::tried << " hits " << nroot;
            stats();
            last = clock();
        }
        bi::recycle();
        auto z = pools[i].sig, w = pools[j].sig;
        auto X = relaxed_side(a, w, -1);
        int mask = support(X);
        if (!mask)
            return;
        auto Y = relaxed_side(b, z, mask);
        int p = z[0], r = w[0];
        for (int x = 0; x <= min(p, r); x++) {
            auto &A = X.arr[x], &B = Y.arr[x];
            if (A.empty() || B.empty())
                continue;
            raw += A.size() * B.size();
            auto T = material(A, B, p, r, x);
            if (T.empty())
                continue;
            auto U = material(B, A, r, p, x);
            if (U.empty())
                continue;
            if (i == j)
                assert(T.size() == U.size());
            for (int a1 = 0; a1 < T.size(); a1++)
                for (int b1 = i == j ? a1 : 0; b1 < U.size(); b1++) {
                    auto &v = T[a1], &w = U[b1];
                    reciprocal::tried++;
                    if (feasible(v, w.v) && feasible(w, v.v)) {
                        nroot++;
                        cb(v.v.id, w.v.id);
                    }
                }
        }
    });
    cout << "final groups " << groups << " shown " << shown << " passed " << passed << " raw "
         << raw << " tried " << reciprocal::tried << " hits " << nroot;
    stats();
}
} // namespace reciprocal
// ===== IV. Consistent directional costs on marked projections =====

namespace projection {
// Projection ids 0,1,2 are empty, leaf, original cherry. An ordinary
// join of leaves is a different node. Unary nodes are suppressed.
struct Node {
    int l, r, n, h;
};
deque<Node> pt = {{-1, -1, 0, 0}, {0, 0, 1, 0}, {1, 1, 2, 1}};
unordered_map<u64, int> nodes;
int join(int a, int b) {
    if (a > b)
        swap(a, b);
    if (a == 0)
        return b;
    auto [it, fresh] = nodes.try_emplace(key(a, b), int(pt.size()));
    if (fresh)
        pt.push_back({a, b, pt[a].n + pt[b].n, pt[a].h + pt[b].h});
    return it->second;
}
vector<int> orig;
int mark(int i) {
    if (i <= 1)
        return i + 1;
    if (orig[i])
        return orig[i];
    return orig[i] = join(mark(tr[i].a), mark(tr[i].b));
}
deque<Pay> pay{Pay("")};
unordered_map<Coeff, int> code{{"", 0}};
unordered_map<u64, int> combine_id;
int cap;
int feeid(int x, int y, int v) {
    if (!x && !v)
        return y;
    if (!y && !v)
        return x;
    if (x > y)
        swap(x, y);
    assert(y < 0x1000000);
    u64 a = (u64(x) << 32) | (u64(y) << 8) | v;
    auto [u, b] = combine_id.try_emplace(a, -1);
    if (!b)
        return u->second;
    auto s = mergeC(pay[x].terms, pay[y].terms, v);
    auto [it, ins] = code.try_emplace(s, int(pay.size()));
    if (ins)
        pay.emplace_back(s);
    if (pay[it->second].val() > unit * cap)
        return -1;
    return u->second = it->second;
}
struct Color {
    int a, b, f;
    auto operator<=>(const Color &) const = default;
};
// Physical colourings inside one source child. Keep the physical mask
// even for equal projection pairs. Only interchangeable source subtrees
// are reduced.
struct Paint {
    unsigned mask;
    int a, b, f;
};
unordered_map<u64, vector<Paint>> painted;
u64 physical = 0;
const vector<Paint> &paints(int t, int r) {
    auto [it, init] = painted.try_emplace(key(t, r));
    auto &ans = it->second;
    if (!init)
        return ans;
    auto [a, b, cl, n, h] = tr[t];
    if (!r || r == n) {
        ans.push_back({(1u << r) - 1, r ? mark(t) : 0, r ? 0 : mark(t), 0});
        return ans;
    }
    if (n == 2) {
        ans.push_back({1, 1, 1, 0});
        return ans;
    }
    int k = tr[a].n;
    for (int i = max(0, k + r - n); i <= min(r, k); i++) {
        int d = abs(n * i - k * r);
        if (d > cap || (a == b && i > r - i))
            continue;
        auto &A = paints(a, i);
        auto &B = paints(b, r - i);
        for (int j = 0; j < A.size(); j++)
            for (int q = (a == b && i == r - i) ? j : 0; q < B.size(); q++) {
                auto &l = A[j], &u = B[q];
                int f = feeid(l.f, u.f, d);
                if (f < 0)
                    continue;
                ans.push_back({l.mask | (u.mask << k), join(l.a, u.a), join(l.b, u.b), f});
            }
    }
    physical += ans.size();
    return ans;
}
struct Option {
    int a, b;
    I w, estimate;
};
// Minimum cost from the rest of the tree, for each subtree size
// and number of surviving marked cherries. Use free columns only.
Fees outside[MAXN + 1];
void propagate() {
    for (auto &row : outside)
        row.fill(INF);
    outside[N].fill(0);
    for (int n = N; n >= 2; n--)
        for (int r = 1; r <= n / 2; r++)
            for (auto [i, j, z, w] : edges(r, n - r)) {
                I v = w + outside[n][i + j + z];
                outside[r][i] = min(outside[r][i], v + bi::price[n - r][j]);
                outside[n - r][j] = min(outside[n - r][j], v + bi::price[r][i]);
            }
}

unordered_map<u64, vector<Color>> coltab;
const vector<Color> &color(int t, int r);
template <class F> void enumerate(int t, int r, F cb) {
    auto [a, b, n, h] = pt[t];
    if (!r) {
        cb(0, t, 0, 0, 0);
        return;
    }
    if (r == n) {
        cb(t, 0, 0, 0, 0);
        return;
    }
    assert(0 < r && r < n);
    if (t == 2) {
        cb(1, 1, 0, 0, 0);
        return;
    }
    int p = pt[a].n;
    for (int i = max(0, p + r - n); i <= min(r, p); i++) {
        int d = abs(i * n - p * r);
        if (d > cap || (a == b && i > r - i))
            continue;
        auto &L = color(a, i);
        auto &R = color(b, r - i);
        bool equal = a == b && i == r - i;
        for (int u = 0; u < (int)L.size(); u++) {
            auto &l = L[u];
            for (int v = equal ? u : 0; v < (int)R.size(); v++) {
                auto &q = R[v];
                cb(join(l.a, q.a), join(l.b, q.b), l.f, q.f, d);
            }
        }
    }
}
long long ncolors = 0, noptions = 0, ntries = 0, nvals = 0;
const vector<Color> &color(int t, int r) {
    auto [it, fill] = coltab.try_emplace(key(t, r));
    auto &ans = it->second;
    if (!fill)
        return ans;
    enumerate(t, r, [&](int a, int b, int l, int q, int d) {
        int z = feeid(l, q, d);
        if (z != -1)
            ans.push_back({a, b, z});
    });
    if (ans.size() > 1) {
        sort(ans.begin(), ans.end());
        ans.erase(unique(ans.begin(), ans.end()), ans.end());
    }
    ncolors += ans.size();
    return ans;
}

unordered_map<u64, vector<Option>> opt;
long long nenum = 0;
// Minimize over all colourings having the same two child projections.
vector<Option> generate(int t, int r, I maximum, const Plane *maxima = nullptr) {
    vector<Option> v;
    int n = pt[t].n;
    // "maximum" caps just this column and "budget" caps the subtree.
    // A lower bound for the two children is debited only from the latter.
    I budget = CUT * unit - outside[n][pt[t].h];
    enumerate(t, r, [&](int a, int b, int l, int q, int d) {
        nenum++;
        int i = pt[a].h, j = pt[b].h;
        int z = pt[t].h - i - j;
        assert(z >= 0);
        I lo = bi::price[r][i] + bi::price[n - r][j];
        I limit = maxima ? (*maxima)[i][j] : min(maximum, budget - lo);
        if ((z + d) * unit > limit)
            return;
        I y = shiftcost(pay[l], pay[q], d) + z * unit;
        if (y <= limit)
            v.push_back({a, b, y, y + lo});
    });
    if (v.size() > 1) {
        sort(v.begin(), v.end(),
             [](auto &x, auto &y) { return tie(x.a, x.b, x.w) < tie(y.a, y.b, y.w); });
        v.erase(
            unique(v.begin(), v.end(), [](auto &x, auto &y) { return x.a == y.a && x.b == y.b; }),
            v.end());
        sort(v.begin(), v.end(), [](auto &x, auto &y) { return x.estimate < y.estimate; });
    }
    noptions += v.size();
    return v;
}
const vector<Option> &options(int t, int r) {
    auto [it, ins] = opt.try_emplace(key(t, r));
    auto &out = it->second;
    if (ins)
        out = generate(t, r, unit * cap);
    return out;
}
// A memo entry is either an exact value within the tested budget
// or a lower bound above a previously tested budget.
struct Bound {
    I low;
    bool exact;
};
unordered_map<u64, Bound> memo;
I lower(int t, int u) {
    return cats[tr[u].cl].fee[pt[t].h];
}
I cost(int t, int u, I limit);
I minimize(int u, I lo, I limit, const vector<Option> &arr) {
    int l = tr[u].a, r = tr[u].b;
    I best = limit + 1;
    for (auto [x, y, w, estimate] : arr) {
        if (estimate >= best)
            break;
        ntries++;
        I a = lower(x, l), b = lower(y, r);
        if (w + a + b >= best)
            continue;
        I m = cost(x, l, best - w - b - 1);
        if (w + m + b >= best)
            continue;
        I n = cost(y, r, best - w - m - 1);
        if (w + m + n >= best)
            continue;
        best = w + m + n;
        if (best == lo)
            break;
    }
    assert(best >= lo);
    return best;
}
I cost(int t, int u, I limit) {
    assert(pt[t].n == tr[u].n);
    const auto &U = tr[u];
    if (U.n <= 2)
        return (U.n - 1) * unit;
    auto [it, fresh] = memo.try_emplace(key(t, u), Bound{0, false});
    auto &bound = it->second;
    if (fresh)
        bound.low = lower(t, u);
    if (bound.exact || bound.low > limit)
        return bound.low;
    nvals++;
    auto &v = options(t, tr[U.a].n);
    I best = minimize(u, bound.low, limit, v);
    bound.low = best;
    bound.exact = (best <= limit);
    return best;
}
void counts(ostream &o) {
    o << " nodes " << pt.size() << " pays " << pay.size() << " composite " << combine_id.size()
      << " colors " << ncolors << " option " << noptions << " enumerated " << nenum << " tries "
      << ntries << " memo " << memo.size() << " D " << nvals << " CPU "
      << double(clock()) / CLOCKS_PER_SEC << endl;
}
// Cache lifetimes affect memory and running time only. Never clear an
// active recursion. Persistent projected-tree ids are never recycled.
long long since = 0;
void recycle(bool always = false) {
    if (!always && ncolors + noptions - since + 4LL * memo.size() < 8500000 &&
        physical < 3500000 && pay.size() < 460000 && combine_id.size() < 1600000)
        return;
    since = ncolors + noptions;
    physical = 0;
    painted.clear();
    coltab.clear();
    opt.clear();
    memo.clear();
    combine_id.clear();
    pay.clear();
    pay.emplace_back("");
    code.clear();
    code[""] = 0;
}
vector<Pair> sweep(vector<Pair> &input, int cut, bool verbose) {
    sort(input.begin(), input.end(), [](auto x, auto y) {
        auto k = [](int t) { return tr[tr[t].a].n; };
        return tuple{x.first, k(x.second), x.second} < tuple{y.first, k(y.second), y.second};
    });
    vector<Pair> out;
    I value = cut * unit;
    size_t until = 25000;
    for (size_t i = 0; i < input.size();) {
        if (i >= until && verbose) {
            cout << "sweep " << i << " kept " << out.size();
            counts(cout);
            until += until / 2;
        }
        recycle();
        auto [a, b] = input[i];
        int t = mark(a), r = tr[tr[b].a].n;
        size_t end = i + 1;
        while (end < input.size() && input[end].first == a && tr[tr[input[end].second].a].n == r)
            end++;
        // This group has one marked source and one required red count.
        // Keep any root charge that might fit any member's two child costs.
        Plane high;
        for (auto &row : high)
            row.fill(-1);
        for (size_t s = i; s < end; s++) {
            int u = input[s].second;
            auto &L = cats[tr[tr[u].a].cl].fee;
            auto &R = cats[tr[tr[u].b].cl].fee;
            for (int x = 0; 2 * x <= r; x++)
                for (int y = 0; 2 * y <= N - r; y++) {
                    high[x][y] = max(high[x][y], value - L[x] - R[y]);
                }
        }
        auto v = generate(t, r, value, &high);
        for (size_t s = i; s < end; s++) {
            int u = input[s].second;
            I answer = minimize(u, lower(t, u), value, v);
            if (answer <= value)
                out.emplace_back(u, a);
        }
        i = end;
    }
    cout << "sweep " << input.size() << " -> " << out.size();
    counts(cout);
    return out;
}
void start(int n, int cut) {
    buildpool(n);
    materialize();
    orig.resize(tr.size());
    CUT = cut;
    cap = cut - n / 2 + 1;
}

} // namespace projection

// Restrict a reverse-direction test by the current root colouring of T.
// t0,t1 are the projections of U's two root children into u. The mask
// records which leaves of u belong to the first one.
namespace forced {
using namespace projection;
struct Fix {
    int a, b, u;
    unsigned mask;
    bool operator==(const Fix &) const = default;
};
struct Hash {
    size_t operator()(Fix k) const {
        u64 y = key(k.a, k.b), z = key(k.u, k.mask);
        return (y * 0x9e3779b97f4a7c15ULL) ^ (z * 0xa24baed4963ee407ULL);
    }
};
unordered_map<Fix, Bound, Hash> known;
I restricted(int t0, int t1, int u, unsigned mask, I limit);
I evaluate(int t0, int t1, int u, unsigned mask, I lo, I limit) {
    auto &U = tr[u];
    int n = U.n, p = pt[t0].n, r = tr[U.a].n;
    unsigned A = mask & ((1u << r) - 1), B = mask >> r;
    int x = __builtin_popcount(A), d = abs(n * x - r * p);
    assert(__builtin_popcount(mask) == p && n == p + pt[t1].n);
    I best = limit + 1;
    if (d * unit > limit)
        return best;
    auto &L = color(t0, x), &R = color(t1, r - x);
    auto &ca = cats[tr[U.a].cl].fee, &cb = cats[tr[U.b].cl].fee;
    for (auto i : L)
        for (auto j : R) {
            int h = pt[i.a].h + pt[j.a].h, k = pt[i.b].h + pt[j.b].h,
                z = pt[t0].h + pt[t1].h - h - k;
            I left = ca[h], right = cb[k];
            if ((d + z) * unit + left + right >= best)
                continue;
            I w = z * unit + shiftcost(pay[i.f], pay[j.f], d);
            if (w + left + right >= best)
                continue;
            I a = restricted(i.a, j.a, U.a, A, best - w - right - 1);
            if (w + a + right >= best)
                continue;
            I b = restricted(i.b, j.b, U.b, B, best - w - a - 1);
            if (w + a + b < best) {
                best = w + a + b;
                if (best == lo)
                    return best;
            }
        }
    return best;
}
I restricted(int t0, int t1, int u, unsigned mask, I limit) {
    if (t0 == 0 || t1 == 0)
        return cost(t0 + t1, u, limit);
    if (tr[u].n <= 2)
        return unit;
    auto [it, fresh] = known.try_emplace(Fix{t0, t1, u, mask}, Bound{0, false});
    Bound &bound = it->second;
    if (fresh)
        bound.low = cats[tr[u].cl].fee[pt[t0].h + pt[t1].h];
    if (bound.exact || bound.low > limit)
        return bound.low;
    I val = evaluate(t0, t1, u, mask, bound.low, limit);
    assert(val >= bound.low);
    bound.low = val;
    bound.exact = val <= limit;
    return val;
}
// The reverse root cost and projections do not depend on the entire
// physical forward root mask, only the size of its intersection with
// the first child. Cache a superset of possible reverse options.
struct Pivot {
    int u, v, l, r;
    I w, a, b;
};
struct Test {
    int T, U;
    vector<Pivot> at[MAXH];
    bool done[MAXH] = {};
    Test(int t, int u) : T(t), U(u) {}
    const vector<Pivot> &collect(int x) {
        auto &v = at[x];
        if (done[x])
            return v;
        done[x] = true;
        auto &t = tr[T];
        auto &u = tr[U];
        int p = tr[t.a].n, r = tr[u.a].n;
        auto &A = color(mark(u.a), x);
        auto &B = color(mark(u.b), p - x);
        int d = abs(N * x - p * r);
        auto &L = bi::table(t.a, x), &R = bi::table(t.b, r - x);
        for (auto i : A)
            for (auto j : B) {
                int z = u.h - pt[i.a].h - pt[i.b].h - pt[j.a].h - pt[j.b].h;
                I l = L[bi::offset(x, pt[i.a].h, pt[j.a].h)],
                  q = R[bi::offset(r - x, pt[i.b].h, pt[j.b].h)];
                if ((z + d) * unit + l + q > CUT * unit)
                    continue;
                I w = z * unit + shiftcost(pay[i.f], pay[j.f], d);
                if (w + l + q > CUT * unit)
                    continue;
                int a = join(i.a, j.a), b = join(i.b, j.b);
                I ca = cost(a, t.a, CUT * unit - w - q);
                if (w + ca + q > CUT * unit)
                    continue;
                I cb = cost(b, t.b, CUT * unit - w - ca);
                if (w + ca + cb > CUT * unit)
                    continue;
                v.push_back({i.a, j.a, i.b, j.b, w, ca, cb});
            }
        sort(v.begin(), v.end(),
             [](auto &p, auto &q) { return p.a + p.b + p.w < q.a + q.b + q.w; });
        return v;
    }
    bool valid(unsigned X) {
        if (known.size() > 500000)
            known.clear();
        auto &t = tr[T];
        int p = tr[t.a].n;
        unsigned m = X & ((1u << p) - 1), n = X >> p;
        int x = __builtin_popcount(m);
        for (auto [a, b, c, d, w, l, r] : collect(x)) {
            I left = restricted(a, b, t.a, m, CUT * unit - w - r);
            if (left + r + w > CUT * unit)
                continue;
            I right = restricted(c, d, t.b, n, CUT * unit - w - left);
            if (w + left + right <= CUT * unit) {
                return true;
            }
        }
        return false;
    }
};
} // namespace forced

// ===== V. Surviving label assignments and signed prefix tests =====

namespace solve {
using namespace projection;
using Mask = unsigned;
constexpr Mask all(int n) {
    return (Mask(1) << n) - 1;
}
int pop(Mask a) {
    return __builtin_popcount(a);
}
using Row = array<int16_t, 32>;
struct Split {
    Mask a, b;
    bool cherry;
};
struct Column {
    int z = 0;
    Row w{};
    I fee = 0;
};
struct State {
    int u;
    Mask s;
    I low;
    Mask scope = 0;
};

// For a fixed column, compute its exact degree-two Walsh coefficients.
// J(i,j) = E |sum w*x| x_i x_j.
using IndexSet = uint32_t;
struct Element {
    int cell;
    int value;
};
using Fourier = vector<Element>;
constexpr int MaxCells = 24 * 24;
int walsh(const Coeff &a, int x, int y) {
    // a sorted; remove a single copy of x and y, use the difference of shifts
    if (x < y)
        swap(x, y);
    static map<tuple<Coeff, int, int>, int> known;
    auto [it, fresh] = known.try_emplace(tuple{a, x, y}, 0);
    if (fresh) {
        Coeff b = a;
        b.erase(b.find(char(x)), 1);
        b.erase(b.find(char(y)), 1);
        Pay r(b);
        I d = r.val(x + y) - r.val(x - y);
        assert(d % 2 == 0 && d / 2 <= INT_MAX);
        it->second = int(d / 2);
    }
    return it->second;
}
Fourier coefficients(const Row &w) {
    Coeff a;
    int idx[24], k = 0;
    for (int i = 0; i < 24; i++)
        if (w[i]) {
            a.push_back(char(abs(w[i])));
            idx[k++] = i;
        }
    sort(a.begin(), a.end(), greater<char>());
    Fourier out;
    for (int t = 1; t < k; t++) {
        int i = idx[t];
        for (int m = 0; m < t; m++) {
            int j = idx[m];
            int v = walsh(a, abs(w[i]), abs(w[j]));
            if (w[i] * w[j] < 0)
                v = -v;
            if (v)
                out.push_back({24 * i + j, v});
        }
    }
    return out;
}
// Accumulate degree-two coefficients for the current prefix.
// The previous columns contribute a sum of absolute linear forms.
// Conditioning signs i,j may increase it by exactly |acc[i,j]|.
struct Moment {
    // Rows i and j may cancel each other only if some future column
    // can contain them both.
    int acc[MaxCells] = {};
    void change(const Fourier &q, int s) {
        for (auto [k, v] : q)
            acc[k] += s * v;
    }
    bool valid(int p, const vector<State> &todo, I slack) {
        IndexSet joined[24]{};
        for (auto &t : todo) {
            IndexSet r = t.scope;
            while (r) {
                int i = __builtin_ctz(r);
                r &= r - 1;
                joined[i] |= t.scope;
            }
        }
        for (int i = 1; i < p; i++) {
            IndexSet r = ((IndexSet(1) << i) - 1) & ~joined[i];
            while (r) {
                int j = __builtin_ctz(r);
                r &= r - 1;
                if (abs(acc[i * 24 + j]) > slack)
                    return false;
            }
        }
        return true;
    }
};

struct Choice {
    Column column;
    State a, b;
    I loss;
    Fourier cf;
    Mask rows;
};
// A feasible coupling of row signs at the root. Signs seen in each
// unresolved child are still an independent fair family. Within the
// two exclusive sets align the absolute sums by the same quantile and
// give them the same sign. Free rows can follow the resulting sum.
vector<pair<int, I>> distribution(const Pay &a) {
    vector<pair<int, I>> v;
    I prev = 0;
    for (int t = 0; t <= a.mass; t++) {
        I w = a.val(t + 1) - a.val(t);
        if (w > prev)
            v.emplace_back(t, w - prev);
        prev = w;
    }
    assert(prev == unit);
    return v;
}
I coupled(const Choice &v) {
    Coeff parts[4];
    Mask left = tr[v.a.u].n > 2 ? v.a.scope : 0, right = tr[v.b.u].n > 2 ? v.b.scope : 0;
    I fixed = v.column.z * unit;
    for (int i = 0; i < 24; i++) {
        int w = abs(v.column.w[i]);
        if (!w)
            continue;
        int j = ((left >> i) & 1) + 2 * ((right >> i) & 1);
        if (!j)
            fixed += unit * w;
        else
            parts[j].push_back(char(w));
    }
    Pay p(parts[3]);
    auto A = distribution(Pay(parts[1])), B = distribution(Pay(parts[2]));
    I t = 0;
    for (int i = 0, j = 0; i < A.size() && j < B.size();) {
        I w = min(A[i].second, B[j].second);
        t += w * p.val(A[i].first + B[j].first);
        if (!(A[i].second -= w))
            i++;
        if (!(B[j].second -= w))
            j++;
    }
    assert(t % unit == 0);
    I val = fixed + t / unit;
    assert(val >= v.column.fee);
    return val;
}

struct Choices {
    vector<Choice> v;
    I limit = -1;
};
long long nodes[30], attempts[30], extensions[30], good[30], nvec = 0, raw_choices[30];
void report() {
    cout << "level nodes attempts after_pair after_parity raw_splits" << endl;
    for (int i = 0; i < 25 && nodes[i]; i++)
        cout << i << " " << nodes[i] << " " << attempts[i] << " " << extensions[i] << " "
             << good[i] << " " << raw_choices[i] << endl;
    cout << "vectors " << nvec << endl;
}
struct TreeData {
    int root, n, p;
    vector<Split> rows;
    vector<int> mapping;
    unordered_map<u64, vector<Mask>> list;
    unordered_map<u64, Choices> cache;
    int add(int t, int st) {
        if (tr[t].n == 1)
            return 1u << st;
        auto &u = tr[t];
        Mask A = add(u.a, st), B = add(u.b, st + tr[u.a].n);
        rows.push_back({A, B, u.n == 2});
        return A | B;
    }
    TreeData(int t) : root(t), n(tr[t].n), p(n - 1 - tr[t].h), mapping(1u << n, -1) {
        add(t, 0);
        assert(n == N);
        mapping[0] = 0;
    }
    int project(int t, Mask s) {
        if (!s)
            return 0;
        auto &A = tr[t];
        if (s == all(A.n))
            return mark(t);
        if (pop(s) == 1)
            return 1;
        auto k = tr[A.a].n;
        return join(project(A.a, s & all(k)), project(A.b, s >> k));
    }
    int proj(Mask s) {
        if (mapping[s] < 0)
            mapping[s] = project(root, s);
        return mapping[s];
    }
    // Fix only label swaps that leave every previous assignment untouched.
    vector<Mask> enumerate0(int t, Mask S, int k) {
        int l = pop(S);
        if (k == l || !k)
            return {k ? S : 0};
        auto &T = tr[t];
        int n = tr[T.a].n;
        Mask A = S & all(n), B = S >> n;
        int ca = pop(A), cb = pop(B);
        bool same = T.a == T.b && S == all(T.n);
        vector<Mask> out;
        for (int i = max(k - cb, 0); i <= min(k, ca); i++) {
            if (same && i > k - i)
                break;
            auto a = enumerate0(T.a, A, i), b = enumerate0(T.b, B, k - i);
            for (int x = 0; x < a.size(); x++)
                for (int y = same && i == k - i ? x : 0; y < b.size(); y++)
                    out.push_back(a[x] | (b[y] << n));
        }
        return out;
    }
    const vector<Mask> &subsets(Mask S, int k) {
        auto [it, ok] = list.try_emplace(key(S, k));
        if (ok)
            it->second = enumerate0(root, S, k);
        return it->second;
    }
    Column compute(Mask X, Mask Y) const {
        Column c;
        Coeff d;
        int j = 0;
        for (auto &[a, b, ch] : rows) {
            int w = pop(a & X) * pop(b & Y) - pop(a & Y) * pop(b & X);
            if (ch) {
                c.z += abs(w);
                continue;
            }
            c.w[j++] = w;
            if (w)
                d.push_back(char(abs(w)));
        }
        c.fee = c.z * unit + Pay(d).val();
        return c;
    }
    Mask scope(Mask m) const {
        int i = 0;
        Mask q = 0;
        for (auto &[a, b, ch] : rows)
            if (!ch) {
                if ((a & m) && (b & m))
                    q |= Mask(1) << i;
                i++;
            }
        return q;
    }
    // Condition on the actual intersection counts on both sides of the
    // root. D may still minimize over different matchings below the split.
    vector<Choice> roots(State S, I limit) {
        auto &A = tr[root];
        auto &B = tr[S.u];
        assert(S.s == all(n));
        int p = tr[A.a].n, r = tr[B.a].n;
        I joint = S.low + limit;
        vector<Choice> out;
        for (int x = max(0, p + r - n); x <= min(p, r); x++) {
            int d = abs(n * x - p * r);
            if (d > cap || (A.a == A.b && x > r - x))
                continue;
            auto &L = paints(A.a, x);
            auto &R = paints(A.b, r - x);
            auto &left = bi::table(B.a, x);
            auto &right = bi::table(B.b, p - x);
            for (int i = 0; i < L.size(); i++) {
                auto &l = L[i];
                for (int j = (A.a == A.b && x == r - x) ? i : 0; j < R.size(); j++) {
                    raw_choices[0]++;
                    auto &q = R[j];
                    int i0 = pt[l.a].h, j0 = pt[l.b].h, i1 = pt[q.a].h, j1 = pt[q.b].h;
                    I pair = left[bi::offset(x, i0, i1)] + right[bi::offset(p - x, j0, j1)];
                    int z = A.h - i0 - j0 - i1 - j1;
                    if ((z + d) * unit + pair > joint)
                        continue;
                    I w = shiftcost(pay[l.f], pay[q.f], d) + z * unit;
                    if (w + pair > joint)
                        continue;
                    int m = join(l.a, q.a), s = join(l.b, q.b);
                    I low = lower(s, B.b);
                    I a = cost(m, B.a, joint - w - low);
                    if (a + low + w > joint)
                        continue;
                    I b = cost(s, B.b, joint - w - a);
                    if (a + b + w > joint)
                        continue;
                    Mask X = l.mask | (q.mask << p), Y = S.s ^ X;
                    auto c = compute(X, Y);
                    assert(c.fee == w);
                    Mask used = 0;
                    for (int k = 0; k < this->p; k++)
                        if (c.w[k])
                            used |= Mask(1) << k;
                    assert(w + a + b >= S.low);
                    out.push_back({c,
                                   {B.a, X, a, scope(X)},
                                   {B.b, Y, b, scope(Y)},
                                   w + a + b - S.low,
                                   coefficients(c.w),
                                   used});
                }
            }
        }
        sort(out.begin(), out.end(), [](auto &a, auto &b) { return a.loss < b.loss; });
        return out;
    }

    vector<Choice> candidates(State T, I limit, int depth) {
        vector<Choice> out;
        int l = tr[T.u].a, r = tr[T.u].b;
        auto &pool = subsets(T.s, tr[l].n);
        raw_choices[depth] += pool.size();
        I joint = limit + T.low;
        for (Mask X : pool) {
            Mask Y = T.s ^ X;
            int p = proj(X), q = proj(Y);
            auto c = compute(X, Y);
            I need = joint - c.fee;
            I a = lower(p, l), b = lower(q, r);
            if (a + b > need)
                continue;
            a = cost(p, l, need - b);
            if (a + b > need)
                continue;
            b = cost(q, r, need - a);
            if (a + b > need)
                continue;
            I loss = c.fee + a + b - T.low;
            assert(loss >= 0 && loss <= limit);
            Mask used = 0;
            for (int i = 0; i < this->p; i++)
                if (c.w[i])
                    used |= Mask(1) << i;
            out.push_back(
                {c, {l, X, a, scope(X)}, {r, Y, b, scope(Y)}, loss, coefficients(c.w), used});
        }
        sort(out.begin(), out.end(), [](auto &x, auto &y) { return x.loss < y.loss; });
        return out;
    }
    const vector<Choice> &get(State v, I limit, int depth) {
        auto &x = cache[key(v.s, v.u)];
        // No descendant is the same pair because its leaf count decreases.
        if (x.limit < limit) {
            x.v = depth == 0 ? roots(v, limit) : candidates(v, limit, depth);
            x.limit = limit;
        }
        return x.v;
    }
};
struct Assignment {
    int u;
    Mask X, Y;
};
// slack is the unused part of the directional budget, in units of 2^-24.
// z is the integer cost already made independent (including split marks).
// parity counts odd-by-odd splits still to come.
struct Search {
    forced::Test pivots;
    TreeData &T;
    int u;
    vector<State> unresolved;
    Assignment chosen[26];
    vector<Row> G[26];
    int g;
    Search(TreeData &T, int u, int cut) : pivots(T.root, u), T(T), u(u), g(cut) {}
    // Enumerate the signed prefix vectors, fixing a global sign.
    bool extend(int level, const Row &w, int bound, bool first) {
        auto &from = G[level];
        auto &to = G[level + 1];
        to.resize(first ? 1 : from.size() * 2);
        int m = 0;
        for (auto &a : from) {
            for (int b = 1; b >= -1; b -= 2) {
                auto &v = to[m++];
                int norm = 0;
                for (int i = 0; i < 32; i++) {
                    v[i] = a[i] + b * w[i];
                    norm += abs(v[i]);
                }
                nvec++;
                if (norm > bound)
                    return false;
                if (first)
                    break;
            }
        }
        return true;
    }
    Moment m;
    bool dfs(int level, I slack, int z, int parity, Mask used = 0, I fee = 0) {
        nodes[level]++;
        if (unresolved.empty()) {
            cout << "hit " << T.root << " " << u << " level " << level << " paid " << z
                 << " parity " << parity << endl;
            for (int i = 0; i < level; i++)
                cout << chosen[i].u << " " << chosen[i].X << " " << chosen[i].Y << endl;
            return true;
        }
        int i = 0;
        for (int j = 1; j < unresolved.size(); j++)
            if (tr[unresolved[j].u].n > tr[unresolved[i].u].n)
                i = j;
        swap(unresolved[i], unresolved.back());
        auto current = unresolved.back();
        unresolved.pop_back();
        int count = unresolved.size();
        auto &opts = T.get(current, slack, level);
        for (auto &v : opts) {
            if (v.loss > slack)
                break;
            attempts[level]++;
            int nz = z + v.column.z;
            int np = parity - tr[current.u].n / 2 + tr[v.a.u].n / 2 + tr[v.b.u].n / 2;

            chosen[level] = {current.u, v.a.s, v.b.s};
            if (tr[v.a.u].n > 2)
                unresolved.push_back(v.a);
            if (tr[v.b.u].n > 2)
                unresolved.push_back(v.b);
            m.change(v.cf, 1);
            if (m.valid(T.p, unresolved, slack - v.loss)) {
                if (level == 0 &&
                    (coupled(v) + v.a.low + v.b.low > g * unit || !pivots.valid(v.a.s))) {
                    m.change(v.cf, -1);
                    unresolved.resize(count);
                    continue;
                }
                extensions[level]++;
                if (extend(level, v.column.w, g - nz - np, !used)) {
                    good[level]++;
                    Mask seen = used | v.rows, future = 0;
                    for (auto &e : unresolved)
                        future |= e.scope;
                    I price = fee + v.column.fee - v.column.z * unit;
                    // Entire prefix and future now use disjoint noncherry rows.
                    if (!unresolved.empty() && seen && !(seen & future)) {
                        int best = 0;
                        for (auto &x : G[level + 1]) {
                            int w = 0;
                            for (int i = 0; i < 32; i++)
                                w += abs(x[i]);
                            best = max(best, w);
                        }
                        I delta = best * unit - price;
                        assert(delta >= 0);
                        if (v.loss + delta <= slack) {
                            Moment save = m;
                            m = Moment();
                            G[level + 1].assign(1, Row{});
                            if (dfs(level + 1, slack - v.loss - delta, nz + best, np))
                                return true;
                            m = save;
                        }
                    } else if (dfs(level + 1, slack - v.loss, nz, np, seen, price))
                        return true;
                }
            }
            m.change(v.cf, -1);
            unresolved.resize(count);
        }
        unresolved.push_back(current);
        swap(unresolved[i], unresolved.back());
        return false;
    }
    bool run() {
        auto t = mark(T.root);
        I d = cost(t, u, g * unit);
        assert(d <= g * unit);
        unresolved = {{u, all(N), d}};
        G[0].push_back(Row{});
        return dfs(0, g * unit - d, 0, N / 2);
    }
};
} // namespace solve

// ===== VI. Run one complete bound in a fresh process =====

int main(int argc, char **argv) {
    using namespace solve;
    if (argc != 3) {
        cerr << "Use the leaf count and score cutoff as arguments." << endl;
        return 2;
    }
    int n = stoi(argv[1]), cut = stoi(argv[2]);
    if (n < 3 || n > 25 || cut < 0 || cut > 46 || ((n * (n - 1) / 2 - cut) & 1))
        return 2;
    start(n, cut);
    vector<Pair> pairs;
    reciprocal::find_roots(n, cut, [&](int a, int b) { pairs.emplace_back(a, b); });
    // Two possible intersection sizes might have given the same pair.
    sort(pairs.begin(), pairs.end());
    pairs.erase(unique(pairs.begin(), pairs.end()), pairs.end());
    size_t roots = pairs.size();
    cout << "distinct roots " << roots << endl;
    // Discard only the intermediate tables no longer used by later phases.
    exactCache.clear();
    bi::qp.clear();
    bi::rl.clear();
    for (auto &c : cats)
        vector<Pair>().swap(c.prod);
    slim::pay.clear();
    slim::memo.clear();
    slim::ids.clear();
    pools.clear();
    bundles.clear();
    relaxed.clear();
    tab.clear();
    freeCache.clear();
    propagate();
    auto pass = sweep(pairs, cut, true);
    size_t one = pass.size();
    pairs.clear();
    pairs.shrink_to_fit();
    recycle(true);
    auto keep = sweep(pass, cut, true);
    pass.clear();
    pass.shrink_to_fit();
    recycle(true);
    for (auto &[a, b] : keep)
        if (tr[a].h < tr[b].h)
            swap(a, b);
    sort(keep.begin(), keep.end());
    assert(adjacent_find(keep.begin(), keep.end()) == keep.end());
    int last = -1;
    size_t index = 0;
    unique_ptr<TreeData> data;
    for (auto [a, b] : keep) {
        if (a != last) {
            data.reset();
            data = make_unique<TreeData>(a);
            last = a;
        }
        recycle();
        if (bi::qp.size() > 700000)
            bi::qp.clear();
        Search search(*data, b, cut);
        if (search.run()) {
            cout << "Possible exception " << describe(a) << " " << describe(b) << endl;
            return 1;
        }
        if (++index % 500 == 0)
            cout << "assignments " << index << "/" << keep.size() << " CPU "
                 << double(clock()) / CLOCKS_PER_SEC << endl;
    }
    report();
    counts(cout);
    cout << "n=" << n << " cutoff=" << cut << " roots=" << roots << " first=" << one
         << " both=" << keep.size() << " completed=" << index
         << " exceptions=0 upper=" << (n * (n - 1) / 2 - cut - 2) / 2 << endl;
}
```

### examples.py

```python
"""Direct crossing count from unordered label pairs. Equal labels match.

The tree data below are credited to Darby Bailey (#256, 21, 24) and
pankajarm (#320, 22) in
https://github.com/lefttosolve-bio/left-to-solve-biology.
This verifier is a new implementation. Run with Python 3.10+ and assertions.
"""


def splits(t, n):
    out = []

    def visit(node):
        if isinstance(node, int):
            return [node]
        a, b = node
        a, b = visit(a), visit(b)
        out.append((a, b))
        return a + b

    assert sorted(visit(t)) == list(range(n))
    assert len(out) == n - 1
    return out


def order(tree, bits):
    def visit(t):
        if isinstance(t, int):
            return [t]
        a, b = map(visit, t)
        return b + a if next(bits) else a + b

    return visit(tree)


def check(n, left, right):
    ls = splits(left, n)
    rs = splits(right, n)
    side = {}
    counts = []
    for j, (a, b) in enumerate(rs):
        counts.append(len(a) * len(b))
        for x in a:
            for y in b:
                side[x, y] = (j, 0)
                side[y, x] = (j, 1)
    assert len(side) == n * (n - 1)

    # c[j] counts actual crossings charged to node j when R is unchanged.
    c = [0] * len(rs)
    moves = []
    for i, (a, b) in enumerate(ls):
        diff = [0] * len(rs)
        for x in a:
            for y in b:
                j, inverted = side[x, y]
                c[j] += inverted
                diff[j] += 1 - 2 * inverted
        moves.append(([(j, z) for j, z in enumerate(diff) if z], i))
    moves.sort(key=lambda pair: len(pair[0]))
    now = sum(min(v, t - v) for v, t in zip(c, counts))
    ties = sum(2 * v == t for v, t in zip(c, counts))
    signs = [1] * len(moves)
    best = n * n
    # Reverse both total orders to fix the final left bit to zero.
    for idx in range(1 << (n - 2)):
        if idx:
            q = (idx & -idx).bit_length() - 1
            changes = moves[q][0]
            s = signs[q]
            signs[q] = -s
            for j, z in changes:
                v = c[j]
                t = counts[j]
                w = v + s * z
                c[j] = w
                assert 0 <= w <= t
                now += min(w, t - w) - min(v, t - v)
                ties += (2 * w == t) - (2 * v == t)
        if now < best:
            best = now
            minimizers = 0
            lbits = [False] * len(ls)
            for q, (_, i) in enumerate(moves):
                lbits[i] = signs[q] == -1
            rbits = [2 * v > t for v, t in zip(c, counts)]
        if now == best:
            minimizers += 1 << (ties + 1)

    # Check a minimizing pair by plain inversions on the two lists.
    a = order(left, iter(lbits))
    b = order(right, iter(rbits))
    inv = sum(b.index(x) > b.index(y) for i, x in enumerate(a) for y in a[i + 1 :])
    assert inv == best
    return best, minimizers, a, b


if __name__ == "__main__":
    assert __debug__
    data = {
        "21": [
            [
                [[[0, 3], 5], [[[1, 2], 6], 4]],
                [[[[[7, 13], 9], 12], [[8, 11], 10]], [[[[14, 18], 17], 20], [[15, 19], 16]]],
            ],
            [
                [[[0, 14], 7], [[1, 8], 15]],
                [
                    [[[2, 16], 9], [[3, 17], 10]],
                    [[[4, 11], 18], [[[5, 19], 12], [[6, 13], 20]]],
                ],
            ],
        ],
        "22": [
            [
                [[17, [19, [15, 4]]], [[18, [16, [9, 20]]], [10, [3, 12]]]],
                [[5, [[21, 2], 13]], [[14, [11, [6, 0]]], [8, [7, 1]]]],
            ],
            [
                [
                    [[[9, 21], [15, 6]], [[[3, 5], [17, 14]], [18, 8]]],
                    [[[19, 13], [16, 7]], [10, 11]],
                ],
                [[[4, 1], [12, 2]], [20, 0]],
            ],
        ],
        "24": [
            [
                [[[0, 7], [2, 5]], [[1, 6], [3, 4]]],
                [
                    [[[8, 15], [11, 12]], [[9, 13], [10, 14]]],
                    [[[16, 21], [19, 22]], [[17, 20], [18, 23]]],
                ],
            ],
            [
                [[[[0, 8], 16], [[1, 17], 9]], [[[2, 10], 18], [[3, 19], 11]]],
                [[[[4, 20], 12], [[5, 13], 21]], [[[6, 14], 22], [[7, 23], 15]]],
            ],
        ],
    }
    for n, answer in [(21, 85), (22, 95), (24, 118)]:
        result = check(n, *data[str(n)])
        assert result[0] == answer
        print(n, *result, flush=True)
```

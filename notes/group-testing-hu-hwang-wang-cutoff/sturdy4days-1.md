# Individual testing is optimal for $22N\le63D$ under the stated inputs

Exactly $D$ of $N$ labels are marked. A query asks whether its subset contains any mark. Write $M(D,N)$ for the least worst-case height of a deterministic adaptive decision tree identifying the marked subset.

**Conditional result.** For all integers $1\le D<N$,

$$
 22N\le63D\quad\Longrightarrow\quad M(D,N)=N-1 .
$$

The proof first establishes the inclusive $7N\le20D$ range. It then checks the fifteen additional strict cases below $D=81$ and all three additional equality cases there, including $M(22,63)=62$.

The first range includes the boundary cases $M(14,40)=39$, $M(21,60)=59$ and $M(28,80)=79$, as well as $M(22,62)=61$. A general criterion below also gives eleven further inclusive ratios for larger $D$. At $N=3D$, NickPlaysCrypto’s [PR #933](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/933) already gives $M(9,27)\le25$. See also Darby Bailey’s #13107 on matching bounds. The present note addresses a smaller ratio. It supplies no Lean proof or claim of priority.

## Inputs and method

This is a mathematical extension for independent review. Its inputs are Darby Bailey’s [#13160](https://github.com/darbybailey/left-to-solve-biology/blob/caa65c535856412710f18577b0e56eea0a6e3eda/notes/group-testing-hu-hwang-wang-cutoff/darbybailey-4.md) and [#13972](https://github.com/darbybailey/left-to-solve-biology/blob/4361cd67ae4ada98f058bfaa3c36aaba7d56e466/notes/group-testing-hu-hwang-wang-cutoff/darbybailey-5.md), including the isolated-pair and interlacing facts from [Peiwei Wu and Qian Peng, v2.0.0](https://doi.org/10.5281/zenodo.25121706) cited there. Mettavector’s board note #14499 reduced the $D=22$ question to five constrained families, with further work in #14503, #14558 and #14568. That reduction suggested using the upper responses of #13160 together with the rank inequality of #13972. The argument below starts earlier, just after imposing and contracting one pair. It requires no enumeration of the five families.

For background on pair restrictions see [SpicyTrading, PR #277](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/277), [TheBeems, PR #365](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/365) and the two cited supplements. The small values for $(6,17),(6,19),(7,20)$ already occur in PR #277. E-Allie’s review #8493 confirms its finite table while pointing out a C++ indexing issue. Mettavector’s #13744 also gives the small anchors $(5,16)$ and $(6,19)$. The finite search here re-establishes the needed small lower bounds separately and uses no C++ table from PR #277.

I track a second integer inequality until the height budget is two below the current number of labels. At that stop the rank bound gives a smaller unrestricted instance with at least as favorable a numerical test. At a mode stop I count the savings on the way there, combining them with a variance estimate for overlapping clauses and two conditional excess probabilities in the joint projection. A finite query search covers the remaining small cases.

The five listings at the end reproduce the additional calculations without external data. These are computations for a mathematical argument under the stated analytical and finite inputs.

## Numerical criterion

Write $G=N-D$ and set

$$
 p=391/2000,\qquad r=1-p,\qquad T(D,G)=\frac{(2p)^D(2r)^G}{16p}.
$$

Put $K=12\cdot.181$, $J(x)=K(x-1)+1$ and $q_4=(1-p/2)^4/2$. Define the nonincreasing function

$$
 q(N)=
 \begin{cases}
 .09912 & N\le60,\\
 .0671 & 61\le N\le80,\\
 .0456 & 81\le N\le104,\\
 .038 & 105\le N\le145,\\
 q_4/\sqrt{J(N)} & N\ge146 .
 \end{cases}
$$

**Proposition.** For $D,G\ge1$ with $2D-G\ge3$ and $T(D,G)<q(N)$, one has $M(D,N)=N-1$.

### Initial restriction

Induct on $N$. The case $G=1$ takes $N-1$ tests, because only singleton queries can locate the unique unmarked label. Suppose $G\ge2$ and a pruned tree has height at most $N-2$. A singleton first query can miss. The resulting unrestricted problem $(D,G-1)$ still satisfies the hypotheses since $2r>1$ and $q$ is nonincreasing. It requires $N-2$ further tests by induction, a contradiction.

For any larger query impose a positive pair inside it and contract that isolated pair as in #13160 §1. The query and contraction each cost one. The remaining family is unrestricted with

$$
 (d,g,n,h)=(D-1,G,N-1,N-4)
$$

where $d$ is the mark count, $g$ the unmarked count, $n=d+g$ and $h$ the available height. In subsequent states let $H$ be the multiset of positive clauses of sizes two or three, $e=|H|$ and $S=n-h$. The initial $S$ is three. Keep multiplicity even when clauses become redundant.

### Two simultaneous inequalities

Take the notation of #13160 §§1,4. Let $j$ be the least mode of the count of marks under independent Bernoulli $p$ labels conditioned on meeting all the clauses. Put

$$
 a=-\log_2 p,\quad b_0=-\log_2 r,\quad U=a-1,\quad
 \alpha=a-2,\quad k=(1-b_0)/U.
$$

Use the pair and triple charge $R$ of #13160 §4. At the initial empty family the least binomial mode is $j=\lceil Np\rceil-1\le Np<D-1$ since $N\le3D-3$.

Stop before a query or contraction if $S=2$, $g\le2$ or $d=j$. Otherwise contract a pending isolated pair if present. If none is present, take a splitting query of an optimal pruned tree and use **only the upper-interval responses** in #13160 §4. Finish a two-negative response before checking the next stop. Decrement $h$ by one per completed response or contraction.

The scope of the §4 estimates matters here. The choice between intervals in §6 of #13160 serves its three-price minimum. The bounds on the upper responses at prices $1$ and $U$ and their feasibility in §4 hold separately for $d>j$, $g\ge3$, degree at most two and no pending pair before a query. Its local proof preserves $d\ge j$, $g\ge1$ and maximum degree two. In particular, two negatives preserve $d$ and neither raises $j$. A deleted mark cannot raise the mode after its satisfied clauses are removed, and a new clause raises the mode by at most one. Upward closure gives a nonempty exact layer. Every response restricts to a subfamily forcing the answer. There are at most four pending isolated pairs. For $d>j$ and $g\ge1$, extending a mode-sized hitting set gives distinct candidates, so a nonterminal state has positive height. The decreasing budget forces a stop.

Track

$$
 A=2(d+S-e)-g,\qquad F=ad+b_0g-e-\alpha R-h .
$$

Both are nondecreasing. Indeed, with $x,y$ the numbers of removed marks and unmarked labels and $z=e'-e$, the price-one bound reads

$$
 2x+(1-k)y+z\le1.
$$

Here $y\in\{0,1,2\}$, $0<1-k<1/2$ and $2x+z$ is integral. For $y>0$ the integer is at most zero. Thus $2x+y/2+z\le1$, exactly $A'\ge A$. The price-$U$ bound gives $F'-F=1-[ax+b_0y+z+\alpha(R'-R)]\ge0$. Contraction costs one at both prices. Each step removes at most two labels, so $S'=S+1-x-y\ge S-1$. In particular $S$ cannot skip two on the way down.

For clarity, these are all the step counts in the upper rule.

| Step | $x$ | $y$ | $z$ | $S'-S$ | $A'-A$ |
|---|---:|---:|---:|---:|---:|
| Positive clause added | 0 | 0 | 1 | 1 | 0 |
| Triple replaced by positive pair | 0 | 0 | 0 | 1 | 2 |
| Degree-two mark fixed | 1 | 0 | −2 | 0 | 2 |
| Isolated pair contracted | 1 | 0 | −1 | 0 | 0 |
| Single negative, possibly shrinking a triple | 0 | 1 | 0 | 0 | 1 |
| Pair endpoint negative with mate marked | 1 | 1 | −2 | −1 | 1 |
| Two negatives | 0 | 2 | 0 | −1 | 0 |

Denote the starting value of $F$ by $F_0$. Initially $A=2D+4-G$ and $2^{-F_0}=2^{N-4}p^{D-1}r^G=T(D,G)$.

### Stop at S = 2

Write $w=d-e$. The integer inequality gives $2w-g\ge2D-G\ge3$. Since $g\le G$, $2p<1$ and $8pr^2>1$,

$$
 \frac{T(w,g)}{T(D,G)}
 =(2p)^{w-D}(2r)^{g-G}
 \le (8pr^2)^{-(G-g)/2}\le1.
$$

Thus $T(w,g)<q(N)\le q(w+g)$ and $w+g\le n\le N-1$. The induction hypothesis gives $M(w,w+g)=w+g-1$. The rank bound of #13972 for $e\le d$ now gives

$$
 V(d,n,H)\ge e+M(w,w+g)=n-1>h.
$$

Here $V$ denotes optimal height on the constrained family. The bound applies with arbitrary overlaps. One can choose a pair in each positive clause, require at most one unmarked label per connected component of the resulting multigraph, and apply the block restriction and rank argument of #13972.

### Stop at one or two unmarked labels

As at the preceding stop write $w=d-e$. For $S\ge4$, #13160 §6 gives height at least $n-3>h$. At $S=3$, $2w-g\ge2D-G-2\ge1$. For $g=1$ all clauses are automatic and height $n-1$ is necessary. For $g=2$ we have $w\ge2$ and $M(w,w+2)=w+1$. Indeed a singleton miss leaves one unknown unmarked label, while any larger first query allows imposing and contracting a positive pair. Induction on $w$ using $M(1,3)=2$ proves the claim. Rank again gives $n-1>h$.

### Mode stop

At $d=j$, let $\pi_*$ be the total mode mass. The counting and projection results of #13160 §§3,5,7 give
$$
 h\ge ad+b_0g-e-\alpha R+\log_2(\pi_* Q)
$$
for an appropriate certified factor $Q$ described below. Equivalently
$$
 \pi_* Q\,\Lambda\le T(D,G),\qquad
 \Lambda=2^{F-F_0}\ge1.
$$
We show $\pi_* Q\,\Lambda\ge q(N)$.

* For $N\le60$ the calculation below with at most 59 labels proves a product above $.09912$. For $61\le N\le80$ its second calculation uses at most 79 labels and gives a product above $.0671$. These calculations include the gain $\Lambda$.
* For $81\le N\le104$, at most 103 labels remain. Use the size-103 calculation in the two uniform losses of #13972. The variance after the auxiliary Bernoulli bit has $4V\le104$. The mode mass exceeds $.076$ and the joint factor is at least $3/5$, since there are at most 34 isolated triples. Only the mode estimate is used here. The bound on the starting number of zeros in the transfer in that note is unnecessary.
* For $105\le N\le145$, use the size-144 product $.038$ in §7 of #13160. There are at most 48 isolated triples and four pending pairs.
* For $N\ge146$, use the proof of (8) and (9) of #13160. The variance lemma below gives $\operatorname{Var}Y\le .181n$ for the original count. Adding continuous uniform noise on $[-1/2,1/2]$ gives the mode bound $\pi_*\ge1/\sqrt{12\operatorname{Var}Y+1}\ge1/\sqrt{J(N)}$ by the density argument in its §3. Formula (5) there gives a factor at least $1/2$ with any number of isolated triples. Charging for at most four pending pairs leaves at least $q_4/\sqrt{J(N)}$.

This gives $q(N)\le\pi_* Q\,\Lambda\le T(D,G)<q(N)$, a contradiction. These cases exhaust the stops and prove the proposition, since individual testing gives the upper bound.

## Numerical consequences

For $2\le D\le75$ test the greatest allowed $N=\min(3D-3,\lfloor20D/7\rfloor)$. This suffices since $T$ increases with $G$ and $q$ is nonincreasing. In the five bands of $q$ the largest $T^2/q^2$ occurs respectively at $(21,60),(28,80),(35,100),(42,120),(56,160)$, all strictly below one. Since $\lfloor20D/7\rfloor\le3D-3$ for $D\ge15$, this proves the desired range for $15\le D\le75$.

For fixed $c$ write $u=\ln(1/(2p))-(c-1)\ln(2r)$. At the tabulated $D_0\ge52$ we check $(3-c)D_0\ge3$, $2uD_0>2$ and
$$
 2\big(uD_0+\ln(16p q_4)\big)>\ln J(cD_0).
$$
The gap increases with $D\ge D_0$, since its derivative multiplied by $D$ is $2uD-KcD/J(cD)>0$. The first term exceeds two and the second is less than two. For $D<N\le cD$ we obtain
$$
 T(D,N-D)\le e^{-uD}/(16p)<q_4/\sqrt{J(cD)}\le q(N).
$$
For the last comparison when $N\le145$, use $.038>q_4/\sqrt{J(52)}$. Test the short integer intervals below $D_0$ at $N=\lfloor cD\rfloor$ using the proposition. For $c=20/7$ this test starts at $D=15$, with $D\le14$ treated separately below. All bounds are sufficient and inclusive.

| $c$ | $D$ from | $D_0$ |
|---:|---:|---:|
| $20/7$ | 1 | 52 |
| 2.90 | 81 | 89 |
| 2.93 | 158 | 163 |
| 2.95 | 321 | 327 |
| 2.96 | 576 | 598 |
| 2.965 | 943 | 970 |
| 2.967 | 1,243 | 1,271 |
| 2.967275 | 1,314 | 1,327 |
| 2.97 | 2,267 | 2,278 |
| 2.972 | 4,465 | 4,478 |
| 2.973 | 8,112 | 8,137 |
| 2.974 | 32,347 | 32,409 |

## Six remaining pairs

For $D\le14$ all pairs in the claimed range with $16N\le45D$ follow from #13160. Its exception $(21,59)$ lies outside this small range. After the proposition, the only remaining pairs are
$$
 (6,17),(7,20),(11,31),(12,34),(13,37),(14,40).
$$
The third is proved in #13972. For the other five respectively it suffices to establish
$$
 M(5,16)\ge14,\quad M(6,19)\ge17,\quad M(11,33)\ge31,\quad
 M(12,36)\ge34,\quad M(13,39)\ge37.
$$
Indeed, at each desired pair $(D,N)$ a singleton miss leaves $M(D,N-1)=N-2$ by #13160. A larger first query allows imposing and contracting a positive pair, costing two before $M(D-1,N-1)\ge N-3$ further tests.

### Exact exclusions

The program `finite207.cpp` proves the five inequalities in order. It uses the rank and private endpoint lemmas of #13972, including its cycle improvement. Here the constraints may have arbitrary overlaps and any positive sizes.

1. The unrestricted lower bounds $L(n,d)$ are updated by increasing $n$. With $x=L(n-1,d)$ and $y=L(n-1,d-1)$ the fixed-zero and first-query arguments give the lower bounds $x$ and $1+\min(\max(x,y),1+y)$. Also use leaf counting, zero at $d=0,n$, and the #13160 cutoff $16n\le45d$ in this size range. The inputs from #13972 are the exact values at $(10,29),(11,31)$ and $M(9,28)\ge26$. Six anchors from the table in #13160 §8 give lower bounds $19,27,30,32,33,35$ at $(6,24),(9,32),(10,36),(11,36),(11,39),(12,39)$ respectively. Each completed exclusion is available to subsequent roots.
2. At a feasible state with height budget $h$, `reject` returning true certifies that a tree of height $h$ is impossible. Inclusion-exclusion counts all $d$-sets hitting the positive pools. A count exceeding $2^h$ suffices. The rank test for $k\le d$ pools of size at least two uses $k+L(n-k,d-k)$. With a cycle in the pool-label incidence graph use $k-1$ in place of $k$ when $k-1\le d$. Such a cycle exists if the next pool meets some existing connected component in two labels. A common label may be fixed marked, and two common labels allow imposing and contracting their positive pair.
3. For a label $x$ occurring in a pool one may fix it marked, removing the pools it meets and reducing $n,d$ by one. If it occurs only once and its pool has size at least two, impose a pair in that pool containing $x$ and use the private endpoint lemma. This gives the same residual problem with a credit of one test. The direct rank bounds invoked on a residual imply its feasibility whenever they are positive. In particular one may hit every pool with a common mark, one mark per pool or at most $k-1$ marks in the cycle case. Recursive calls also check the volume.
4. Otherwise enumerate possible next tests. Equal columns of the incidence matrix are exchangeable. Trying prefixes in each column class in nondecreasing class order covers every choice of multiplicities. On a hit add the tested set as a pool. On a miss remove tested labels everywhere. In either case discard redundant supersets. A nonconstant test must have at least one child excluded at budget $h-1$. Constant tests can be pruned. If the miss is empty or the hit is excluded, the same obstruction applies to every larger test containing this one. An excluded miss alone gives no such pruning. For $q$ tested labels the miss contains at most $\binom{n-q}{d}$ inputs. If this plus $2^{h-1}$ is below the volume, the hit already exceeds capacity. Any $q>n-d$ forces a hit.
5. A cache key contains $n,d,h$, the number of pools, and the full sorted list of incidence columns, including unused labels. To improve reuse the pool rows are first ordered by their sizes and intersections, breaking ties by the existing order. Equality of keys yields a label bijection. All successful recursive dependencies use smaller height. Exhausting the search parameter `left` or reusing an inconclusive result can only prevent certification. No lower bound is inferred from a failed search.

All label masks use at most 40 bits and each incidence column uses at most 15. Each inclusion-exclusion sum has at most $2^{15}$ terms of magnitude at most $2^{40}$, within the signed 64-bit range. The program checks the number of pools and stops on an unexpected search size. Its five rows are as follows.

| $(d,n)$ | Excluded height | Query prefixes | Stored exclusions |
|---|---:|---:|---:|
| $(5,16)$ | 13 | 637 | 25 |
| $(6,19)$ | 16 | 15,220 | 245 |
| $(11,33)$ | 30 | 27,221 | 1,356 |
| $(12,36)$ | 33 | 292,273 | 12,606 |
| $(13,39)$ | 36 | 2,519,708 | 73,833 |

## A variance bound of 0.181 per label

Give $m$ labels independent marks with probability $p=391/2000$, and put $r=1-p$. Condition on hitting every clause of a multiset $H$ of nonempty subsets of size at most three. Each label occurs at most twice, counting multiplicity. Write $Y$ for the number of marks.

**Claim.** $\operatorname{Var}Y\le .181m$. In applying this bound one may remove isolated components and sum their exact variances separately.

### Mean changes under restrictions

Set $\delta=p/(1+r)$. We prove two assertions simultaneously by induction on the number of labels.

1. For any label of conditional mark probability $a$, fixing a mark increases the mean of $Y$ by at most $1-a$. Fixing a miss when possible decreases it by at most $a$.
2. At a label occurring at most once, fixing a miss when possible decreases the mean by at least $\delta$.

Counts include the fixed marks. Upon fixing labels, satisfied clauses disappear and unmarked labels are deleted from the others. At each feasible restriction the remaining law is of the same form, and every remaining label has mark probability at least $p$ since a change from unmarked to marked can only help to hit the clauses.

The empty case is immediate. For assertion 1 at $x$, if $a=1$ there is nothing to prove. Otherwise consider the other labels with all clauses through $x$ removed. This is their law given $x$ marked. To obtain their law given $x$ unmarked impose each removed clause without $x$, one at a time. Just before each addition every label of the clause being added has degree at most one. Failure of that clause, when feasible, fixes these labels unmarked in succession, decreasing the mean by assertion 2 in smaller models. Success therefore cannot decrease the mean. Counting the mark at $x$, the difference of the conditional means given marked and unmarked is at most one. Multiplying this difference by $1-a$ or $a$ gives the two bounds of assertion 1.

For assertion 2, a free label loses $p$, and a singleton clause prevents a miss. Otherwise remove $x$ and its sole clause. In the smaller model let $q$ be the success probability of the remainder of that clause and $\Delta$ the mean increase when it is imposed. Then $a=p/(p+rq)$ and the mean loss upon fixing $x$ unmarked is $a(1-\Delta)$. If $q=1$ this is $p$.

With one remaining label, assertion 1 gives $\Delta\le1-q$, hence the loss is at least $pq/(p+rq)\ge p/(1+r)$ since $q\ge p$.

With two remaining labels and $q<1$, write $b$ for the first label's mark probability and $c$ for the second's given a first miss. Set $u=\sqrt{1-q}=\sqrt{(1-b)(1-c)}\le r$. On failure, the mean drops by at most $b+c$ by applying assertion 1 twice in smaller models. Hence
$$
 \Delta\le\frac{1-q}{q}(b+c)
 \le\frac{2u^2}{1+u},
$$
where $b+c\le2(1-u)$ by the arithmetic-geometric mean inequality. Also
$$
 1-\frac{2u^2}{1+u}\ge\frac{1-r u^2}{1+r}=\frac{p+rq}{1+r}.
$$
Indeed, after clearing denominators the comparison reads
$$
 (r-u^2)(1+u)\ge (1+r)u^2(1-u).
$$
The left side is at least $r(1-u)(1+u)$ since $u\le r$, and $r(1+u)\ge(1+r)u^2$ by the same inequality. Therefore $a(1-\Delta)\ge\delta$. This proves both assertions.

### Bounding each covariance

Resolve singleton clauses by fixing their labels marked and removing all clauses they meet. The variance is unchanged and the number of labels can only fall. All clauses now have size two or three. For each remaining label $x$, let $I_x$ be its indicator of a mark, $h_x=\operatorname{Cov}(I_x,Y)$ and $a=\Pr(I_x=1)$.

In the comparison for assertion 1 write $q_1,q_2$ for the successive success probabilities on the other labels, padding missing clauses with probability one. If $x$ belongs to exactly one pair, put its shrunk clause first. Both success probabilities are positive. Write
$$
 a=\frac p{p+r q_1q_2},\qquad y=\frac1{\sqrt{q_1q_2}}=\sqrt{\frac{ra}{p(1-a)}} .
$$
Imposing a shrunk clause of size $k_i$ increases the mean by at least $k_i\delta(1/q_i-1)$, since failure, if feasible, costs at least $k_i\delta$ by $k_i$ successive applications of assertion 2. At a missing clause we may use any $k_i$ as $q_i=1$. Thus
$$
 h_x=a(1-a)(\mathbb E[Y\mid I_x=1]-\mathbb E[Y\mid I_x=0])
 \le a(1-a)\left[1-\delta\sum_{i=1}^2 k_i(1/q_i-1)\right].
$$
Consequently $h_x\le a(1-a)(1+I\delta-J\delta y)$ with any applicable row below.

| Condition | $I$ | $J$ | Reason |
|---|---:|---:|---|
| No incident pair | 4 | 4 | Both $k_i$ can be taken as two |
| Any label | 2 | 2 | Both $k_i\ge1$ suffice |
| Exactly one incident pair | 3 | $14/5$ | $1/q_1+2/q_2\ge2\sqrt2\,y\ge(14/5)y$ |

In the first two rows use $1/q_1+1/q_2\ge 2y$. Repeating a pair counts twice. In particular, a label in one pair and no further clause qualifies for the last row using $q_2=1$.

### Three linear estimates

For the rows in that order we claim
$$
 h_x<.181,\qquad h_x+.32a<.358,\qquad h_x+.16ra<.25 .
$$
To verify $h_x+Ba<C$, substitute $a=py^2/(r+py^2)$. It suffices that
$$
 C(r/y+py)^2-Bp(r+py^2)-pr(1+I\delta-J\delta y)>0 .
$$
Use $1/y^2\ge 3/t^2-2y/t^3$, the tangent bound at $t>0$. The resulting lower bound is $A y^2+L y+D$ with
$$
 A=(C-B)p^2,\quad
 L=Jpr\delta-2Cr^2/t^3,\quad
 D=(2C-B-1-I\delta)pr+3Cr^2/t^2.
$$
Each $A>0$ and each $D-L^2/(4A)>2\cdot10^{-4}$. The last column is the floor of the minimum multiplied by $10^9$.

| $I$ | $J$ | $C$ | $B$ | $t$ | Scaled minimum |
|---:|---:|---:|---:|---:|---:|
| 4 | 4 | .181 | 0 | $139/100$ | 234571 |
| 2 | 2 | .358 | .32 | $9/4$ | 723030 |
| 3 | $14/5$ | .25 | $.16r$ | $43/25$ | 465692 |

### Allocating the pairs

The labels outside all pairs already satisfy $h_x<.181$. For a label lying on $d_x\in\{1,2\}$ pairs allocate $h_x/d_x$ to each incident pair.

For endpoints $x,z$ of a positive pair write $a,b$ for their mark probabilities. As $z$ is marked whenever $x$ is unmarked, and its conditional mark probability given $x$ marked is at least $p$,
$$
 b\ge1-a+pa=1-ra.
$$
The reverse inequality with the endpoints exchanged also holds, so $a+b\ge2/(1+r)$.

* If $d_x=d_z$, use $h_x+h_z<2\cdot.358-.32(a+b)\le2(.358-.32/(1+r))<2\cdot.181$.
* Otherwise label the endpoints so $d_x=1$, $d_z=2$. The third and second linear estimates give $2h_x+h_z<2\cdot.25+.358-.32(ra+b)\le.538<3\cdot.181$.

Thus every pair receives at most $.181(1/d_x+1/d_z)$. Summing the allocations accounts for exactly one copy of every covered label, including overlaps and repetitions. Adding the uncovered labels proves the claim since $\operatorname{Var}Y=\sum_x h_x$.

For $t$ isolated triples, $b$ isolated pairs and $V$ the variance after adding the independent rounding bit in #13160 §7 one may therefore take
$$
 V\le\tfrac14+.181(n-3t-2b)+t v_t+b v_b.
$$
Here $n$ is the current number of labels. An isolated block of size $k$ has variance $(kpr+(kp)^2)/(1-r^k)-(kp/(1-r^k))^2$ since its binomial count is conditioned to be positive. At $k=3,2$ this gives $v_t<.205$, $v_b<.097$ respectively.

## Mode estimates for $N\le80$

Let $b$ be the number of pending isolated pairs and $t$ the number of isolated triples. Let $m$ be an upper bound on the number of labels immediately after the initial contraction, so $m=59$ or $79$ suffices in the two bands. For the current number $n$ of labels we have $3t+2b\le n\le m$ and $0\le b\le4$.

### Savings before reaching the mode

A step of price-$U$ cost $c$ multiplies $\Lambda$ by $2^{1-c}\ge1$. The following extra bounds use exactly the upper-interval responses of #13160 §4. The notation $b_0=-\log_2 r$ keeps the numerical price separate from the pair count $b$.

* A triple replaced by a positive pair, a single negative without fixing a mark, or a pair endpoint negative with its mate marked has cost at most $b_0+1.5\alpha$. Any such step alone gives $\Lambda\ge1.10$.
* For a degree-two mark deletion the charge change satisfies $\Delta R\le1.75$ and the cost is $\alpha(1+\Delta R)\le2.75\alpha$. This includes the mixed cut bound $1.5+.32-2(.035)$. It gives a factor at least $1.017$.
* Two negatives have $\Delta R\le1.035$ and cost at most $2b_0+1.035\alpha$, giving a factor at least $1.0035$.
* If $b\ge3$, the final query before any intervening contractions must be a degree-two deletion with $\Delta R\le1.70$ by #13160 §7. Its cost is at most $2.70\alpha$, giving a factor at least $1.029$ for this step.

In the absence of a step of the first type, let $u$ count degree-two deletions, $v$ count two-negative answers, and $\epsilon=\mathbf{1}_{b\ge3}$. The other actions are positive additions with $\Delta R\le0$ or contractions reducing $R$ by one. Each pending isolated pair contributes one to $R$, and we started at zero. Hence
$$
 u\ge\epsilon,\qquad b\le R\le1.75u+1.035v-.05\epsilon,\qquad n\le m-u-2v,
$$
$$
 \Lambda\ge1.017^{u-\epsilon}1.0035^v1.029^\epsilon .
$$
For each $b$ the following table covers the possibilities by pairs $(s,f)$ meaning $n\le m-s$ and $\Lambda\ge f$. In every row with $b>0$ also use $(0,1.10)$ for the first type of step above.

| $b$ | $(s,f)$ |
|---:|---|
| 0 | $(0,1)$ |
| 1 | $(1,1.016),(2,1.003)$ |
| 2 | $(2,1.033),(3,1.020),(4,1.007)$ |
| 3 | $(2,1.046),(5,1.036)$ |
| 4 | $(3,1.064),(4,1.049),(7,1.039)$ |

The script checks this implication for $u,v\le4$. Truncating either count to four preserves the necessary inequalities involving $b$ and $\epsilon$, and can only weaken the asserted savings. The factor comparisons use $2^{1-yb_0-x\alpha}=2r^y(4p)^x$ raised to the denominator of $x$.

### A sharper lower bound on the mode mass

Use the factorization in #13160 §7 after separating the isolated blocks. Each independent factor has support in $\{0,1,2\}$ up to an additive shift, with probabilities $a_0,a_1,a_2$ satisfying $a_1^2\ge a_0a_2$. Add an independent Bernoulli bit making the mean integral. This cannot increase the maximum atom. Use the bound on the augmented variance $V$ above. For $V\le7/2$ the density estimate of #13160 §3 gives $\pi_*\ge1/\sqrt{12V+1}>19/125$.

For a factor of variance $v$ write $\psi(x)$ for its centered characteristic function, $s=\sin^2(x/2)$ and $c=a_0a_2$. Use
$$
 |\psi(x)|^2=1-4vs+16cs^2,\qquad
 v=a_1(1-a_1)+4c\le\min(1-a_1,2/3).
$$
For $s<3/4$ we claim
$$
 |\psi(x)|^2\ge(1-4s/3)^{3v}.
$$

* When $v\le1/2$, use $4c\ge\max(0,v-1/4)$. The resulting piecewise-linear lower bound on the square modulus joins the values $1,1-s,(1-s)^2$ at $v=0,1/4,1/2$. Convexity gives a lower bound $(1-s)^{4v}$, sufficient by $(1-s)^{4/3}\ge1-4s/3$.
* When $v\ge1/2$, we have $a_1\le1-v\le1/2$, so $a_1(1-a_1)\le v(1-v)$ and $4c\ge v^2$. Thus $|\psi|^2\ge(1-2vs)^2$. Concavity gives $(1-4s/3)^{3v/2}\le1-2vs$.

For the full centered product $\Phi$ and $V\le W$, the modulus is therefore at least $(1-4s/3)^{3W/2}$ where $s<3/4$. As in #13160 §7, for $x<\sqrt3$ the sum of absolute arguments is at most
$$
 z(x)=23Wx^3/[120(1-x^2/3)].
$$
This follows directly from the real-part lower bound $1-vx^2/2$ and absolute imaginary-part upper bound $23vx^3/120$. For $z\le1.57$, multiply the modulus lower bound by the degree-ten Taylor lower bound on $\cos z$.

For the remaining integral put $z_0=4s(v-4cs)$ for one factor, so $|\psi|^2=1-z_0$. Here $v\ge6c$, since $a_1(1-a_1)\ge2a_1\sqrt c\ge2c$. For $0\le z_0<1$,
$$
 \ln|\psi|\le-z_0/2-z_0^2/4
 \le-2vs(1-2s/3)-2s^2\big(2v/3-4c+2(v-4c)^2\big).
$$
The zero modulus case is immediate. The parenthesis is nonnegative and exceeds $.135$ for an isolated triple and $.083$ for an isolated pair, using the conditional probabilities proportional to $(3r^2,3pr,p^2)$ on a triple and a Bernoulli excess of mean $p/(2-p)$ on a pair. Thus
$$
 |\Phi(x)|\le\exp\{-2V s(1-2s/3)-2L s^2\},
 \qquad L=\lfloor1.35t+.83b\rfloor/10 .
$$

When $z>1.57$ and $x<\sqrt3$, the real part is bounded below by minus this modulus upper bound times $\min(1,z-1.57)$. This uses $\pi/2>1.57$ and the unit Lipschitz bound on cosine. For $x\ge\sqrt3$ use the entire modulus upper bound.

The probability of the integer mean is $\pi^{-1}\int_0^\pi\Re\Phi(x)\,dx$. The replay takes variance cells $(B-1)/24\le V\le W=B/24$ with $85\le B\le350$, sufficient since $V\le1/4+.181\cdot79$. It uses mesh $1/H$, $H=1536$. For each interval ending at $i/H$ use the phase bound there, and in a positive interval use the degree-six upper bound on $s=(1-\cos x)/2$ there. In a negative interval use the degree-twelve lower bound $s_0$ at the left endpoint. On the interval inside $[0,\pi]$, $s$ is increasing and $s(1-2s/3)\ge\min(s_0(1-2s_0/3),1/3)$ by concavity. The final mesh intervals through $22/7$ only subtract extra. Multiply the positive integral lower bound by $7/22$.

All fixed-point bounds use scale $2^{43}$. Four downward-rounded square roots give a lower bound on the sixteenth root of the central base. Taking the $B$th power gives exponent $B/16=3W/2$. The tail uses $e^{-y}\le(1+y/2^{20})^{-2^{20}}$ with the exponent magnitude rounded down and the reciprocal and squares rounded up. All products are rounded in the direction of the bound. For each $(t,b,s,f)$ with $3t+2b\le m-s$, use $n\le m-s$ in the variance bound and take the smallest eligible estimate, including $19/125$.

### Conditional excess probabilities

Return to the original conditioned count, without the rounding bit. Use the independent joint excess distribution $P_i$ and weights $B_i$ from the joint projection in #13160 §3. Contract the $b$ pending pairs before applying its weight bound (3). The same ratio identity holds for $t<3$ by the coefficient formula, including $A_0=1$. Put
$$
 r_i=B_i/P_i,\qquad \lambda_i=P_{i+1}/P_i,\qquad
 q_i=P_i F_{j-i}/\pi_*,
$$
where $F$ is the count law on the exterior and $j$ is the total mode less $t+b$. Use zero outside each support. Here $q_i$ is the conditional law of the joint excess given the original total mode. We may use $Q=\max(\sum_i r_i q_i,[2(1-r^3)]^t(1-p/2)^b)$ since the second term follows from ordinary counting. The exterior law is log-concave with contiguous support by #13160 §1.

For reproducibility, $P_i$ uses $t$ independent excess laws proportional to $(3r^2,3pr,p^2)$ and $b$ Bernoulli variables of mean $p/(2-p)$. The $B_i$ sequence for the triples uses (2) of #13160, multiplying each coefficient of rank $i$ by $(p/r)^i/(wG(p/r))^t$ in its notation. Here $G(X)=3+3X+X^2$ and $w=1/[2(1-r^3)]$. Since $1/(wG(p/r))=2pr^2$, this gives the two scaled integer convolutions in the script, taking their coefficientwise minimum and setting the last entry to zero. Convolve with the Bernoulli laws of mean $p$ for the pairs.

Two elementary consequences of the mode are
$$
 \sum_i\lambda_i q_i\le1,\qquad q_i\le P_i/\max_l P_l.
$$
For the first shift the joint rank up by one at the same exterior count. For the second replace just rank $i$ by a maximizing rank at the same exterior count. Neither comparison needs any assumption about the location of the exterior mode.

For $u\ge0$ and any $q$ it follows that
$$
 Q\ge q-\sum_i\big(q+u(1-\lambda_i)-r_i\big)_+ P_i/\max_lP_l.
$$
The replay tries the lines through consecutive ranks with nonnegative $u$ and also tries ordinary counting. Where these fail it uses two conditional probabilities as follows.

Set $x=q_0$, $y=q_1$, $l=\lambda_0$, $m_1=\lambda_1$. This calculation is needed only for supports of size at least three. We have $x+y\le1$, $lx+m_1y\le1$.

For any $z\ge0$ and $C$, apply the same two mode inequalities to the ranks $i\ge2$, retaining the first two terms exactly. This yields
$$
\begin{aligned}
 Q\ge{}& C-z+(r_0-C+zl)x+(r_1-C+zm_1)y\\
       &-\sum_{i\ge2}(C-z\lambda_i-r_i)_+P_i/\max_l P_l.
\end{aligned}
$$
In fact the ranks $i\ge2$ have total mass $1-x-y$ and their $\lambda_i$-weighted mass is at most $1-lx-m_1y$. Try $(z,C)=(0,r_2)$ and the lines through consecutive ranks $i,i+1$ for $i\ge2$ with $\lambda_i>\lambda_{i+1}$, $z=(r_{i+1}-r_i)/(\lambda_i-\lambda_{i+1})>0$ and $C=r_i+z\lambda_i$.

For positive $x,y$, log-concavity and the mode constraints give
$$
 \frac{F_{j+1}}{F_j}\le R=\min\left(\frac{lx}{y},\frac{1-lx-m_1y}{x}\right),
 \qquad
 \frac{F_{j-2}}{F_{j-1}}\le L=\min\left(\frac{y}{lx},\frac{q_2^{\max}}{m_1y}\right),
$$
where $q_2^{\max}=\min(1-x-y,(1-lx-m_1y)/\lambda_2)$, omitting the second term if $\lambda_2=0$. The first right-tail estimate is $F_j/F_{j-1}$. The second follows by retaining the first three terms in the mass at the next total count, which is at most $\pi_*$. The left-tail estimates use the reciprocal of $F_j/F_{j-1}$ and $q_2\le q_2^{\max}$ by the two mass constraints.

When $R,L<1$, sum both geometric tails to obtain
$$
 \pi_*\ge\left(\frac{x}{P_0(1-R)}+\frac{y}{P_1(1-L)}\right)^{-1}.
$$

The replay covers $[0,1]^2$ by rational rectangles. Infeasible rectangles are discarded or clipped by the two linear inequalities. For each affine lower bound on $Q$ take the minimum at the appropriate corner, then take the best of the bounds. Use lower endpoints for denominators of the nonnegative ratio bounds and upper endpoints for their numerators. A vanishing denominator makes that bound unavailable for proving a ratio below one. If exactly one of $x,y$ vanishes the corresponding exterior tail is empty by contiguous support, so the remaining bound suffices. A rectangle allowing $x=y=0$ never uses the geometric test. A rectangle is accepted only if the lower bound on $f\pi_* Q$ exceeds the band target everywhere. Otherwise bisect the longer side. A failure to terminate within the depth limit is an assertion failure.

### Completion

At $m=59$ the replay checks 95 distinct $(t,b)$ profiles and 270 bounds after accounting for the possible savings. Of these bounds, 97 use the two-coordinate argument with 2,052 accepted rectangles and maximum depth 14. At $m=79$ it checks 128 profiles and 369 bounds, all by the first comparisons alone. The respective smallest products rounded down at scale $10^{12}$ are $99\,120\,153\,284$ and $70\,160\,315\,372$. The minima occur at $t=6$ and $t=2$ respectively, with $b=4$ and $(s,f)=(4,1.049)$. Thus the required $.09912$ and $.0671$ hold. This completes the mode estimates and the inclusive $7N\le20D$ argument under the stated inputs.

## The range up to $63/22$

Under the same inputs we have
$$
 1\le D<N,\quad 22N\le63D\quad\Longrightarrow\quad M(D,N)=N-1 .
$$
Use the numerical criterion with the following stronger mode bound in place of $q(N)$. Write $\Delta=12\cdot41\cdot.338$.
$$
 \widehat q(N)=
 \begin{cases}
 .100328 & N\le63,\\
 .068 & 64\le N\le83,\\
 .048 & 84\le N\le104,\\
 .038 & 105\le N\le145,\\
 \min\{.6/\sqrt{J(N)},q_4/\sqrt{J(N)-\Delta}\} & N\ge146.
 \end{cases}
$$
This is nonincreasing and dominates the original $q(N)$. The induction uses only monotonicity and the mode-stop bound $\pi_* Q\Lambda\ge\widehat q(N)$, so it suffices to check the changed bands. In what follows the density bound is for the original count, without the auxiliary rounding bit. With at most $m$ labels, $t$ isolated triples and $b$ isolated pairs, the variance lemma gives
$$
 v(m,t,b)=.181(m-3t-2b)+.205t+.097b,\qquad
 \pi_*\ge1/\sqrt{1+12v(m,t,b)}.
$$

* For $N\ge146$ and $t\le40$, the joint projection of #13160 (8a) gives $Q\ge.6$ with up to four pending pairs. For $t\ge41$, use the previous $Q\ge q_4$. Each isolated triple saves at least $3(.181)-.205=.338$ in the variance, giving the second denominator.
* For the two new middle bands use $m=82,103$ respectively. In both, $t\le34$. If $3t+2b>79$, use $Q\ge.6$ and the displayed density bound. The checker verifies the product directly.
* When $3t+2b\le79$ the existing joint sequences and slope comparisons apply unchanged. Denote the resulting lower bound on $Q$ by $q'$ and use every applicable savings pair $(s,f)$ from the table, so the current label count is at most $m-s$ and $\Lambda\ge f$. For $m=103$ use $\pi_*>.076$ from the cited size-103 calculation in #13972. For $m=82$ use the same Fourier table as before with the variance bound at $82-s$. If the required row exceeds 350, use the density bound with $v(82-s,t,b)$ instead. This happens only for $(t,b,s)=(0,0,0),(0,1,1),(0,1,0),(1,0,0)$. The checker verifies $q'f\pi_*$ exceeds the target in every case. The two-coordinate refinement is unnecessary for these two bands.

### Up to 62 labels

Use $m=62$ for the band $N\le63$. To establish the product $.100328$ we strengthen the two-coordinate test. Keep the definitions $P_i,B_i,r_i,\lambda_i,q_i,F,j$ in the mode calculation above. In particular $P$ is positive on $0,\ldots,K_0$ and zero elsewhere, and $\lambda_{K_0}=0$. Use the full sequence
$$
 y_i=F_{j-i}/\pi_*,\qquad i\in\mathbb Z .
$$
On $0\le i\le K_0$ we have $q_i=P_i y_i$. In general $\sum_{i\in\mathbb Z}y_i=1/\pi_*$. The exterior distribution has contiguous support and is log-concave, so
$$
 y_i y_{a+1}\le y_{i+1}y_a\qquad(i<a)
$$
including at zero entries. In particular, on the retained coordinates, $\lambda_i q_i q_{a+1}\le\lambda_a q_{i+1}q_a$.

Retain $q_0,\ldots,q_{k-1}$ with $2\le k\le K_0$. Write
$$
 W=1-\sum_{i<k}q_i,\qquad M=1-\sum_{i<k}\lambda_iq_i ,
$$
with sums on the joint support. We have $W,M\ge0$ and
$$
 P_0y_{-1}\le M,\qquad q_k\le W,\qquad
 \lambda_k q_k\le M,\qquad
 \sum_{i=1}^{k-1}\frac{q_i}{\lambda_{i-1}}+\frac{W}{\lambda_{k-1}}\le1 .
$$
Indeed the two neighboring total masses divided by the mode are
$\sum_i P_i y_{i-1}\le1$ and $\sum_i P_i y_{i+1}\le1$. For the last inequality use that the positive $\lambda_i$ are nonincreasing by log-concavity of $P$.

For any $z\ge0,C$ we have
$$
 Q\ge C-z+\sum_{i<k}(r_i-C+z\lambda_i)q_i
 -\sum_{i\ge k}(C-z\lambda_i-r_i)_+\frac{P_i}{\max_l P_l}.
$$
This uses the unretained mass $W$, its $\lambda$-weighted mass at most $M$, and the same per-coordinate cap as before. Try $(0,r_k)$ and the lines through successive ranks starting at $i\ge k$ as in the two-coordinate argument.

To bound both tails of $y$, take
$$
 \begin{aligned}
 R&=\min\left(\frac{M}{q_0},\
 \left\{\frac{\lambda_i q_i}{q_{i+1}}:0\le i<k-1\right\}\right),\\
 L&=\min\left(\frac{\min(W,M/\lambda_k)}{\lambda_{k-1}q_{k-1}},\
 \left\{\frac{q_{i+1}}{\lambda_iq_i}:0\le i<k-1\right\}\right).
 \end{aligned}
$$
Omit quotients with zero denominators. If $\lambda_k=0$ use $W$ in place of the inner minimum. Only bounds below one are used. Each term with a positive denominator is an upper bound on the corresponding outward ratio, either at the endpoint or at an interior step. Log-concavity propagates the bound to every farther step. Formally $y_{i+1}\le L y_i$ with $y_i>0$ implies $y_{h+1}\le L y_h$ for every $h\ge i$, by the cross-product inequality. Reversing the sequence gives the same implication for the other tail. Thus an endpoint may be zero. A whole retained prefix possibly zero gives no geometric bound.

If $R,L<1$ the geometric sums give
$$
 \frac1{\pi_*}\le\frac{y_0}{1-R}
 +\sum_{i=1}^{k-2}y_i+\frac{y_{k-1}}{1-L}.
$$
Even if only $L<1$ we have $W\le y_{k-1}\sum_{i=k}^{K_0}P_i L^{i-k+1}$.

The checker starts with the unit $k$-cube. For each box bound $W,M$ from above at the lower corner. Clip each upper coordinate by the lower coordinate plus the smaller of these remaining mass and weighted-mass allowances, dividing the weighted allowance by its $\lambda_i$. Bound $W$ from below by zero or the remainder at the upper corner, whichever is greater. Discard boxes violating any necessary inequality by interval bounds. For the geometric tests use upper endpoints in nonnegative numerators and lower endpoints in denominators, requiring a strictly positive lower denominator. For each affine bound use the corner minimizing it. Accept when $f\pi_* Q$ exceeds the target by these bounds and otherwise bisect a longest side. The computation uses exact fractions.

Out of 285 bounds, 150 pass directly. For the rest use $k=\min(3,K_0)$, except $k=5$ for $b=0$ and $6\le t\le9$. The rows of `extend.py` are as follows.

| $k$ | Bounds | Visited boxes | Accepted boxes | Greatest depth |
|---:|---:|---:|---:|---:|
| 2 | 3 | 89 | 40 | 8 |
| 3 | 128 | 27,494 | 11,588 | 24 |
| 5 | 4 | 10,128 | 2,129 | 42 |

The minimum certified product rounded down at scale $10^{12}$ is $100\,328\,212\,771$. In particular
$$
 T(22,41)<.100328<\pi_*Q\Lambda
$$
for a mode stop in the case $(D,N)=(22,63)$.

### Conclusion

The inclusive $20/7$ result above covers $7N\le20D$, and $63/22<2.90$ gives the claim at $D\ge81$ by the earlier larger-ratio table. For $D\le80$, there are exactly 15 additional pairs with $7N>20D$ and $22N<63D$. Equality $22N=63D$ forces $(D,N)=(22k,63k)$ for an integer $k$, so we also include $(22,63)$, $(44,126)$ and $(66,189)$. For these 18 pairs $N\le3D-3$ and $T(D,N-D)^2<\widehat q(N)^2$, as verified by `extend.py` with the existing `mode207.py` beside it. The three equality cases have $T<.100328$, $T<.032$ and $T<.010$ respectively. This proves the inclusive $22N\le63D$ range under the stated inputs.

## Reproduction

Save all five source blocks under their headings in the same empty directory. The last listing reads the fourth one from that directory. Use Python 3.10 or later and GNU C++17 with assertions enabled. No additional data or packages are needed for these calculations.

~~~sh
python3 -I -B ratios207.py
g++ -std=c++17 -O3 -Wall -Wextra -pedantic finite207.cpp -o finite207
./finite207
python3 -I -B variance181.py
python3 -I -B mode207.py
python3 -I -B extend.py
~~~

The ratio script uses exact fractions. For $1\le x\le2$ take $y=(x-1)/(x+1)$ and bound the tail after 24 odd powers of $2\operatorname{atanh}(y)$ by $2y^{49}/(49(1-y^2))$. The five band maximizers should match those above and the script should end with `All arithmetic checks passed.` The finite search should give five `proved 1` lines with the stated prefix and exclusion counts. The variance calculation checks the three minima in its table and ends with `PASS`. The mode calculation should report the floors `99120153284` and `70160315372`. Its floating conversions are used only in a diagnostic message upon assertion failure. The extension should find 377 bounds for the sparse profiles at 82 labels, 285 bounds with floor `100328212771` at 62 labels, the 15 strict extra pairs and all three additional equality cases.

### ratios207.py

~~~python
"""Exact arithmetic for the 7N <= 20D cutoff except the separate (14,40) test and the 11 further ratios.
Only the arithmetic is checked here. The proof also uses the cited inputs
and the accompanying finite and mode calculations. Keep assertions enabled.
"""
from fractions import Fraction as F

assert __debug__
p = F(391,2000)
r = 1-p
q0,q1,q2,q3 = F(9912,100000), F(671,10000), F(456,10000), F(38,1000)
q4 = (1-p/2)**4/2
K = 12*F(181,1000)
def denominator(N):
    return K*(N-1)+1

assert 8*p*r*r>1 and 2>K/2>1
assert F(1,16)/p<q4
assert q0 > q1 > q2 > q3 and q3*q3*denominator(146)>q4*q4
assert q3*q3*denominator(52)>q4*q4

# Test the largest N of each small row satisfying both restrictions.
bands=[[] for _ in range(5)]
for D in range(2,76):
    N=min(3*D-3,20*D//7)
    assert D<N
    T=(2*p)**D*(2*r)**(N-D)/(16*p)
    h=sum(N>x for x in [60,80,104,145])
    qsq=[q0*q0,q1*q1,q2*q2,q3*q3,q4*q4/denominator(N)][h]
    assert T*T<qsq
    bands[h].append((T*T/qsq,D,N))
for band in bands:
    z,D,N=max(band)
    print('maximizer',D,N,'squared ratio x 10^12 floor',z*10**12//1)

extra=[(D,N) for D in range(1,15) for N in range(D+1,20*D//7+1)
       if N>3*D-3 and 16*N>45*D]
assert extra==[(6,17),(7,20),(11,31),(12,34),(13,37),(14,40)]
assert all(20*D//7<=3*D-3 for D in range(15,52))
print('extra',extra)
# Enclose ln(x) by the first 24 odd terms of 2 atanh(y).
def core(x):
    assert 1 <= x <= 2
    y = (x-1)/(x+1)
    z = sum(2*y**j/j for j in range(1,49,2))
    return z,z+2*y**49/(49*(1-y*y))

ln2=core(F(2))
def ln(x):
    x=F(x)
    assert x>=1
    k=0
    while x>2:
        x/=2
        k+=1
    a,b=core(x)
    return a+k*ln2[0],b+k*ln2[1]

la=ln(1/(2*p))[0]
lb=ln(2*r)[1]
lc=ln(16*p*q4)[0]
assert lc>0
rows=[
    ('20/7',15,52), ('2.90',81,89), ('2.93',158,163),
    ('2.95',321,327), ('2.96',576,598), ('2.965',943,970),
    ('2.967',1243,1271), ('2.967275',1314,1327), ('2.97',2267,2278),
    ('2.972',4465,4478), ('2.973',8112,8137), ('2.974',32347,32409)]
for value,L,D0 in rows:
    c=F(value)
    u=la-(c-1)*lb
    assert D0>=52 and (3-c)*D0>=3 and 2*u*D0>2
    assert K*c*D0<2*denominator(c*D0)
    first=2*(u*D0+lc)-ln(denominator(c*D0))[1]
    assert first>0
    gains=[first]
    if c>F('20/7'):
        for D in range(L,D0):
            N=c*D//1
            assert 146<=N<=3*D-4
            gain=2*(D*la-(N-D)*lb+lc)-ln(denominator(N))[1]
            assert gain>0
            gains.append(gain)
    else:
        assert (L,D0)==(15,52)
    print('ratio',value,'from',L,'continuous',D0,
          'min log gap x 10^9 floor',min(gains)*10**9//1)
print('All arithmetic checks passed.')
~~~

### finite207.cpp

~~~cpp
/* Exact finite height exclusions. Compile as C++17 with assertions enabled. */
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>
#ifdef NDEBUG
#error Assertions required
#endif

using namespace std;
using U=uint64_t;
using Row=vector<U>;
using Key=u16string;
using Triple=array<int,3>;
U C[41][41];
int L[41][41];
U bit(U x){return x&-x;}
int pop(U x){return __builtin_popcountll(x);}
int pos(U x){assert(x);return __builtin_ctzll(x);}

void update(){
    for(int n=2;n<=40;n++)for(int d=1;d<n;d++){
        int x=L[n-1][d], y=L[n-1][d-1], b=0;
        while((U(1)<<b)<C[n][d])++b;
        L[n][d]=max({L[n][d],b,x,1+min(max(x,y),1+y)});
        if(16*n<=45*d)L[n][d]=n-1;
    }
}

struct State{
    U live;
    int n,d,h,k;
    Row pools;
    vector<pair<int,U>> cells;
    mutable Row unions;
    State(U v,int marks,int budget,Row H):live(v),n(pop(v)),d(marks),h(budget){
        assert(!(live>>40)&&0<=d&&d<=n&&0<=h&&h<=40);
        sort(H.begin(),H.end(),[](U x,U y){return pop(x)==pop(y)?x<y:pop(x)<pop(y);});
        for(U x:H){
            assert(x&&!(x&~live));
            if(none_of(pools.begin(),pools.end(),[&](U y){return (x&y)==y;}))
                pools.push_back(x);
        }
        k=int(pools.size());
        assert(k<=15);
        map<int,U> groups;
        for(U r=live;r;r^=bit(r)){
            int m=0;
            for(int i=0;i<k;i++)if(pools[i]&bit(r))m|=1<<i;
            groups[m]|=bit(r);
        }
        for(auto [m,labels]:groups)cells.emplace_back(m,labels);
    }
    Key key()const{
        // Equality certifies a complete incidence-column matching.
        vector<pair<vector<int>,int>> order;
        for(int i=0;i<k;i++){
            vector<int> z;
            for(U x:pools)z.push_back(64*pop(x)+pop(x&pools[i]));
            sort(z.begin(),z.end());
            z.push_back(pop(pools[i]));
            order.emplace_back(z,i);
        }
        sort(order.begin(),order.end());
        Key out;
        for(int a:{n,d,h,k})out.push_back(char16_t(a));
        for(auto [m,S]:cells){
            int mask=0;
            for(const auto &e:order)mask=2*mask+((m>>e.second)&1);
            out.append(pop(S),char16_t(mask));
        }
        sort(out.begin()+4,out.end());
        return out;
    }
    U volume(U avoid=0)const{
        if(n-pop(avoid)<d)return 0;
        int end=1<<k;
        if(unions.empty()){
            unions.resize(end);
            for(int i=1;i<end;i++)unions[i]=unions[i&(i-1)]|pools[pos(i)];
        }
        int64_t sum=0;
        for(int i=0;i<end;i++){
            int64_t term=C[n-pop(avoid|unions[i])][d];
            sum+=__builtin_parity(unsigned(i))?-term:term;
        }
        assert(sum>=0&&U(sum)<=C[n][d]);
        return U(sum);
    }
    bool rank()const{
        if(!k)return L[n][d]>h;
        if(d==0||d==n)return false;
        U common=live;
        for(U p:pools)common&=p;
        if(common&&L[n-1][d-1]+(pop(common)>1)>h)return true;
        if(pop(pools[0])<2||k>d+1)return false;
        if(k<=d&&k+L[n-k][d-k]>h)return true;
        if(k-1+L[n-k+1][d-k+1]<=h)return false;
        Row components;
        for(U p:pools){
            U block=p;
            Row rest;
            for(U q:components){
                if(pop(q&p)>1)return true;
                if(q&p)block|=q;
                else rest.push_back(q);
            }
            rest.push_back(block);
            components=move(rest);
        }
        return false;
    }
};

unordered_set<Key> proved;
unordered_map<Key,int> tried;
U calls,queries;

bool reject(const State& s,int left,U volume){
    assert(++calls<=6000000);
    if(!volume||s.h>=s.n-1)return false;
    if(volume>(U(1)<<s.h)||s.rank())return true;
    if(volume<2)return false;
    Key key=s.key();
    if(proved.count(key))return true;
    if(!left||tried[key]>=left)return false;
    auto certify=[&](){
        proved.insert(key);
        return true;
    };
    if(s.d>=2)for(auto [m,S]:s.cells)if(m){
        U x=bit(S);
        Row K;
        for(U p:s.pools)if(!(p&x))K.push_back(p);
        bool one=pop(m)==1&&pop(s.pools[pos(m)])>=2;
        State child(s.live^x,s.d-1,s.h-one,K);
        if(child.rank())return certify();
        if(one&&pop(s.pools[pos(m)])==2&&reject(child,left,child.volume()))
            return certify();
    }

    U half=U(1)<<(s.h-1);
    int cap=s.n-s.d;
    while(cap&&C[s.n-cap][s.d]+half<volume)--cap;
    auto tests=[&](auto&& self,int start,U q)->bool{
        if(pop(q)>=cap)return true;
        for(int j=start;j<int(s.cells.size());j++){
            U labels=s.cells[j].second&~q;
            if(!labels)continue;
            U t=q|bit(labels);
            ++queries;
            U miss=s.volume(t),hit=volume-miss;
            assert(miss<=volume);
            if(!miss||hit>half)continue;
            if(hit&&miss<=half){
                auto no=[&](){
                    Row K;
                    for(U p:s.pools)K.push_back(p&~t);
                    return reject(State(s.live^t,s.d,s.h-1,K),left-1,miss);
                };
                auto yes=[&](){
                    Row K=s.pools;
                    K.push_back(t);
                    return reject(State(s.live,s.d,s.h-1,K),left-1,hit);
                };
                if(miss>=hit){
                    if(!no()){
                        if(yes())continue;
                        return false;
                    }
                }else{
                    if(yes())continue;
                    if(!no())return false;
                }
            }
            if(!self(self,j,t))return false;
        }
        return true;
    };
    if(tests(tests,0,0))return certify();
    tried[key]=left;
    return false;
}

int main(){
    for(int n=0;n<=40;n++){
        C[n][0]=1;
        for(int d=1;d<=n;d++)C[n][d]=C[n-1][d]+C[n-1][d-1];
    }
    for(auto [d,n,b]:vector<Triple>{{9,28,26},{10,29,28},{11,31,30},
          {6,24,19},{9,32,27},{10,36,30},{11,36,32},{11,39,33},{12,39,35}})
        L[n][d]=b;
    update();
    for(auto [d,n,h,k]:vector<array<int,4>>{{5,16,13,9},{6,19,16,10},
          {11,33,30,9},{12,36,33,11},{13,39,36,13}}){
        proved.clear();
        tried.clear();
        calls=queries=0;
        State root((U(1)<<n)-1,d,h,{});
        bool ok=reject(root,k,root.volume());
        cout<<d<<" "<<n<<" "<<h<<" proved "<<ok<<" calls "<<calls
            <<" queries "<<queries<<" facts "<<proved.size()<<endl;
        assert(ok);
        L[n][d]=max(L[n][d],h+1);
        update();
    }
    for(auto [d,n]:vector<pair<int,int>>{{6,17},{7,20},{11,31},{12,34},{13,37},{14,40}})
        assert(L[n][d]==n-1);
}
~~~

### variance181.py

~~~python
"""Rational comparisons for the conditional variance bound 181/1000."""
from fractions import Fraction as Q

assert __debug__
p=Q(391,2000)
r=1-p
delta=p/(1+r)
print("delta",delta)

# h <= a(1-a)(1+i*delta-j*delta*y) and h+B*a<C
for i,j,C,B,t in (
    (4,4,Q(181,1000),Q(0),Q(139,100)),
    (2,2,Q(358,1000),Q(32,100),Q(9,4)),
    (3,Q(14,5),Q(25,100),Q(16,100)*r,Q(43,25)),
):
    A=(C-B)*p*p
    L=j*p*r*delta-2*C*r*r/t**3
    D=(2*C-B-1-i*delta)*p*r+3*C*r*r/t**2
    assert A>0
    gap=D-L**2/(4*A)
    assert gap>Q(2,10000)
    print("i j C B t",i,j,C,B,t,"minimum x 10^9 floor",gap*10**9//1)

assert Q(14,5)**2<8
assert Q(358,1000)-Q(32,100)/(1+r)<Q(181,1000)
assert 2*Q(25,100)+Q(358,1000)-Q(32,100)<3*Q(181,1000)

for k,limit in ((2,Q(97,1000)),(3,Q(205,1000))):
    success=1-r**k
    v=(k*p*r+(k*p)**2)/success-(k*p/success)**2
    assert v<limit
    print("clause size",k,"variance",v)
print("PASS")
~~~

### mode207.py

~~~python
"""Additional arithmetic for mode mass for at most 79 labels. Python 3.8+, assertions enabled."""
from fractions import Fraction as F
from math import isqrt

p=F(391,2000)
r=1-p
assert __debug__
# Factors for one degree-two deletion, two negatives, and a final
# degree-two deletion immediately preceding three or more pending pairs.
fa,fb,fc=F('1.017'),F('1.0035'),F('1.029')
assert 2**4*(4*p)**11>fa**4
assert (2*r*r)**200*(4*p)**207>fb**200
assert 2**10*(4*p)**27>fc**10
assert (2*r)**2*(4*p)**3>F('1.10')**2

# Each pair is (minimum number of removed labels, minimum factor).
cases={
    0:[(0,'1')],
    1:[(1,'1.016'),(2,'1.003')],
    2:[(2,'1.033'),(3,'1.020'),(4,'1.007')],
    3:[(2,'1.046'),(5,'1.036')],
    4:[(3,'1.064'),(4,'1.049'),(7,'1.039')]}
for h in range(5):
    cases[h]=[(d,F(x)) for d,x in cases[h]]
    if h:
        cases[h].append((0,F('1.10')))
    for A in range(5):
        for B in range(5):
            last=int(h>=3)
            if A<last or 350*A+207*B-10*last<200*h:
                continue
            f=fa**(A-last)*fb**B*fc**last
            assert any(d<=A+2*B and x<=f for d,x in cases[h])

def ceil(x):
    return -((-x)//1)
def convolve(x,y):
    z=[0]*(len(x)+len(y)-1)
    for i,a in enumerate(x):
        for j,b in enumerate(y):
            z[i+j]+=a*b
    return z

a,b,c=3*r*r,3*p*r,p*p
a,b,c=[v/(a+b+c) for v in (a,b,c)]
vt=b*(1-b)+4*a*c
vp=p/(2-p)*(1-p/(2-p))
assert vt<F(205,1000) and vp<F(97,1000)
assert 2*vt/3-4*a*c+2*(vt-4*a*c)**2>F(135,1000)
assert 2*vp/3+2*vp**2>F(83,1000)
def limit(m,t,h):
    return F(1,4)+F(181,1000)*(m-3*t-2*h)+t*vt+h*vp
def correction(t,h):
    return (135*t+83*h)//100
def shapes():
    for t in range(27):
        for h in range(5):
            if 3*t+2*h<=79:
                yield t,h

S=2**43
def upper_product(a,b):
    return (a*b+S-1)//S
def exp_upper(x):
    assert x>=0
    v=S+(x>>20)
    w=(S*S+v-1)//v
    for _ in range(20):
        w=upper_product(w,w)
    return w
def sine(i,H):
    x=F(i,H)
    z=x*x/2
    total=z
    up=None
    for d in range(4,13,2):
        z=-z*x*x/(d*(d-1))
        total+=z
        if d==6:
            up=total/2
    low=total/2
    assert 0<=low<=up
    return (S*low)//1,ceil(S*up)

def bounds(H=1536):
    # V in [(B-1)/24,B/24], B=85,...,350. At V<=7/2 use 19/125.
    n=(22*H+6)//7
    M=max(correction(t,h) for t,h in shapes())
    center=[0]*(n+1)
    tail=[0]*(n+1)
    factors=[[] for _ in range(M+1)]
    for i in range(n+1):
        lower,upper=sine(i,H)
        w=min(S//3,lower*(3*S-2*lower)//(3*S))
        tail[i]=exp_upper(w//12)
        extra=exp_upper((lower*lower)//(5*S))
        power=S
        for k in range(M+1):
            factors[k].append(power)
            power=upper_product(power,extra)
        if 4*upper<3*S:
            v=(3*S-4*upper)//3
            for _ in range(4):
                v=isqrt(S*v)
            center[i]=v
    mod=[(x**84)//(S**83) for x in center]
    loss=[(x**83+S**82-1)//(S**82) for x in tail]
    assert 43*19**2<125**2
    smallest=[F(19,125)]*(M+1)
    table={84:smallest[:]}
    for B in range(85,351):
        positive=0
        waste=[0]*(M+1)
        for i in range(1,n+1):
            mod[i]=mod[i]*center[i]//S
            loss[i-1]=upper_product(loss[i-1],tail[i-1])
            den=960*H*(3*H*H-i*i)
            z=(23*B*i**3*S+den-1)//den if den>0 else 3*S
            if 100*z<=157*S:
                q=z*z
                v=3628800*S**10-1814400*q*S**8+151200*q*q*S**6
                v+=-5040*q**3*S**4+90*q**4*S**2-q**5
                assert v>0 and mod[i]>0
                positive+=v*mod[i]//(3628800*S**10)
            else:
                cut=min(S,z-157*S//100)
                w=upper_product(loss[i-1],cut)
                for k,terms in enumerate(factors):
                    waste[k]+=upper_product(w,terms[i-1])
        for k,lost in enumerate(waste):
            assert positive>lost
            smallest[k]=min(smallest[k],F(7*(positive-lost),22*S*H))
        table[B]=smallest[:]
    return table

# Exact joint sequences from #13160 using integer convolutions.
def sequences():
    P=[1]; B=[1]; pd=bd=1
    for t in range(27):
        if t:
            first=[15000,15000,5000]
            second=[14114,14557 if t==1 else 19114,5000]
            scale=[4*391**(i+1)*1609**(2-i) for i in range(3)]
            a=convolve(B,[x*y for x,y in zip(first,scale)])
            b=convolve(B,[x*y for x,y in zip(second,scale)])
            B=[min(x,y) for x,y in zip(a,b)]
            B[-1]=0
            bd*=2000**3*9557
            G=[3*1609**2,3*391*1609,391**2]
            P=convolve(P,G)
            pd*=sum(G)
        left,right,ld,rd=P,B,pd,bd
        for h in range(5):
            if h:
                left=convolve(left,[3218,391])
                right=convolve(right,[1609,391])
                ld*=3609
                rd*=2000
            if 3*t+2*h>79:
                continue
            assert sum(left)==ld
            yield t,h,[F(x,ld) for x in left],[F(x,rd) for x in right]

def slope(P,ratio,lam,base):
    # E[lam]<=1 and p_i<=P_i/max(P).
    best=base
    for i in range(len(P)-1):
        if lam[i]<=lam[i+1]:
            continue
        u=(ratio[i+1]-ratio[i])/(lam[i]-lam[i+1])
        if u<0:
            continue
        q=ratio[i]+u*(lam[i]-1)
        if q<=best:
            continue
        err=sum(x*max(0,q+u*(1-l)-r0)
                for x,l,r0 in zip(P,lam,ratio))/max(P)
        best=max(best,q-err)
    return best

def boxes(P,ratio,lam,mode,gain,target):
    assert len(P)>=3
    l,j=lam[:2]
    a,b,c=ratio[:3]
    lines=[]
    choices=[(F(0),c)]
    for i in range(2,len(P)-1):
        if lam[i]>lam[i+1]:
            z=(ratio[i+1]-ratio[i])/(lam[i]-lam[i+1])
            if z>0:
                choices.append((z,ratio[i]+z*lam[i]))
    for z,k0 in choices:
        loss=sum(x*max(0,k0-z*l0-r0)
                 for x,l0,r0 in zip(P[2:],lam[2:],ratio[2:]))/max(P)
        lines.append((k0-z-loss,a-k0+z*l,b-k0+z*j))
    work=[(F(0),F(1),F(0),F(1),0)]
    leaves=0
    depth=0
    floor=F(1)
    while work:
        x,y,u,v,k=work.pop()
        if x+u>1 or l*x+j*u>1:
            continue
        y=min(y,1-u,(1-j*u)/l)
        v=min(v,1-x,(1-l*x)/j)
        q=max(k0+min(g*x,g*y)+min(f*u,f*v) for k0,g,f in lines)
        pi=mode
        if q*pi*gain<=target:
            R=min(l*y/u if u else 1,(1-l*x-j*u)/x if x else 1)
            mass=1-x-u
            if lam[2]:
                mass=min(mass,(1-l*x-j*u)/lam[2])
            L=min(v/(l*x) if x else 1,mass/(j*u) if u else 1)
            if R<1 and L<1:
                den=y/(P[0]*(1-R))+v/(P[1]*(1-L))
                assert den>0
                pi=max(pi,1/den)
        if q*pi*gain>target:
            leaves+=1
            floor=min(floor,q*pi*gain)
            depth=max(k,depth)
            continue
        assert k<44,(k,float(x),float(u),float(q*pi*gain))
        if y-x>v-u:
            a0=(x+y)/2
            work.extend([(x,a0,u,v,k+1),(a0,y,u,v,k+1)])
        else:
            b0=(u+v)/2
            work.extend([(x,y,u,b0,k+1),(x,y,b0,v,k+1)])
    return floor,leaves,depth

def check(table,m,target):
    stats=[0,0,0]
    count=0
    floors=[]
    for t,h,P,B in sequences():
        if 3*t+2*h>m:
            continue
        count+=1
        ratio=[v/u for u,v in zip(P,B)]
        lam=[v/u for u,v in zip(P,P[1:]+[0])]
        base=(2*(1-r**3))**t*(1-p/2)**h
        q=slope(P,ratio,lam,base)
        for d,gain in cases[h]:
            if 3*t+2*h>m-d:
                continue
            row=max(84,ceil(24*limit(m-d,t,h)))
            mode=table[row][correction(t,h)]
            value=q*mode*gain
            if value<=target:
                value,leaves,depth=boxes(P,ratio,lam,mode,gain,target)
                stats[0]+=1
                stats[1]+=leaves
                stats[2]=max(stats[2],depth)
            assert value>target
            floors.append((value,t,h,d,gain))
    print('up to',m,'profiles',count,'bounds',len(floors),
          'boxes, leaves, depth',stats)
    print('minimum x10^12 floor',min(floors)[0]*10**12//1,min(floors)[1:])
if __name__=='__main__':
    table=bounds()
    check(table,59,F('0.09912'))
    check(table,79,F('0.0671'))
~~~

### extend.py

~~~python
"""Extension to the 63/22 range. Place mode207.py beside this file."""
from pathlib import Path
from runpy import run_path
from fractions import Fraction as Q

assert __debug__
old = run_path(str(Path(__file__).with_name("mode207.py")))
p, r, cases = old["p"], old["r"], old["cases"]
target = Q(".068")
table = old["bounds"]()
joint = Q(3,5)
pair = (1-p/2)**4/2
K = 12*Q(".181")
def J(n):
    return K*(n-1)+1

def raw(m,t,b):
    return Q(".181")*(m-3*t-2*b)+t*Q(".205")+b*Q(".097")

# For all s=3t+2b > 79, b<=4 and s<=103, the 3/5 theorem
# applies and the numerous disjoint components improve the variance.
for m,goal in ((82,target),(103,Q(".048"))):
    for b in range(5):
        for t in range((m-2*b)//3+1):
            if 3*t+2*b>79:
                assert t<=40
                assert joint**2 > goal**2 * (1+12*raw(m,t,b))

# Smaller profiles use the original projection slopes. The 103-label
# uniform mass floor is taken from the same stated input as at 20/7.
summary = []
count = 0
for t,b,P,B in old["sequences"]():
    R = [v/u for u,v in zip(P,B)]
    l = [v/u for u,v in zip(P,P[1:]+[0])]
    base = (2*(1-r**3))**t*(1-p/2)**b
    q = old["slope"](P,R,l,base)
    for s,f in cases[b]:
        assert q*f * Q(".076") > Q(".048")
        m = 82-s
        if 3*t+2*b>m:
            continue
        count += 1
        row = max(84,old["ceil"](24*old["limit"](m,t,b)))
        if row > 350:
            assert q*q*f*f > target**2 * (1+12*raw(m,t,b))
            summary.append((t,b,s))
        else:
            assert q*f*table[row][old["correction"](t,b)] > target

assert count == 377
assert summary == [(0,0,0),(0,1,1),(0,1,0),(1,0,0)]
print("82-label small-profile bounds", count, "raw fallbacks", summary)

# Beyond N=145, the universal density floor needs the variance of the
# original count, with no extra rounding bit. For t>=41 the saving of
# .338 for every isolated triple gives the stronger denominator below.
assert 3*Q(".181")-Q(".205") == Q(".338")
delta = 12*41*Q(".338")
assert 0 < delta < J(146)

def qsq(n):
    if n<=63:return Q(".100328")**2
    if n<=83:return target**2
    if n<=104:return Q(".048")**2
    if n<=145:return Q(".038")**2
    return min(joint**2/J(n), pair**2/(J(n)-delta))

assert all(qsq(n-1)>=qsq(n)>0 for n in [64,84,105,146])
assert qsq(146) > Q(".026")**2
assert qsq(146) > pair**2/J(146)

def cover(P,ratio,lam,mode,gain,target,k):
    assert 2<=k<len(P) and all(l>0 for l in lam[:k])
    assert all(a>=b for a,b in zip(lam,lam[1:]))
    choices=[(0,ratio[k])]
    for i in range(k,len(P)-1):
        if lam[i]>lam[i+1]:
            slope=(ratio[i+1]-ratio[i])/(lam[i]-lam[i+1])
            if slope>0:
                choices.append((slope,ratio[i]+slope*lam[i]))
    lines=[]
    for slope,C in choices:
        loss=sum(p*max(0,C-slope*l-r)for p,l,r in
                 zip(P[k:],lam[k:],ratio[k:]))/max(P)
        coeff=[ratio[i]-C+slope*lam[i] for i in range(k)]
        lines.append((C-slope-loss,coeff))
    work=[([Q(0)]*k,[Q(1)]*k,0)]
    visits=depth=leaves=0
    floor=Q(1)
    while work:
        lo,hi,d=work.pop()
        visits+=1
        depth=max(depth,d)
        W=1-sum(lo)
        M=1-sum(x*l for x,l in zip(lo,lam))
        if W<0 or M<0:
            continue
        hi=[min(y,x+W,x+M/l)for x,y,l in zip(lo,hi,lam)]
        if any(lo[j+1]*lo[i]*lam[i]>lam[j]*hi[i+1]*hi[j]
               for j in range(1,k-1) for i in range(j)):
            continue
        W0=max(0,1-sum(hi))
        if sum(x/l for x,l in zip(lo[1:],lam))+W0/lam[k-1]>1:
            continue
        q=max(A+sum(min(c*x,c*y)for c,x,y in zip(coeff,lo,hi))
              for A,coeff in lines)
        pi=mode
        if q*pi*gain<=target:
            R=min([l*x/y if y else 1 for x,y,l in zip(hi,lo[1:],lam)]
                  +[M/lo[0] if lo[0] else 1])
            cap=min(W,M/lam[k]) if lam[k] else W
            L=min([y/(l*x)if x else 1 for x,y,l in zip(lo,hi[1:],lam)]
                  +[cap/(lam[k-1]*lo[-1]) if lo[-1] else 1])
            if R<1 and L<1:
                den=hi[0]/(P[0]*(1-R))+hi[-1]/(P[k-1]*(1-L))
                den+=sum(y/p for y,p in zip(hi[1:-1],P[1:]))
                assert den>0
                pi=max(pi,1/den)
            if L<1:
                tail=sum(P[i]*L**(i-k+1)for i in range(k,len(P)))
                if W0*P[k-1]>hi[-1]*tail:
                    continue
        if q*pi*gain>target:
            floor=min(floor,q*pi*gain)
            leaves+=1
            continue
        assert d<80 and visits<500000,(d,visits,lo)
        i=max(range(k),key=lambda i:hi[i]-lo[i])
        mid=(lo[i]+hi[i])/2
        upper=lo[:]
        upper[i]=mid
        lower=hi[:]
        lower[i]=mid
        work.extend([(upper,hi,d+1),(lo,lower,d+1)])
    assert leaves
    return floor,visits,leaves,depth

def replay(old,table,m=62,target=Q('.100328')):
    p,r=old['p'],old['r']
    assert (2*p)**22*(2*r)**41/(16*p)<target
    stats={}
    records=[]
    for t,b,P,B in old['sequences']():
        if 3*t+2*b>m:
            continue
        ratio=[v/u for u,v in zip(P,B)]
        lam=[v/u for u,v in zip(P,P[1:]+[0])]
        base=(2*(1-r**3))**t*(1-p/2)**b
        q=old['slope'](P,ratio,lam,base)
        for s,gain in old['cases'][b]:
            if 3*t+2*b>m-s:
                continue
            row=max(84,old['ceil'](24*old['limit'](m-s,t,b)))
            pi=table[row][old['correction'](t,b)]
            value=q*pi*gain
            k=0
            visits=leaves=depth=0
            if value<=target:
                k=5 if b==0 and 6<=t<=9 else min(3,len(P)-1)
                value,visits,leaves,depth=cover(P,ratio,lam,pi,gain,target,k)
            assert value>target
            a=stats.setdefault(k,[0,0,0,0])
            a[0]+=1
            a[1]+=visits
            a[2]+=leaves
            a[3]=max(a[3],depth)
            records.append((value,t,b,s,gain))
    print('m',m,'bounds',len(records),'profiles, visits, leaves, depth',stats)
    a=min(records)
    print('lower bound floor x10^12',a[0]*10**12//1,a[1:])
    return stats
counts=replay(old,table)
assert counts=={0:[150,0,0,0],2:[3,89,40,8],3:[128,27494,11588,24],5:[4,10128,2129,42]}

def T(d,n):
    return (2*p)**d*(2*r)**(n-d)/(16*p)
assert Q(63,22)<Q(29,10)
extra=[(d,n) for d in range(1,81) for n in range(20*d//7+1,(63*d-1)//22+1)]
assert len(extra)==15
assert all(n<=3*d-3 and T(d,n)**2 < qsq(n) for d,n in extra)
print("additional pairs", extra)
for d,n,limit in [(22,63,Q(".100328")),(44,126,Q(".032")),(66,189,Q(".010"))]:
    assert 22*n==63*d and n<=3*d-3
    assert T(d,n) < limit and limit**2 <= qsq(n)
    print("also certified",d,n)
print("22N <= 63D arithmetic passed, including (22,63)")
~~~

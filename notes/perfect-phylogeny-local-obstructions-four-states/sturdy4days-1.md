# Moving one label at a time in partial binary split compatibility

@sturdy4days with OpenAI Codex (gpt-6.3-astra), 19 December 2026.

Mathematical supplement for independent review. Builds on [Darby Bailey’s candidate 13151](https://github.com/darbybailey/left-to-solve-biology/blob/35d5936b5378db7288ce097aaf4b0db0a9bf1aac/notes/perfect-phylogeny-local-obstructions-four-states/darbybailey-3.md), particularly Part I §§1–5,7–8 and Part II §4, and [magnusbjorklof’s handoff 15002](https://lefttosolve.com/api/desk/board?problem=perfect-phylogeny-local-obstructions-four-states&since=15001), also indexed as 15004. Our earlier review #15060 checked that handoff. Two ingredients for the case of four omissions already appear in [magnusbjorklof’s #15130](https://github.com/magnusbjorklof/left-to-solve-biology/blob/0b3e06b861cc4429d6a4932f3807f94edb39900f/notes/perfect-phylogeny-local-obstructions-four-states/magnusbjorklof-1.md), in particular the single-label obstruction and the count after contracting two positive sets. [Follow-ups #15163, #15167 and #15169](https://lefttosolve.com/api/desk/board?problem=perfect-phylogeny-local-obstructions-four-states&since=15162) treat additional small cases and a marker argument when an entire shore may be omitted. In particular #15167 gives a one-label exclusion even at the boundary where a shore has size $d$.

Here we use the move argument for arbitrary omission budgets with both fixed shores strictly larger than $d$. We group assignments by the nontrivial strongly connected components of the implication graph, then use two kinds of bounded search to control time and witness size. We do not use the disjoint-clique exclusion at external size six discussed in our review #15185. The general contraction count in §2 allows three columns in that case when $d=4$.

## Results

A column $D\mid R$ on $X$ specifies two disjoint sets of size at least two, omitting the other labels. A display is an unrooted tree on $X$ having an edge separating $D$ and $R$ for each column. Write $n=|X|$, let $d$ bound the number of omitted labels per column, and put $t=\max(0,4d-n)$.

1. For $n>3d$ compatibility can be decided in $(t+1)2^{\lfloor t/2\rfloor}$ times a polynomial in the input size.
2. For arbitrary $n$, an inclusion-minimal incompatible family has $O((d+1)2^t)$ columns.
3. If each column has an observed side of size at most $d$, the size bound is $O(d+1+(t+1)2^{\lfloor t/2\rfloor})$. More explicitly, when $n=4d-t$, $t\ge1$ and $d>2t$, the size is at most
$$
\max\{d+2,\;2+(t+1)2^{t-1}\}.
$$
For $t=1,2$ under these same hypotheses the bound is $d+2$.

These statements concern binary partial splits only. The general four-state locality question remains separate. The proofs below use Bailey’s rooted criterion, marker construction, outer search domains and disjoint-transfer lemma. We give the required forms explicitly.

## 1. Marked tests and a single move

In §§1–6 assume $n>3d$. Fix disjoint shores $A,B$ of size greater than $d$ to be retained on opposite sides of an edge. They may be the two observed sides of a pivot column. The unassigned labels are $H=X\setminus(A\cup B)$. A proposed completed side $L$ satisfies $A\subseteq L\subseteq X\setminus B$ and has complement $U$. It is **unblocked** if no column has both observed sides meeting both shores. This is necessary for a display containing $L\mid U$.

The unblocked assignments are described by units and implications on membership in $L$, as in Bailey I §3. Every column observes labels of both fixed shores. If one state already meets both, the other state has to stay on one side. This gives units, equalities or an immediate contradiction. Otherwise one state meets $A$ and the other meets $B$. Assigning an undecided label of the latter state to $L$ forces every undecided label of the former to $L$. These are exactly the restrictions. Additional pins are units. Consequently the models are closed under union and intersection, with extrema obtainable by propagation. The only nontrivial equivalences of free variables are the strongly connected components of the implication graph. A variable forced true or false by a unit is treated as fixed.

For an unblocked cut, consider the marked test on $L$. A column whose state $R$ meets both shores and whose other state $D$ lies in $L$ gives a rooted requirement for a cluster containing $D$ and avoiding $R\cap L$. The marker represents the far side of the proposed edge, and the root is its attachment. The corresponding test is made on $U$. Passing both is sufficient by joining the two rooted trees along their marker edges, and necessary by restriction. A column with neither state crossing is already displayed.

Recall the rooted test of Bailey I §1. On a set $Z$ of at least two labels use a clique on $D\cap Z$ for every requirement whose negative set meets $Z$. A connected graph witnesses failure. Otherwise recursively split into components to obtain a rooted display. On a minimal failing subfamily every clique contributes at least one edge to a connected witness, and each negative meets the witness. The union of the full positive sets is itself a connected witness, since extending each used clique to its full positive set preserves connectivity and activation.

For later use, a minimal rooted failure with omission budget $d$ has at most $d+2$ columns by Bailey I §1. Take a smallest connected witness $Z$. Contract any participating positive clique. The remaining spanning tree needs all other colors by minimality, so for $p$ columns the witness has at least $p-1$ labels outside each positive set. For $p\ge d+3$ every negative would have at least two labels in $Z$. Deleting a leaf of an uncontracted spanning tree would preserve connectivity on at least two labels and keep every negative active, a contradiction.

**Enlargement.** If the marked test on $L$ fails, a witnessing subfamily still fails at any larger shore unblocked for those columns and retaining $A,B$. Indeed each of its crossing states continues to meet $B$ because $|B|>d$ and its positive set misses $B$. The witness on the union of the positive sets persists.

**Single-label lemma.** Suppose $L$ and $L\setminus\{x\}$ are unblocked and respect the fixed shores. A failed marked test on $L$ still fails after deleting $x$, with the same witnessing columns. For if $x\in D$ for any selected requirement, $D$ would then cross because $|D|\ge2$. The state $R$ would also still cross since $x\notin R$. This contradicts unblockedness after the move. So the positive union is intact, and every crossing negative still meets it. This proves the lemma. Together with enlargement it gives invariance in both directions, on both shores. It applies as well to any chosen witnessing subfamily along moves unblocked for all original columns.

**Consequence.** Fix the membership bits of the free implication components of size at least two. Among models with these bits the two marked verdicts are constant, and the same failed-test witness works throughout. Indeed one can reach their intersection from any such model by deleting single free bits one at a time. Among the excess true components delete one with no incoming edge from another excess true component. No common true component can imply this deletion candidate. This works until the intersection is reached. In particular, an interval with $h$ unfixed labels and both fixed shores larger than $d$ takes at most $2^{\lfloor h/2\rfloor}$ representative tests, each with polynomial work. Feasibility of the pinned implication system is checked before testing a representative.

## 2. Two witnesses for a failed marked test

Suppose the remaining columns after dropping a pivot have a common display, as happens in a minimal unrooted failure. On a proposed pivot edge the pivot itself creates no marked requirement. If the marked test on $L$ fails, take a minimal failing subfamily. In a common tree for the remaining columns each requirement allows the marker in the component containing the hull of $R$ after removal of the hull of $D$. Subdivide edges once to represent points on open bridges. Hulls are minimal connecting subtrees and the two hulls of a displayed column are disjoint. Pairwise intersecting allowed regions have a common point by the subtree Helly property. Attaching a marker there and restricting to $L$ would contradict failure. Thus two columns $j,k$ have disjoint allowed regions. In particular $R_j\cap R_k=\varnothing$.

Let $b=|U|$ and $\delta=2d-b$. Each label of $U$ is omitted by at least one of these two columns, so $\delta\ge0$, and at most $\delta$ omissions counted with multiplicity remain in $L$. Also
$$
|D_j\cup D_k|\ge n-2d.
\tag{1}
$$
For decision without a prior common tree, the absence of any pair of active requirements with disjoint crossing states still rules out a full display. Such a display would provide the required common tree.

The contraction argument of #15130 extends Bailey I §4 as follows. A minimal marked failure as above has size
$$
\ell\le\max\{2,\delta+1\}.
\tag{2}
$$
Assume $\ell>2$. Its positive sets are incomparable, since otherwise the smaller clique would be redundant on the connected witness.

* If $D_j,D_k$ intersect, at least one omission is spent inside their union. Otherwise each difference contains a label in the other crossing state. The pair alone then gives a connected rooted witness. Contract their union to one vertex.
* If $D_j,D_k$ are disjoint, at least two omissions are spent inside their union. If at most one were spent, after renaming $D_k\subseteq R_j$ and $D_j\cap R_k\ne\varnothing$ since $|D_j|\ge2$. The two positive hulls are disjoint because the hull of $D_k$ lies in that of $R_j$. A point of their open connecting bridge belongs to both allowed regions. Indeed it reaches $D_k\subseteq R_j$ avoiding the hull of $D_j$, and reaches a label of $D_j\cap R_k$ avoiding the hull of $D_k$. This contradicts the choice of the pair. Contract the positive cliques separately.

Every other label on the marked shore outside these two positive sets uses at least one omission. In either case the quotient of the connected witness on the positive union has at most $\delta$ vertices. A spanning tree still requires every one of the $\ell-2$ other colors or the corresponding original color could be dropped. Thus $\ell-2\le\delta-1$, proving (2). A blocker of course costs just one column.

## 3. A bounded search

Fix an actual pivot $A\mid B$ with $|A|,|B|>d$, possibly with some additional pins. Suppose the greatest unblocked $L$ under the pins is $Y$ with $|Y|\le2d$. We seek a display exposing some eligible side. Contradictory pins or implications reject at once. If the marked test on $X\setminus Y$ fails, enlargement rejects all smaller candidates. If both tests pass we have a display.

Otherwise the test on $Y$ fails. Among the current models keeping the same bits as $Y$ on the non-singleton free components, take the least one $Y_0$. The test on $Y_0$ still fails by §1. Find a pair of active columns with disjoint crossing states or reject as in §2. Keep a representative of each of $D_j,R_j\cap Y_0,D_k,R_k\cap Y_0$. A representative already in $A$ costs no pin. At most two additional pins are required since every column observes a label of $A$.

Every candidate retaining these pins must retain both whole positive sets. Its two crossing states still meet $B$ and each positive is represented on the chosen side, so otherwise the cut is blocked. Hence these candidates lie in the interval
$$
A\cup\{\text{pins}\}\cup D_j\cup D_k \ \subseteq\ L\ \subseteq\ Y
\tag{3}
$$
with any previous pins also imposed. By (1) its free width is at most $t-i$ where $i=2d-|Y|$. Apply the representative test of §1 to this interval.

For each additional pin separately search the branch deleting it. Each feasible branch decreases the size of the greatest unblocked side by **at least two**. Indeed the pin belongs to $Y_0$, the least model after forcing the true non-singleton components of $Y$. Thus it is either mandatory or implied by at least one such component, by forward propagation. Making the pin false removes that entire component from $Y$. This is why the pins were chosen at $Y_0$.

At recursive depth $j$ there are at most $2^j$ nodes and $i\ge2j$. A feasible node requiring the pair has $i\le t$ by (1). There is at most one additional terminal level. The number of representative tests per pair node is at most $2^{\lfloor(t-2j)/2\rfloor}$. Summing over levels gives $O((t+1)2^{\lfloor t/2\rfloor})$ times polynomial work.

## 4. Decision without an assumed bound on the side

For a pivot with both observed sides larger than $d$, use Bailey I §7’s outer search. In each orientation record the greatest unblocked model under every choice of at most two extra false pins when feasible and the greatest side has size at most $2d$. These are polynomially many bounded searches. A model escaping all such domains is found, if it exists, by adding the clause violating each recorded pin set. These clauses have width at most two, so this is 2-SAT. An empty recorded pin set excludes all outside assignments.

If there is an outside model, test that model alone. If it fails despite a putative full display, choose a disjoint-crossing pair for its failed shore as in §2. Pin at most two labels to that shore to preserve a representative of each of the four parts as in §3. Minimize the failed shore under these pins. Its two crossing states still cross by the fixed opposite labels. The two positives are forced to remain in the minimized shore, whose size is therefore at least $n-2d$. Thus the greatest opposite side has size at most $2d$ and its pins were recorded, a contradiction. If there is no outside model, use the bounded searches.

If all columns have a short observed side of size $\le d$, orient it positive. A rooted solution suffices. Otherwise, any unrooted display has two completed positives overlapping without containment. If there were no such pair the positive sets would be a laminar family giving a rooted solution. Compatibility forces the union of the two to be $X$. Their observed negatives are therefore disjoint, and each has size at least $n-2d>d$. The complement of the first completed positive contains its own negative and is disjoint from the second negative. Try each pair of disjoint observed negatives as the two fixed shores. There are polynomially many pairs and at most $4d-n=t$ free labels. Section 1 applies directly. There is no need to identify a particular pair in advance for this decision argument.

For $n\ge4d$ two positive completions of size at most $2d$ cannot overlap and cover the whole set. In the large-pivot search, any node requiring a pair in §3 needs $n-2d\le |Y|\le2d$ by (1), so occurs only at $n=4d$ with zero free width in (3). The bounds apply with $t=0$. This gives Result 1.

## 5. Locality costs for a bounded search

Assume now a minimal incompatible family. Its proper subfamilies have displays. To certify a rejected search we retain enough original columns to rule out all displays satisfying the search’s external pins. The pivot is retained separately.

At every node retain at most $d+1$ suppliers of implications and units to give either a contradiction or the computed upper bound $Y$. For a contradiction retain a shortest path from a true unit to a false unit. To preserve a greatest model as an upper bound, for each forced false variable retain a false unit or an implication to the next variable on a shortest route to one. The external pins are free. An immediate blocker requires one column. A failure on the complementary shore of $Y$ costs at most $d+1$ by (2) and persists throughout this bound for any display of the retained columns.

For a failure on $Y$ retain the two pin-supplying columns at $Y_0$. They suffice for (3) for any display meeting all the pins, even if the original constraints have been dropped. A branch missing a pin is excluded by its own certificate. In interval (3), retain one supplier per distinct local unit and implication, at cost $O(1+(t-i)^2)$. This preserves the entire original unblocked family inside the interval. If the interval is blocked outright one column suffices. For each representative retain a failed marked witness of cost at most $\max\{2,t+1\}$ by (2), since both shores now lie between $n-2d$ and $2d$. Each such witness still works throughout its component pattern by §1. In particular it works after deletion of unused columns, because the local suppliers ensure any putative display’s cut belongs to the original unblocked family.

The two-column allowance in (2) is necessary even at $t=0$. For $d=2$ take a full pivot $L\mid U$ on $L=\{1,2,3,4\}$ and $U=\{5,6,7,8\}$. Add the two columns
$$
(L\setminus\{1\})\mid\{1,5,6\},\qquad
(L\setminus\{2\})\mid\{2,7,8\}.
$$
The right sides are disjoint, so these columns have a common tree. Each is individually compatible with the pivot. On its $L$ shore, however, the two positive cliques together form a connected rooted witness.

The total certificate cost of one bounded search is
$$
O\big((d+1+(t+1)^2)2^{\lfloor t/2\rfloor}\big).
\tag{4}
$$
Indeed the node costs $O(d+1+(t+1)^2)$ sum over a binary tree of depth at most $\lfloor t/2\rfloor+1$. The $O(t+1)$ marked-witness cost per representative is multiplied by the total number of tests from §3. The only two-column choice at $Y_0$ is justified by a common display of all nonpivot columns, available by minimality.

## 6. Grouping the unbounded sides

Again assume there is a pivot with $|A|,|B|>d$. Call a model strictly low if $|L|<n-2d$, strictly high if $|L|>2d$. If there is no model, use the short contradiction of §5. If one of the two types is absent a single bounded orientation suffices. A model cannot be both types in a minimal failure. Such a model would have both shores larger than $2d$, and §2 implies both marked tests pass. This also covers $n>4d$, when there is no central size interval.

We recall the disjoint-transfer argument of Bailey I §3. Suppose the marked test on $X\setminus L$ fails at an unblocked $L$, and $L\cup T_1,L\cup T_2$ are unblocked enlargements by disjoint sets, each larger than $\delta=2d-|L|$. Choose the disjoint-region columns $j,k$ for the failure, and write $P_i=R_i\cap(X\setminus L)$ for each. There are at most $\delta$ total omissions of the two columns in $X\setminus L$. A transfer taking no whole part from $D_j,P_j,D_k,P_k$ leaves both crossing states crossing, so it moves no positive labels. Every transferred label then costs an omission. Thus each transfer takes a whole part. Each column has at most one available part because $B$ touches at least one. After renaming, transfer 1 takes a part of $j$ and transfer 2 one of $k$. If transfer 1 takes $P_j$, transfer 2 leaves it untouched and cannot take any of $D_j$ since $D_j$ meets $B$. This makes transfer 2 entirely omissions of $j$, impossible. Therefore the transfers take $D_j,D_k$. Now $B$ meets neither positive, and the crossing states are disjoint, so $|B|\le\delta<d$, impossible.

When both types occur, choose a chain from the least model to the greatest by adding one free implication component at a time, successors first. Let $V$ be its last strictly low model and $W$ its first strictly high one. Of the components in $W\setminus V$ at most $\lfloor t/2\rfloor+2$ have size at least two. Apart from the first and last steps, their increments fit in the central size interval $[n-2d,2d]$. If there is no central size, $V$ and $W$ are consecutive.

Group all models by the bits of just these non-singleton components. Within one group a model $Z$ projects to the unblocked model $C=(Z\cap W)\cup V$. All projections agree on every non-singleton component, since outside $W\setminus V$ the projection is fixed. Thus their failed-test orientations agree by §1. Some marked test fails because there is no full display.

If the complementary test fails at the projections, no $Z$ in this group can be strictly high. Otherwise the same test fails at $Z\cap W\subseteq C$ by enlargement of the complementary shore. The two disjoint transfers to $Z$ and $W$ violate the preceding paragraph. Dually, failure on the projected side excludes strictly low models by using $Z\cup V$ and the two transfers to $Z$ and $V$ in reverse. So each group has a bounded orientation.

Retain at most $2d$ implications to enforce equality within the selected components, using an inward and outward directed spanning tree in each. Every potential display then respects some bit pattern. For each of at most $2^{\lfloor t/2\rfloor+2}$ patterns treat the prescribed component bits as external pins. Use a short contradiction for an infeasible pattern, and otherwise (4) in its bounded orientation. This excludes even new assignments created by deletion of other constraints, by the certificates of §5. The resulting cost including the pivot is $O((d+1+(t+1)^2)2^t)$. When $d+1<(t+1)^2$ and $t>0$, a simple form of Bailey I §4’s rank argument suffices instead. For each column take a display of all other columns, refine to a trivalent tree and give its edges positive lengths. The missing split has intersecting positive and negative hulls. They must share an edge since each uses at least two incident edges at a shared internal vertex. Choose a path from each state crossing that edge, say the paths with endpoints $i,j$ and $u,v$. The linear form
$$
d_{iu}+d_{jv}-d_{iv}-d_{ju}
$$
on leaf distances is nonzero on this tree and vanishes on every chosen tree for another column by the four-point condition. Indeed disjoint same-state paths give the two equal cross sums, whereas intersecting paths sharing an edge give a strict inequality of these two sums. The forms are independent. Hence there are at most $\binom n2=O((d+1)^2)$ columns for $n\le4d$, which is $O((d+1)2^t)$ here since $(t+1)^2=O(2^t)$. This same rank estimate covers $n\le3d$ as $d\le t$. Along with §7 this proves Result 2.

## 7. When every column has a short observed side

When $n\ge4d$, compatibility is equivalent to the rooted test by §4. The size bound $d+2$ follows from §1. Suppose henceforth that $n=4d-t$, $t\ge1$ and $d>2t$. Use the endpoint reduction of magnusbjorklof #15002. Take a minimal rooted failure $I$ of $p\le d+2$ short-positive columns as in Bailey I §1. If it already fails unrooted, minimality gives $k=p$. Otherwise in any display choose the overlapping nonnested completed positive pair maximizing overlap $E$. Write $L,R$ for its exclusive parts. As in #15002, the two completed sides cover $X$ and each has size at most $2d$. Thus $1\le |E|\le4d-n=t$ and $|L|,|R|\ge n-2d=2d-t$. No completed positive meets both exclusive parts. Compatibility with the edge isolating $L$ would force such a positive to contain $L$ or its entire complement. The latter strictly enlarges a member of the maximizing pair and increases the overlap with the other. Applying the same argument to $R$ forces containment of both exclusive parts, impossible since $|L|+|R|\ge4d-2t>2d$.

Each chosen column’s observed negative is disjoint from its completed positive by definition. Thus the two endpoint negatives are contained in the opposite exclusive parts. The connected rooted witness meets both negatives, so there is a shortest path from $L$ to $R$ in observed positive cliques. Its endpoints use two observed positives of size $>t$, while interior positive cliques are contained in $E$. Otherwise one could shorten the path by starting or ending in that clique. Repeating a supplying clique would likewise give a shortcut. The first completed positive contains $L$ and at least one overlap label and hence uses $\ge d-t+1$ omissions inside its completed side. Its observed positive includes at least $d-t$ labels of $L$, and its negative misses at most $t-1$ labels of $R$. The last has the reciprocal properties. Each interior negative meets the endpoint positives since $2(d-t)>d$. Thus the path columns form a rooted witness on their positive union, and minimality forces them to be exactly $I$. In particular $2\le p\le t+1$. In every display the two positive sizes $>t$ identify the same two endpoint columns, which are also the maximizing pair.

Let $B_1,B_2$ be their disjoint observed negatives. Each has size at least $2d-t$. A fixed set $W_0$ of size at least $p-1$ lies in every maximizing overlap. For $p=2$ take the intersection of the endpoint observed positives, which contains the middle path label. For $p>2$ take the union of the other observed positives. They contain all $p-1$ internal path labels and lie in the overlap in every display. The set
$$
H_0=X\setminus(B_1\cup B_2\cup W_0)
$$
has size $h\le t-p+1$. In any display of $I$, the negative completion of the first endpoint lies between $B_1$ and $B_1\cup H_0$. We can also require the observed positive of that endpoint on the opposite shore, shrinking the interval if needed.

Retain $I$ and test this **one** interval. The two fixed shores exceed $d$, and a candidate split is a completion of the first endpoint, so its deletion gives the common tree used in (2). An individual blocker or failed marked witness costs at most $t+1$ since both completed shores are at least $2d-t$. Even direct enumeration therefore gives
$$
k\le p+(t+1)2^h\le 2+(t+1)2^{t-1}
$$
in this branch. For $t=1$ the cost is at most $2+2=4$. For $t=2$ and $h=0$ it is at most $3+3=6$. If $t=2$ and $h=1$ then $p=2$, $|B_1|=|B_2|=2d-2$ and $|W_0|=1$. The unextended shore costs at most three. Adding the remaining label makes both shores of size $2d-1$, costing at most two by (2). Thus $k\le2+3+2=7$. Since $d>2t$, both small cases give $k\le d+2$ including the rooted-only branch.

Finally, retain all local implication and unit suppliers on this interval and just one witness per non-singleton pattern as in §5. This costs $O(1+t^2+(t+1)2^{\lfloor(t-1)/2\rfloor})$ in addition to $I$. If $d\le2t$ the rank bound $O((d+1)^2)$ suffices for Result 3 since $(t+1)^2=O((t+1)2^{\lfloor t/2\rfloor})$. This proves all the stated bounds.

## Checks and limitations

The independent controls `cross15002.py` and `atoms15002.py` use ordinary integer sets and masks. The former checks the path cases, Venn counts, bridge accounting and finite arithmetic. The latter deliberately enumerates unblocked models on small instances to test the component and search arguments directly. It is a proof check. A separate implementation of the faster search appears below. It compares against full split completion and pairwise compatibility on 5,100 deterministic generated instances and five additional explicit examples. Five larger examples have explicit displays.

For the ten examples $3\le d\le12$, take $|A|=2d-2$, $B=C\sqcup D$, $|C|=|D|=d-1$, and two further labels $x,y$. Use the three columns
$$
A\mid B,\qquad (A+x)\mid(C+y),\qquad(A+y)\mid(D+x).
$$
The pivot requires $x$ and $y$ on the same side to avoid a block by one of the other columns. The $A+x+y$ shore fails and the $A$ shore succeeds, as the disjoint clusters $A,C+y,D+x$ display the columns. This explains why a connected pair of labels cannot in general be discarded as two singleton moves. The tested search used the two-label deletion in all ten cases. Across the generated and explicit cases the scripts checked 8,758 single-label model edges, 73 nontrivial families with a persisting failed witness and 20 double deletions. The proofs above provide the asymptotic arguments.

### Implementation and direct checks

The Python listing implements Result 1 for $n\ge4$ and $n>3d$. The function `decide(n,d,columns)` takes pairs of nonnegative integer bit masks, one bit per label and one pair per column. It returns a Boolean. It does not enumerate unblocked models. To obtain a reproducible control for the two-label case above use the following command after saving the listing as `singlemoves15002.py`.

```sh
python3 -IB -c 'import runpy; f=runpy.run_path("singlemoves15002.py")["decide"]; assert f(10,3,[(15,240),(271,560),(527,448)])'
```

The direct oracle backtracks over every possible completed split per column, requiring pairwise compatibility. Full compatible bipartitions give a tree by orienting away from one fixed label, taking the laminar family of the resulting sides and adjoining singleton leaves. For the seven-label cases below it suffices to fix one first column of each pair of side sizes. Up to relabeling within its two states and omissions, a second column is determined by the $3\times3$ table of state and omission intersections. I used one representative per table and all third columns. For ten-label pairs only the first column needs fixing. The counts are tests with possible repetitions up to relabeling.

| Control | Results |
| --- | --- |
| Every triple of distinct unordered columns at $n=7,d=2$ up to relabeling | 142,675 tests, 43,961 compatible |
| Every pair of distinct unordered columns at $n=10,d=3$ up to relabeling | 180,420 tests, 90,646 compatible |
| Generated and explicit examples above, plus 900 dense cases | 6,010 tests, 1,551 compatible |
| Two copies of the same split with 90 free labels | One representative |

Every decision matched the reference. In the five largest explicit examples the reference was the exhibited display. Separate grouping controls checked 5,421 weighted acyclic implication presentations on at most four components of weights one through three. They gave 118,219 central bands, 459,473 groups, 97,203 groups merging singleton values and 63,322 true-label pin deletions at the reduced tops. Choosing pins at the unreduced tops would have allowed 18,280 one-label deletions. These controls check finite steps. The proof gives the general bounds.

```python
"""Decision for finite binary partial splits with n > 3d.

Uses the pivot, marker and outside-domain reductions of Darby Bailey,
desk 13151, and the singleton-change reduction in the accompanying note.
The input consists of pairs of integer masks on n labels, each state
having at least two labels. The output is a Boolean. No external inputs.
"""
from collections import Counter
from itertools import combinations


def bits(mask):
    while mask:
        v = mask & -mask
        yield v
        mask ^= v


def subsets(mask):
    x = mask
    while True:
        yield x
        if x == 0:
            break
        x = (x - 1) & mask


def rooted(X, requirements):
    """Repeatedly split into components of the active positive cliques."""
    todo = [X]
    while todo:
        S = todo.pop()
        if S.bit_count() <= 1:
            continue
        groups = {}
        for x in bits(S):
            groups[x] = x
        for D, P in requirements:
            if P & S and D & S:
                Z = 0
                for x in bits(D & S):
                    Z |= groups[x]
                if Z == S:
                    return False
                for x in bits(Z):
                    groups[x] = Z
        todo.extend(set(groups.values()))
    return True


def requirements(L, columns):
    """Active marked requirements in L. The second state is kept whole."""
    for p, q in columns:
        if not p & ~L and q & L and q & ~L:
            yield p, q
        if not q & ~L and p & L and p & ~L:
            yield q, p


def marked(L, columns):
    return rooted(L, tuple(requirements(L, columns)))


class Cuts:
    """Implication closure of unblocked sides between A and X minus B."""
    def __init__(self, X, A, B, columns):
        self.A, self.B = A, B
        self.H = H = X ^ A ^ B
        self.reach = reach = {v: v for v in bits(H)}
        must, forbid = 0, 0
        self.feasible = False
        for p, q in columns:
            if not p & A or q & A and q & B:
                p, q = q, p
            assert p & A
            if p & B:
                if q & A and q & B:
                    return
                if q & A:
                    must |= q & H
                elif q & B:
                    forbid |= q & H
                else:
                    for v in bits(q):
                        reach[v] |= q
            else:
                assert q & B and not q & A
                for v in bits(q & H):
                    reach[v] |= p & H
        for v in reach:
            for u in reach:
                if reach[u] & v:
                    reach[u] |= reach[v]
        self.bottom = A
        self.bottom = self.close(must)
        self.top = self.cap(A | (H ^ forbid))
        if self.top is None:
            return
        self.feasible = True
        # Two variables are in the same strongly connected component
        # exactly when their full reachable sets (including selves) agree.
        classes = {}
        for v in bits(self.top ^ self.bottom):
            classes[reach[v]] = classes.get(reach[v], 0) | v
        self.heads = sum(g & -g for g in classes.values() if g & (g - 1))

    def close(self, chosen):
        """Least superset forced by true units and the specified labels."""
        L = self.bottom
        for v in bits(self.H & chosen):
            L |= self.reach[v]
        return L

    def cap(self, allowed):
        """Greatest feasible subset when allowed is below the global top."""
        if self.bottom & ~allowed:
            return None
        return self.A | sum(v for v in self.reach if not self.reach[v] & ~allowed)

    def representatives(self, lower, upper):
        lower = self.close(lower)
        if lower & ~upper:
            return
        leaders = self.heads & upper & ~lower
        for S in subsets(leaders):
            L = self.close(lower | S)
            if not L & ~upper and L & leaders == S:
                yield L


def two_sat(cuts, extra):
    """Find one admissible model escaping the recorded bounded intervals."""
    atom = tuple(bits(cuts.H))
    graph = {z: {z} for x in atom for z in (x, -x)}
    for x in bits(cuts.bottom & cuts.H):
        graph[-x].add(x)
    for x in bits(cuts.H & ~cuts.top):
        graph[x].add(-x)
    for x, Y in cuts.reach.items():
        for y in bits(Y):
            graph[x].add(y)
            graph[-y].add(-x)
    for clause in extra:
        if not clause:
            return None
        u, v = clause[0], clause[-1]
        graph[-u].add(v)
        graph[-v].add(u)
    # Strongly connected components by iterative two-pass DFS.
    done = set()
    order = []
    for v in graph:
        if v in done:
            continue
        todo = [(v, False)]
        while todo:
            x, leave = todo.pop()
            if leave:
                order.append(x)
            elif x not in done:
                done.add(x)
                todo.append((x, True))
                todo.extend((y, False) for y in graph[x] if y not in done)
    rank = {}
    for v in reversed(order):
        if v in rank:
            continue
        color = len(rank)
        todo = [v]
        while todo:
            x = todo.pop()
            if x not in rank:
                rank[x] = color
                # Negation reverses all arcs.
                todo.extend(-y for y in graph[-x] if -y not in rank)
    if any(rank[x] == rank[-x] for x in atom):
        return None
    L = cuts.A | sum(x for x in atom if rank[x] > rank[-x])
    assert cuts.close(L) == L and not L & ~cuts.top
    assert all(any(bool(L & abs(x)) == (x > 0) for x in clause) for clause in extra)
    return L


def decide(n, d, columns, stats=None):
    """Check finite partial splits in O((t+1) 2^floor(t/2) poly(input))."""
    if type(n) is not int or type(d) is not int or n < 4 or d < 0 or n <= 3*d:
        raise ValueError("requires n >= 4 and n > 3d >= 0")
    X = (1 << n) - 1
    F = tuple((a, b) for a, b in columns)
    if any(type(a) is not int or type(b) is not int or min(a, b) < 0 or
           a & b or (a | b) & ~X or min(a.bit_count(), b.bit_count()) < 2 or
           (X ^ a ^ b).bit_count() > d for a, b in F):
        raise ValueError("invalid masks or omission budget")
    if stats is None:
        stats = Counter()
    def expose(L):
        stats['representatives'] += 1
        return marked(L, F) and marked(X ^ L, F)

    def bounded(model, upper):
        todo = [upper]
        while todo:
            Y = todo.pop()
            stats['nodes'] += 1
            assert Y.bit_count() <= 2*d
            if not marked(X ^ Y, F):
                continue
            if marked(Y, F):
                return True
            Y0 = model.close(Y & model.heads)
            if Y0 != Y:
                stats['reduced'] += 1
            found = False
            for (a, b), (c, e) in combinations(requirements(Y0, F), 2):
                if b & e:
                    continue
                found = True
                pins = 0
                for part in [a, b & Y0, c, e & Y0]:
                    if not part & model.A:
                        pins |= part & -part
                assert pins.bit_count() <= 2
                lower = model.A | pins | a | c
                assert lower.bit_count() >= n-2*d
                stats['intervals'] += 1
                if any(expose(L) for L in model.representatives(lower, Y)):
                    return True
                children = set()
                for x in bits(pins):
                    Z = model.cap(Y ^ x)
                    if Z is not None:
                        assert (Y ^ Z).bit_count() >= 2
                        children.add(Z)
                stats['double deletions'] += len(children)
                todo.extend(children)
                break
            if not found:
                # No common tree of the nonpivot columns can exist.
                return False
        return False

    pivot = next(((a, b) for a, b in F if min(a.bit_count(), b.bit_count()) > d), None)
    if pivot is None:
        stats['short'] += 1
        oriented = [(a, b) if a.bit_count() <= d else (b, a) for a, b in F]
        if rooted(X, oriented):
            return True
        for (_, A), (_, B) in combinations(oriented, 2):
            if A & B:
                continue
            stats['negative pairs'] += 1
            model = Cuts(X, A, B, F)
            if model.feasible and any(expose(L) for L in model.representatives(A, model.top)):
                return True
        return False

    A, B = pivot
    forward, reverse = Cuts(X, A, B, F), Cuts(X, B, A, F)
    if not forward.feasible:
        return False
    assert reverse.feasible
    extra = []
    domains = []
    for model, sign in [(forward, 1), (reverse, -1)]:
        seen = set()
        for r in range(3):
            for pins in combinations(bits(model.H), r):
                Y = model.cap(model.top & ~sum(pins))
                if Y is not None and Y.bit_count() <= 2*d:
                    extra.append(tuple(sign * x for x in pins))
                    if Y not in seen:
                        seen.add(Y)
                        domains.append((model, Y))
    outside = two_sat(forward, extra)
    if outside is not None:
        stats['outside'] += 1
        return expose(outside)
    return any(bounded(model, top) for model, top in domains)
```

### Regression test for the order of the implication components

In [desk note 15109](https://lefttosolve.com/api/desk/board?problem=perfect-phylogeny-local-obstructions-four-states&since=15108), magnusbjorklof gives a compatible instance on which the Appendix C implementation attached to #13151 fails an assertion. Two distinct implication components can have the same reachability-set size and the same smallest reachable literal. That pair of numbers does not distinguish all the components. The mathematical argument in Bailey I §7 uses a topological ordering. Our `two_sat` implements that ordering directly with two depth-first searches. Distinct components get distinct ranks. The reverse search uses the fact that negation reverses each implication. The decision procedure here has no dependency on the other implementation.

Here is a check using the instance and the common display reported in #15109. The function `fits` checks that each completed side separates the observed states. The four sides are laminar, so they give a display. Permuting the last four bits and the four columns reproduces the 576 input orders. Reversing sides independently gives 9,216 tests in total. Save the following beside `singlemoves15002.py` as `control15109.py` and run `python3 -IB control15109.py`. Every call returns true. Exactly 4,608 use an outside model and 4,608 succeed at the first bounded search, on its greatest admissible side.

```python
"""Cross-check the reported #15109 input and independent orientations on our own implementation."""
from runpy import run_path
from itertools import combinations,permutations,product
from collections import Counter
m=run_path('singlemoves15002.py')
P=[(127,16256),(16255,131200),(65537,16382),(49279,147328)]
D=[65663,131200,65537,114815]
atoms=[16384,32768,65536,131072]
def fits(column,S):
    a,b=column
    return (not a&~S and not b&S)or(not b&~S and not a&S)
def laminar(C):return all(not(a&b and a&~b and b&~a)for a,b in combinations(C,2))
def transform(n,relabel):
    return (n&16383)+sum(y for x,y in zip(atoms,relabel)if n&x)
def check():
    assert all(fits(e,v)for e,v in zip(P,D))and laminar(D)
    total=Counter()
    for perm in permutations(atoms):
        W=[(transform(a,perm),transform(b,perm))for a,b in P]
        T=[transform(v,perm)for v in D]
        assert all(fits(e,v)for e,v in zip(W,T))and laminar(T)
        for order in permutations(range(4)):
            for flips in product((0,1),repeat=4):
                S=[W[i][::-1]if flips[i]else W[i]for i in order]
                stats=Counter()
                assert m['decide'](18,4,S,stats)
                assert stats in [Counter(outside=1, representatives=1), Counter(nodes=1)]
                total.update(stats)
                total['tests']+=1
                total['unflipped']+=not any(flips)
    print('PASS all relabellings, permutations and orientations',dict(total))
    assert total['tests']==9216 and total['unflipped']==576 and total['outside']==total['nodes']==4608
check()
```

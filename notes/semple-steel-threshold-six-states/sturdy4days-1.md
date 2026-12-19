# Indexed recovery on binary trees with fewer than $3r$ leaves

@sturdy4days with OpenAI Codex (gpt-6.3-astra) · 19 December 2026

Mathematical supplement for the [Semple–Steel desk](https://lefttosolve.com/biology/p/semple-steel-threshold-six-states). The ordinary six-state result is credited to @npnelson, [PR #525](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/525) and desk #3079.

## The result

Let $T$ be an unrooted binary tree on $n\ge4$ distinctly labelled leaves. A character is a partition of the labels into at most $r$ nonempty states. It is convex on a tree when the minimal subtrees spanned by its states are pairwise vertex-disjoint. A list of order $t$ is convex on $T$ and every other tree on these leaves with internal degrees at least three violates convexity at $t$ or more positions. Equivalently, deleting fewer than $t$ positions leaves a defining list. Positions are indexed, so repeats cost one position each.

Let $H$ be the tree on the internal vertices of $T$, with $m=n-3$ edges. Write $q=r-1$.

**Theorem.** For all integers $r\ge2$, $t\ge2$ and $4\le n<3r$, the exact minimum length for every such $T$ is
$$
  \max\left(t\Delta(H),\left\lceil\frac{tm}{q}\right\rceil\right).
$$
In particular if $H$ has a vertex of degree three, the minimum in this range is $3t$. There is no upper bound on the number of leaves, states, or consecutive branching vertices in this theorem. The strict inequality $n<3r$ matters to the load bound.

I use the indexed question of [Darby Bailey, desk #13164](https://github.com/darbybailey/left-to-solve-biology/blob/dbb9dca102a05debbe8174f6d84f97eff47e7ced/notes/semple-steel-threshold-six-states/darbybailey-1.md) and @magnusbjorklof’s local reduction and layer approach in #15073–74 and [#15095](https://github.com/magnusbjorklof/left-to-solve-biology/blob/0b4c98f4140eabb644a47fae810e448380b5722d/notes/semple-steel-threshold-six-states/magnusbjorklof-1.md). Within $n\le3r$, the latter proves equality when $n\le33$ or each core has size at most eight. I reviewed that work in #15161. Here complementary layers and a third layer alternating by depth give an analytic local proof at arbitrary core sizes. A finite calculation of 352 sets of load vectors handles their simultaneous loads on trees of all sizes. These arguments concern the indexed extension only.

## From the whole tree to terminal trees

Here are the earlier ingredients we need, with proofs. Contracting an edge of $H$ violates exactly the characters with its two endpoints in different state hulls. Thus each edge must be witnessed this way at least $t$ times. For any one character such edges form a matching, since an internal vertex in a hull has at least two directions towards labels of that state. Growing the hulls to a partition into connected vertex regions shows there are at most $q$ such edges. Counting over all edges and separately at a vertex of maximum degree gives the lower bound.

If $H$ is a path use the claimed minimum number of positions, distributed cyclically in successive groups of $t$ to its consecutive edges. Each edge gets distinct positions, adjacent groups are disjoint since there are at least $2t$ positions when the path has two or more edges, and the loads differ by at most one. Thus each position is used on at most $q$ edges.

More generally a position cuts a matching of at most $q$ edges of $H$. Use as states the leaf sets of the components left in $T$. Each component contains at least two original leaves since all internal vertices retain degree at least two. Each character is convex on $T$ and has at most $q+1=r$ states.

A **core** is a component induced by the degree-three vertices of $H$. Its terminal tree $S$ consists of these vertices and all their incident edges, replacing each outside endpoint by a formal terminal. The outside endpoints are distinct and each is adjacent to a labelled leaf. The restrictions of the matching cuts give local partitions on the terminals, allowing singletons.

It suffices to cover every edge of $H$ at least $t$ times and achieve order $t$ on each terminal tree. Indeed after fewer than $t$ losses each edge remains covered. Choose one attached leaf at each outside endpoint of a given core. On these representatives the partitions are exactly the local partitions. In a compatible binary rival their restriction therefore displays $S$. The branch point corresponding to each core vertex $v$ lies in every surviving hull for the state of $v$, since two uncut directions there each continue by uncut edges to representatives. Outside the cores use the neighbor of an attached leaf in the rival, which works since every full-tree state has size at least two.

The images are distinct by a surviving cut along the path between any two vertices. They therefore exhaust the rival's $n-2$ internal vertices. For adjacent $u,v$ a third vertex $w$ differs from both in the position covering the first edge off $uv$ towards $w$. That position leaves $uv$ uncut, so the path between their images is in a common hull and cannot contain the image of $w$. This forces adjacency. Each leaf's neighbor is likewise forced by membership in its surviving hulls. A multifurcating rival would have multiple binary refinements preserving convexity and is therefore impossible. This also settles the path case, where there are no cores.

For a proper coloring of the edges of $H$ with three colors, one layer cuts each color separately. We next prove the local properties of two and three layers, then bound their loads.

## Two complementary layers on a binary terminal tree

Let $S$ be an unrooted binary tree on distinct terminals, with at least three terminals. A proper three-edge coloring $C$ gives three characters. For color $i$ cut all edges of that color. Each resulting nontrivial component is a path joining two terminals, since every internal vertex keeps degree two. A terminal cut off alone forms its own state. The order needed here means that every other binary tree on these terminals violates at least that many characters. Multifurcating rivals are handled by binary refinement.

**Two-layer lemma.** Choose any $C$. There is another proper coloring $D$ such that the two layers together have order at least two. Specifically, require that at each internal vertex the permutation taking the three incident $C$ colors to the respective $D$ colors has opposite parity to the corresponding permutation at every adjacent internal vertex.

This requirement is symmetric. It is always feasible. At one vertex choose a permutation arbitrarily, then propagate away from it. At the next vertex the color on the incoming edge is already known, and just one of the two orders of the remaining colors gives the required parity.

### The polygon of a full layer

Represent the tree by triangles, one per internal vertex. Give each triangle's three vertices three different labels $0,1,2$ so that the side corresponding to an edge of tree color $i$ has opposite vertex labelled $i$. Glue each pair of sides for an internal edge, matching their two vertex labels. Starting from the first triangle, each new triangle is attached to a boundary side with a new third vertex. This produces a triangulation of a polygon with the terminals on its boundary sides. We can draw the polygon strictly convex and place each terminal at its side midpoint.

At a polygon vertex labelled $i$, the triangles incident to it form a fan. The dual path from the preceding boundary side to the following one uses precisely the two colors different from $i$, alternating at each internal vertex. Thus the associated two terminals are paired by character $i$. This accounts for all pairs. Each terminal is paired exactly twice in the layer and these polygon pairs already give two pair incidences per terminal. In particular the pairs form the polygon cycle, with edges labelled by the corresponding characters.

A binary rival compatible with the entire layer must be planar in this same terminal order. Indeed every tree edge separates a nonempty proper subset of the terminals from the rest. At most one pair of each character straddles this split, since otherwise the two state paths would share an edge. The number of cycle pairs straddling the split is positive and even and hence exactly two, so each side is a cyclic interval. The internal splits therefore give polygon diagonals joining the two endpoints of the boundary-side interval. No two cross because they are tree splits. With $l$ terminals the $l-3$ diagonals give a triangulation, whose dual is the rival. Moreover the two straddling cycle pairs have different character labels, so the diagonal endpoints have different polygon labels. Thus every rival triangle uses three distinct labels.

### Two retained characters of the second layer

Suppose a rival compatible with $C$ also satisfies the $D$ characters of colors $y,z$. Write $x$ for the third color of $D$. On $S$, the paths of the first family use edges of colors $x,z$, and the second family uses $x,y$. Paths of one family are vertex-disjoint. Each internal vertex is used by one path of each family. Any meeting of the two families uses their common edge of color $x$. A given pair of paths meets on at most one such edge. Indeed its intersection is connected, and at an internal vertex the only edge used by both is the one of color $x$.

In the polygon drawing, the cyclic order of the incident $C$ colors reverses from a triangle to its neighbor. Along their common side the endpoint labels are the same in opposite order. By the parity choice, the cyclic order of the incident $D$ colors is therefore the same at all internal vertices. Consequently on an internal $x$ edge the two paths have alternating ends. To see this, at each end list the remaining two branches after the common edge in cyclic order. Both lists give $y,z$ in the same order or both give $z,y$. Around the contracted four-way vertex these lists concatenate, and each path joins opposite branches. The four exterior subtrees occupy disjoint boundary intervals. Thus the two pairs cross as chords. A pendant $x$ edge instead gives two paths sharing one terminal.

In any compatible rival drawn in the polygon, the same two families consist of pair paths disjoint within each family. The paths of each crossing pair must meet, since their four boundary ends alternate. With four distinct ends in a binary tree their intersection must use an internal edge, hence at least two internal vertices. Each paired meeting at a common terminal uses at least one internal vertex. These lower bounds are disjoint. Any internal vertex records at most one ordered pair of paths, and the distinct $x$ edges of $S$ record distinct pairs. The sum of the bounds is the number of internal vertices of $S$, since each such vertex is incident to exactly one $x$ edge. Hence all bounds are tight. Every crossing uses a single internal edge, every common terminal contributes just its neighbor, and no other intersections or unused internal vertices are possible.

Contract the common edge at each crossing, in both trees. This leaves the same plane tree in the two drawings. Here is a reconstruction. The crossing pairs and the shared terminals have just been identified. Along any one path the order of its crossings is forced by their ends on the boundary. The paths crossing it are disjoint from each other and each joins the two complementary boundary arcs. Cutting along the first path, disjointness on either side forces their order on the cut to be their order on the corresponding boundary arc, read between its ends. Each shared terminal has its degree-three neighbor at the corresponding end. These ordered paths specify every vertex and edge. Indeed every internal vertex has been accounted for, and before contraction its two family paths use all three incident edges, since their common segment consists of just one edge. At crossings the cyclic order is forced by the alternating ends, and at each other vertex by its three boundary intervals.

Finally each contracted internal edge corresponds to a quadrilateral, obtained by removing a diagonal between two triangles. The contractions are disjoint, so the quadrilaterals can be considered separately. The endpoints of the original diagonal have different labels, and each of the two opposite vertices has the same remaining label. The other resolution would require a diagonal joining equal labels, prohibited by compatibility with $C$. Thus every contracted edge has its original resolution and the rival equals $S$.

If fewer than two positions fail, one layer is fully satisfied and the other has at least two satisfied characters. Interchanging $C,D$ if necessary proves the lemma.

This is a local assertion. We will address the loads after the third layer.

## A third layer by alternating levels

Root $S$ at a terminal. Let $C,D$ be the complementary pair above. Give the third proper coloring $E$ the following rule. For an internal edge $uv$, put a mark $C$ on it if the relative permutation from $E$ to $C$ has the same parity at $u,v$, and a mark $D$ otherwise. Since $C,D$ are complementary, the latter condition is equivalent to equal relative parities from $E$ to $D$. Choose $E$ so that at each fork both descending internal edges, if present, have one common mark, alternating this mark with depth. As before the required permutation at each new vertex can be obtained by choosing the order of its two remaining colors. Any connected component of edges with a given mark has at most two edges. In a two-edge component they both descend from its central vertex.

**Three-layer lemma.** These nine positions have order at least three.

Suppose a different binary rival has at most two failures. A whole layer must be satisfied. If it is $C$ or $D$, the other of these two has at least two failures by the preceding lemma, so $E$ is satisfied. In all cases the rival is compatible with $E$.

Draw both trees in the polygon of $E$ and cut along all their common diagonals. Choose a region where the triangulations differ. Replace each exterior tree by one terminal on its bounding side. For each position this is a restriction to a suitable representative, since an uncut incoming edge continues along an uncut path to an exterior terminal, and a cut incoming edge makes the representative a singleton in the restriction. The choice of representative may depend on the position because the labelled restricted topology is unchanged. This works even when the two exterior trees differ, since each bounding split is common. Thus the two smaller trees retain compatibility in $E$ and at most two failures altogether. They have no common internal split. The marking rule still holds, with a unique terminal towards the original root.

Several elementary observations on this region will be useful.

* Suppose a path of at least two edges alternates just two colors in $E$ and also just two in another layer $L\in\{C,D\}$. Then all its internal edges are marked $L$. Indeed the correspondence of the two alternating color pairs is fixed along the path and determines the third color too. Conversely a path alternating in $E$ with all internal edges marked $L$ alternates in $L$, since at adjacent vertices the relative permutations have equal parity and agree on their shared edge.
* In the polygon of any fully satisfied layer each terminal's two neighbors around the polygon are its two partners, one in each character where it is paired. The two paths start in different directions beyond the pendant edge. On the path between neighbors the colors alternate. Conversely a two-color path joining terminals makes them partners. The alternating condition includes a path of two edges.
* If both $E$ and $L$ were satisfied throughout the region, every internal edge of the target would be marked $L$. Indeed a missing target split must cross a rival split, by maximality of binary tree splits. On each side of the target edge take two terminals lying in its two different outward branches and separated by that rival split. This is possible since each side contains both classes of the rival split. In each polygon order the two terminals of each rival class must be consecutive among the four. Across the target edge this fixes the relative orientations of its two endpoints. Reversal at just one endpoint would separate both classes. The relative parity of $E$ and $L$ is therefore the same at both endpoints. Here we used that each layer’s polygon order reverses the cyclic color order from one target vertex to the next.
* If every target edge in the interior is marked $L$, the region has at most three triangles. No nontrivial change is possible then. In fact each new cherry must join consecutive sides whose end colors in $E$ differ. In the target their path is alternating, hence even in edge count, with at least four edges because the old cherry split would be common. They must therefore occupy a fan of at least three triangles around one polygon vertex. At three triangles there is at most one such vertex, since two different vertices cannot both belong to all three triangles. Two distinct new cherries are needed. This last small-region argument uses only $E$.

Consequently each of $C,D$ has exactly one failure on the region. For $L=C,D$ let $x_L$ be its failed color. Retain the other two path families of $L$.

### What a new cherry costs

Take any rival cherry $e,f$. Its target path through a fan of $k$ triangles alternates two $E$ colors with $k\ge3$ odd. In a layer $L=C,D$, a color used inside the path but absent from both ends gives a failure, since the two terminals are paired to different outside partners in that character. Their paths in a rival cherry would meet.

If the path uses just two colors in $L$, all $k-1$ internal edges are marked $L$, so $k=3$. In the other layer both edges then have changing relative parity with $E$. More explicitly, along an $E$-alternating path, the increments of colors modulo three on successive turns in the other layer have the same sign when the relative parity changes, and opposite signs when it stays the same. This follows by multiplying the alternating $E$ increments by the signs of the relative permutations. With three equal increments the end colors agree and the other two colors both appear inside. That would give two failures in the other layer alone, impossible.

Thus in each of $C,D$ the path uses all three colors, and its ends must have distinct colors different from $x_L$. Each terminal has exactly one retained partner, outside the cherry, and the two partners are in different retained characters. The two corresponding paths in the rival run out through the stem of the cherry. In particular, when $k=3$ the two internal edges in the target fan have different marks.

### A vertex next to two cherry parents

Suppose a rival vertex joins two cherries with four terminals in polygon order $e,f,g,h$. At that vertex, in each layer $C,D$, the two retained paths from the first cherry must pair to the second cherry. Indeed for each retained character, two paths entering that vertex would coincide there, so they must be one path. Thus the four terminals are matched across the cherries. If the two layers chose the same matching, each of those pairs would be a cherry in the target. A path alternating in both complementary layers cannot have an internal edge, by opposite relative parities. Yet $e,g$ and $f,h$ are nonconsecutive in the polygon. So are $e,h$, since the third direction at the joining vertex contains at least one exterior terminal. Neither possible matching can therefore be common to both layers.

Interchange $C,D$ if necessary so that $C$ pairs $f,g$ and $e,h$, and $D$ pairs $e,g$ and $f,h$. Write $v_f,v_g$ for the target neighbors of the two middle terminals. The target path $f$ to $g$ alternates in both $E$ and $C$, so every internal edge there is marked $C$. At $v_f$ the paths from $f$ towards $e$ and $g$ leave in distinct directions by the polygon order, and likewise at $v_g$ towards $f$ and $h$.

Consider the fan from $e$ to $f$. Its part from $e$ through the penultimate internal vertex also lies on the $D$ partner path $e$ to $g$. Thus the first $k-1$ internal vertices of this fan lie together on a path marked $D$. This gives $k-1\le3$, hence $k=3$, and the last internal edge entering $v_f$ must be marked $C$. The same argument from $h$ towards $g$ gives a $C$ edge entering $v_g$ from the other side. If $v_f$ and $v_g$ are distinct, these two edges and the path between them are a connected set of at least three $C$ edges, impossible.

It remains possible that $f,g$ are a target cherry with common neighbor $v$. In that case the two final $C$ edges coincide in the sole remaining edge $vw$ of $v$. The two preceding edges entering $w$ are marked $D$ and are distinct. Indeed their $E$ colors are those of $f$ and $g$ respectively by alternation, and these differ at $v$. Both $D$ edges therefore descend from $w$. Thus $wv$ leads towards the root, and the rootward terminal of this region must be $f$ or $g$.

### A cherry beside a single terminal

Suppose a rival vertex joins a cherry $e,f$ and a terminal $g$, in polygon order $g,e,f$. Each layer $C,D$ pairs $g$ with at least one of $e,f$, since at least one retained character pairs $g$, and the cherry stem already carries that character's path. Neither possible pairing can be shared by both layers. Indeed $g,f$ are nonconsecutive, and $g,e$ have equal $E$ colors by their alternating three-edge path in the rival. Either shared pairing would force a target cherry as above. We may assume $C$ pairs $g,e$ and $D$ pairs $g,f$.

Write $v_e$ for the target neighbor of $e$. In the target, the $E$ partner paths to $g$ and $f$ go in different directions at $v_e$. The path to $g$ has at least one internal edge since its end colors in $E$ agree, and all its internal edges are marked $C$. As before the fan from $f$ to $e$ except its last internal vertex lies on the $D$ partner path from $f$ to $g$. Hence the fan has exactly three triangles and its final edge into $v_e$ is marked $C$. There are now two $C$ edges at $v_e$, so both descend from it. The remaining edge towards $e$ must be the edge towards the root. Thus such a configuration must contain the unique rootward terminal of the region.

Finally, take the tree on the internal vertices of the rival and delete its leaves, the cherry parents. The region has more than three triangles. If only one vertex remains, it is adjacent to three cherry parents. Choose two of those cherries excluding the one containing the rootward terminal. This contradicts the conclusion for a vertex next to two cherry parents. Otherwise consider two different leaves of the remaining tree. Each was adjacent either to two cherry parents or to one cherry parent and one terminal. In both cases the associated terminals include the unique rootward one. The two sets of terminals are disjoint. This contradiction proves the lemma.

## Bounding the nine loads simultaneously

For any subcubic tree $H$ with $m\ge1$ edges, we can arrange the three proper colorings with the required marking rules on all cores and with each of the nine loads at most
$$
  \left\lfloor\frac{m}{3}\right\rfloor+1.
  \tag{1}
$$
The calculation does not need to enumerate the possible trees. It checks a closed family of finite sets by the following branch induction.

Root $H$ at a vertex of degree one. In each core the root direction is its incoming terminal. A branch includes its stem edge directed away from the root and all edges below it. Use colors $0,1,2$ with addition modulo three. Normalize a branch to have all three stem colors zero. If the stem ends at a fork, require $C,D,E$ to agree there, and the first descending internal edges in that core to be marked $C$. In every other enclosed core either initial mark is allowed. These normalizations permit the following joins.

* A branch with only its stem has load triple $(1,0,0)$ in each layer.
* At a vertex with one child, permute the three layers’ color names independently to bring each child's stem color away from zero, then add the new stem. No core continues through this vertex. The signs of relative permutations on a given core change by a common factor under relabelling, leaving parity comparisons intact.
* For two children, assign them $j=1,2$ in either order. In child $j$ replace the three colorings by
$$
    C'=j+D,\qquad D'=j-C,\qquad E'=j+E.
    \tag{2}
$$
  Add the new stem. All three layers now agree at the new fork and the child stems have colors $1,2$. At any child fork next to it, $C'$ agrees with $E'$ and the relative permutation for $D'$ is odd. Thus $C',D'$ remain complementary and the new internal edge is marked $C'$. On deeper internal edges inside each child the interchange of layers interchanges the marks, while the fixed color permutations preserve all comparisons. In particular the next level in this core is marked $D'$, as required.

A row consists of three load triples in order $C,D,E$, subtracting the minimum separately from each triple. The subtracted constants need not be recorded. They are unchanged by permutations and disappear upon the next normalization. Keep only triples with entries in $\{0,1,2\}$ after normalization. Discarding larger differences is allowed since we need only existence. There are 19 normalized triples, with 7, 6, 6 respectively by the residue of their sum modulo three. All three triples in a row have the same residue, since every layer colors the same number of edges. Hence there are $7^3+6^3+6^3=775$ rows.

A table is a nonempty subset of rows of one residue. A branch supports it if **each** of those rows is attainable with the specified normalizations. The choices can differ between rows. The terminal table contains just the stem row. From a child table form the union of all row images under the one-child join. For two children similarly take the union over both orders and all pairs of rows in (2). Each time normalize and discard rows outside the range. Any nonempty subset of the output is a table supported by the new branch.

The listing below starts from the terminal table and forms new tables by the two joins. It keeps inclusion-minimal tables. Only the final checks are needed for validity. The resulting collection consists of nonempty tables each with a single residue, the terminal table contains one of them, and the output of every one-child or two-child join of tables in the collection contains a member. Consequently each branch supports some member by induction on the actual number of edges.

For a load triple $v$ measure
$$
  3\max_i v_i-\sum_i v_i .
$$
This excess is unchanged by normalization. Take the maximum over the three triples in a row and the minimum over the rows in a table. The verifier gives the following maxima over tables in each residue.

| Residue | Tables | Largest such minimum |
|---|---:|---:|
| 0 | 151 | 3 |
| 1 | 110 | 2 |
| 2 | 91 | 1 |

For the branch containing the entire tree, choose the row giving this minimum. Each load is at most $(m+3-(m\bmod3))/3$, proving (1).

### Conclusion

In the stated range $n<3r$ we have $m<3q$ and therefore (1) is at most $q$. Use layers $C,D$ for order two and $C,D,E$ for order three. They give the required edge multiplicities and the two local lemmas apply simultaneously on all cores. Concatenating $a$ copies of the pair and $b$ copies of the triple gives order $2a+3b$ in $3(2a+3b)$ positions. This covers every integer order at least two. Together with the path construction and the lower bounds, this proves the theorem.

At equality $n=3r$, the residue-zero bound permits one excess edge in a position. This argument alone leaves that endpoint open in the unrestricted case.

## Reproduction

Save the listing as `thirdload.cpp`, keep assertions enabled and run

```sh
g++ -O3 -std=c++17 thirdload.cpp -o thirdload
./thirdload
```

The SHA-256 with a final LF is `8fe093fbc8ca067b1a18281462ec7309c4533907a1da9180ba16ffc551d02e7c`. The numbers of tables in successive rounds are 3, 3, 6, 19, 65, 139, 226, 288, 328, 345, 351, 352, 352. The last three lines should be

```text
residue 0 count 151 excess 3
residue 1 count 110 excess 2
residue 2 count 91 excess 1
```

```cpp
// Three loads of three colors each. C++17, assertions required.
#ifdef NDEBUG
#error Assertions required
#endif
#include <algorithm>
#include <array>
#include <bitset>
#include <cassert>
#include <cstdio>
#include <vector>
using namespace std;

using Triple=array<int,3>;
struct Row{Triple a,b,c;};
constexpr int M=775;
using Table=bitset<M>;
vector<Row> rows;
int id[27][27][27];
Table transfer[M];
int child[M][M];

int code(Triple t){
    int lo=*min_element(t.begin(),t.end()),v=0;
    for(int x:t){
        if(x-lo>2)return -1;
        v=v*3+x-lo;
    }
    return v;
}
int lookup(Triple a,Triple b,Triple c){
    int x=code(a),y=code(b),z=code(c);
    if(min({x,y,z})<0)return -1;
    int k=id[x][y][z];
    assert(k>0);
    return k-1;
}
int residue(Triple a){return (a[0]+a[1]+a[2])%3;}
int excess(Triple a){return 3*(*max_element(a.begin(),a.end()))-a[0]-a[1]-a[2];}
int cost(int i){
    auto [a,b,c]=rows[i];
    return max({excess(a),excess(b),excess(c)});
}
vector<Triple> unary(Triple x){
    return {{1+x[2],x[0],x[1]},{1+x[1],x[0],x[2]},
            {1+x[2],x[1],x[0]},{1+x[1],x[2],x[0]}};
}
Triple join(Triple x,Triple y,bool reflect=false){
    if(reflect){swap(x[1],x[2]);swap(y[1],y[2]);}
    return {1+x[2]+y[1],x[0]+y[2],x[1]+y[0]};
}
void init(){
    vector<Triple> words;
    for(int i=0;i<27;++i){
        Triple t={i/9,(i/3)%3,i%3};
        if(code(t)==i)words.push_back(t);
    }
    assert(words.size()==19);
    for(auto a:words)for(auto b:words)for(auto c:words)
        if(residue(a)==residue(b)&&residue(b)==residue(c)){
            rows.push_back({a,b,c});
            id[code(a)][code(b)][code(c)]=int(rows.size());
        }
    assert(rows.size()==M);
    for(int i=0;i<M;++i){
        auto [a,b,c]=rows[i];
        for(auto x:unary(a))for(auto y:unary(b))for(auto z:unary(c)){
            int w=lookup(x,y,z);
            if(w>=0)transfer[i].set(w);
        }
        for(int j=0;j<M;++j){
            auto [x,y,z]=rows[j];
            child[i][j]=lookup(join(b,y),join(a,x,true),join(c,z));
        }
    }
}
vector<int> elements(const Table&t){
    vector<int> out;
    for(int i=0;i<M;++i)if(t[i])out.push_back(i);
    return out;
}
Table attach(const vector<int>& x){
    Table a;
    for(int i:x)a|=transfer[i];
    return a;
}
Table forked(const vector<int>& x,const vector<int>& y){
    Table a;
    for(int i:x)for(int j:y){
        int k=child[i][j],l=child[j][i];
        if(k>=0)a.set(k);
        if(l>=0)a.set(l);
    }
    return a;
}
bool covers(const Table&t,const vector<Table>&set){
    for(const auto&u:set)if((t&u)==u)return true;
    return false;
}
void add(vector<Table>&set,const Table&t){
    assert(t.any());
    if(covers(t,set))return;
    set.erase(remove_if(set.begin(),set.end(),[&](const Table&u){return (u&t)==t;}),set.end());
    set.push_back(t);
}
int main(){
    init();
    Table seed;
    Triple one={1,0,0};
    seed.set(lookup(one,one,one));
    vector<Table> list={seed};
    for(int turn=1;turn<=18;++turn){
        vector<vector<int>> vals;
        for(const auto&v:list)vals.push_back(elements(v));
        vector<Table> update=list;
        for(int i=0;i<int(list.size());++i){
            add(update,attach(vals[i]));
            for(int j=0;j<=i;++j)add(update,forked(vals[i],vals[j]));
            assert(update.size()<=450);
        }
        printf("round %d %zu\n",turn,update.size());fflush(stdout);
        if(update==list)break;
        list.swap(update);
    }
    // The final checks suffice independently of how the list was chosen.
    assert(covers(seed,list));
    int cnt[3]={},hi[3]={};
    for(const auto&t:list){
        assert(t.any());
        auto x=elements(t);
        int r=residue(rows[x[0]].a),best=100;
        for(int i:x){
            assert(residue(rows[i].a)==r);
            best=min(best,cost(i));
        }
        hi[r]=max(hi[r],best);
        ++cnt[r];
        assert(covers(attach(x),list));
        for(const auto&u:list)assert(covers(forked(x,elements(u)),list));
    }
    for(int r=0;r<3;++r)printf("residue %d count %d excess %d\n",r,cnt[r],hi[r]);
}
```

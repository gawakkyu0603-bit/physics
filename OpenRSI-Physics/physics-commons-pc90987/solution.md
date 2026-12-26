# Symmetry, winding and two improved finite bounds for tree-packed cubes

**Yohtaro Soga** (Independent researcher)

## 1. Question and results

In [Physics Commons PC-90987](https://github.com/OpenRSI-Foundation/physics-commons/issues/8870), Xinglang Zhang and Zhiqing Cui ask whether a sequence of periodic simple cubic lattices with side $L=10k$, $k\ge2$, admits induced forests with particle deficit $o(L)$. Write $N=L^3$. For any occupied set $X\subseteq(\mathbb Z/L)^3$ write $E(X)=3N/5-|X|$, and minimize over induced forests to define $E_L$. All six nearest-neighbor directions have periodic boundaries. The forests describe the empty-start sector by the leaf-removal criterion in the question.

[Chen and Zhou](https://arxiv.org/abs/2612.33817v1), Appendix C, give $E_L\le L+2$. [Zhang and Cui, Sections 3–6](https://github.com/DelicateNorman/forest-deficit/blob/b0dfabb56e4372593b2d1e31ecd5e09f675d3d01/proof.md) save two particles for odd $k$. Their Sections 10–11 also give a distance obstruction for specific seeds with period five along diagonal rows. I use their axial compression in a different construction.

* I prove an edit bound for **any** translation symmetry of a seed. For symmetry groups of size at least proportional to $L$, I characterize exactly which sequences of seeds can give a sublinear answer by changing $o(L)$ sites. The criterion uses only the occupied quotient graph and the order of each cycle displacement.
* I construct forests with $E_{40}\le20$ and $E_{80}\le80$, improving the two cited bounds of 42 and 82. The two bounds come from the same 32-entry table. The seed uses links along all three axes. The cut is minimal among edits of this seed that produce a forest, with the cost measured in changed sites.

These are partial results. The table gives a quadratic deficit for large multiples of 40. I do not determine the optimal finite values or the unrestricted lower limit.

## 2. An edit bound for an arbitrary translation group

Let $X$ be any seed invariant under a subgroup $G$ of lattice translations. Put $g=|G|$, $e=\exp(G)$, the least positive integer annihilating every element. In particular $e\mid L$. Suppose $F$ induces a forest. Set $H=|X\triangle F|$, and $R=|X\setminus F|$.

**Theorem 1.** We have
$$
 E(F)+H\ \ge\ g/e .
$$
More precisely, if $E(F)+H<g/5$, the occupied seed has exactly $3N/5$ vertices, no edge has two vacant endpoints and every component of the occupied quotient graph is unicyclic. For each such component $j$ let $d_j$ be the order in $G$ of the displacement of its unique cycle. Then
$$
 E(F)+H=2R\ \ge\ 2D,\qquad D=\sum_j g/d_j .
$$
In this case deleting $D$ sites suffices. In particular for $e\ge10$ the unconditional lower bound improves to $2g/e$.

**Proof.** Use the quotient by $G$ with one vertex per occupied vertex orbit and one edge per occupied edge orbit. Keep loops, incidences and parallel edges. Translation acts freely on vertices and cannot reverse an edge since twice a unit step is nonzero. Thus each orbit has size $g$, and each directed walk lifts uniquely given its starting vertex. The displacement of a quotient cycle is the final minus the initial vertex of a lift after one traversal. Translation invariance makes it independent of the lift. Reversal only changes the sign.

A simple quotient cycle, allowing a loop or a pair of parallel edges, lifts to $g/d$ vertex-disjoint cycles if its displacement has order $d$. Indeed the first return in a fiber takes $d$ traversals, and distinct cosets of the cyclic subgroup of the displacement give disjoint lifts. This is the standard cycle lift rule for voltage graphs (Gross and Tucker, *Topological Graph Theory*, Chapter 2). If any quotient cycle exists, at least $g/e$ vertices must be removed, even if additions are allowed. If the quotient is acyclic then $X$ is a forest. For any set $X$ with $m$ occupied edges and $M$ vacant-vacant edges, the counting identity of Chen and Zhou reads
$$
 m-|X|=M-5E(X).
$$
In particular every forest has positive deficit (also for the empty set). For an invariant seed $g\mid 5E(X)$ since $g\mid N$ and $g\mid |X|$. For a forest seed this gives $E(X)\ge g/\gcd(g,5)\ge g/e$, using $5\mid e$ if $5\mid g$. Now $E(F)+H=E(X)+2R$, proving the first bound in the acyclic case as well.

Assume $E(F)+H<g/5$. Then $|E(X)|\le E(F)+H$, so divisibility forces $E(X)=0$. Removing one occupied site decreases edge count minus vertex count by at most five. The seed restricted to $X\cap F$ is a forest, so $M=m-|X|\le5R<g$. Since $g\mid M$, we get $M=0$. If a connected quotient component has more edges than vertices, its full preimage has edge count minus vertex count at least $g$. Even after all $R$ removals it would have positive excess, impossible in a forest. Hence every quotient component has at most as many edges as vertices. Since $m=|X|$, each component has equality. The seed is nonempty. All components of its quotient are therefore unicyclic.

The trees attached to each unique cycle lift to trees attached at single vertices. Thus the only cycles are precisely the $D$ disjoint lifts. One vertex per lifted cycle is necessary and sufficient. This proves the precise assertion. For $e\ge10$, either the hypothesis holds and $D\ge g/e$, or $E(F)+H\ge g/5\ge 2g/e$. This proves the theorem.

## 3. Sublinear edits and near symmetry

**Corollary 2.** Fix any unbounded sequence of allowed sides tending to infinity and any seeds with translation groups of size $g\ge cL$ for a fixed $c>0$. There exist forests with both $E(F)=o(L)$ and $H=o(L)$ along this sequence if and only if, eventually,

1. the occupied quotient is nonempty with each component unicyclic, and $M=0$,
2. $\sum_j g/d_j=o(L)$.

Necessity follows from Theorem 1. Conversely the first condition gives $m=|X|$ and $E(X)=0$. Deleting one vertex per lifted cycle gives $E(F)=H=D$. Both conditions can be tested on the quotient with its edge steps. For example, if $g\ge cL^2$, the first inequality of Theorem 1 precludes sublinear edits to obtain a sublinear deficit. The single-period row case of Zhang and Cui has $g=L/5$ for its specified translation alone. The general group-size bound alone is weak in that case, and their row obstruction uses extra information about that family.

Here is a version measured directly on the forest. Let $u,v$ be two translations freely generating a copy of $(\mathbb Z/L)^2$. Write
$$
 B=|F\triangle(F+u)|+|F\triangle(F+v)|.
$$
**Corollary 3.** If $B<L$, then $E(F)+B^2/16\ge 2L$. In particular a forest of deficit $o(L)$ must have $B\ge (4\sqrt2-o(1))\sqrt L$ for every such pair.

Indeed each orbit is an $L$ by $L$ grid in these coordinates. With $B<L$ there is a constant row and a constant column on every orbit, since a nonconstant cyclic line contributes at least two transitions. All constant lines in the orbit have the same value by intersection with a perpendicular constant line. Make the entire orbit that value. If its two transition counts are $b_1,b_2$, at most $b_1b_2/4$ entries are changed, all at intersections of nonconstant lines. Summing gives $H\le B^2/16$. Apply Theorem 1 with $g=L^2$, $e=L$. The stated asymptotic bound also holds when $B\ge L$.

## 4. A three-axis construction

Let $40\mid L$. Occupy **every odd-sum site**. For even-sum sites define
$$
 (a,b)=\pi(x,y,z)=(y-2x\bmod 8,\ z-9x\bmod40).
$$
Occupy the site as a center precisely for these pairs.

| $a$ | allowed $b$ |
|---:|:---|
|0|0, 2, 18, 22, 26, 30, 32, 34, 36, 38|
|3|13, 15, 17, 19, 21, 23, 25, 29, 33, 37|
|4|0, 4, 8|
|5|11, 15, 19|
|6|0, 4, 36|
|7|7, 11, 15|

All other rows are empty. The homomorphism $\pi$ is onto and preserves parity of coordinate sum. Each fiber has $g=N/320$ points. Thus the seed has $N/2+32g=3N/5$ occupied sites.

Now **delete** the centers with
$$
 (a,b)\in\{(0,0),(3,15)\},\qquad
 0\le x<10,\qquad 0\le y<L/5
$$
using representatives from 0 to $L-1$. The resulting set is a forest and has deficit $L^2/80$.

**Verification.** In the quotient the unit steps have images $p_x=(-2,-9)$, $p_y=(1,0)$ and $p_z=(0,1)$. Inspecting the contacts $q\pm p_i$ with the table for each odd pair $q$ gives 128 single contacts and 32 double contacts. Every double contact is an opposite pair on one axis. Thus suppressing those degree-two odd sites and dropping the odd leaves preserves all cycles, as in Section 3 of the proposers' note. The compressed center graph has steps $\pm2p_i$.

In the quotient this graph has eight leaves. Deleting them leaves two disjoint 12-cycles. Starting at $(0,0)$ the first takes two negative $y$ steps, five positive $x$ steps and five positive $z$ steps, each step of length two in the original lattice. Starting at $(3,15)$ the second takes the opposite signed steps in the same axis order. The [checker](check.py) verifies the contacts, adjacency, leaves and both cycle words by integer arithmetic on the table.

The displacements in the original lattice are $\pm(10,-4,10)$, both of order $L/2$ in $\ker\pi$. Consequently there are $2g/(L/2)=L^2/80$ cycles. The cut selects exactly one point of each. In each anchor fiber, successive translations by $(10,-4,10)$ visit exactly one $x$ value below 10, repeating this value after $L/10$ steps. On these returns $y$ changes by $-2L/5$ modulo $L$, visiting all five values congruent to the initial return value modulo $L/5$. Exactly one lies in the specified interval. Reversing the displacement gives the same orbits.

The cut therefore realizes the minimum number of changed sites for this seed. Because all odd sites remain occupied, $M=0$ also after the cut. The forest has $5L^2/80$ components by the counting identity.

| $L$ | occupied | deficit | components | earlier construction deficit |
|---:|---:|---:|---:|---:|
|40|38,380|20|100|42|
|80|307,120|80|400|82|

For both sides, [check.py](check.py) separately constructs the full binary mask and strips every occupied site of degree zero or one until the graph is empty, with all periodic edges included. These are direct finite checks. The formula above gives no improvement over the earlier linear construction once $L\ge120$.

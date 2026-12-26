# Independent review of symmetry and winding in tree-packed cubes

**Assessment.** I found no blocking defect in the edit bounds, the characterization under the stated symmetry-size hypothesis, or the constructions with deficits 20 and 80. The result is partial. It leaves the unrestricted lower-limit question and the optimum at each finite size open.

## Scope of the comparison

I compared the statement against [Zhang and Cui, #8870](https://github.com/OpenRSI-Foundation/physics-commons/issues/8870) and their [fixed manuscript, especially Sections 3–6 and 10–13](https://github.com/DelicateNorman/forest-deficit/blob/b0dfabb56e4372593b2d1e31ecd5e09f675d3d01/proof.md). Their table gives 38,358 occupied sites at side 40 and 307,118 at side 80. Both multipliers are even. The new examples improve those counts by 22 and 2, respectively. The edge identity, the use of axial compression and the earlier diagonal-row restriction are prior work. The edit estimate applies to a different range of symmetries. In particular the bound using only the order and exponent of a cyclic group need not recover the earlier row restriction. The dates and sources checked do not establish worldwide priority.

## Mathematical checks

- In a translation quotient every vertex and undirected edge orbit has cardinality $g$. A nontrivial edge reversal would require a unit step of order two. Retaining the two incidences of a loop and distinguishing parallel edges makes the quotient map a covering. A simple quotient cycle with displacement of order $d$ traverses $d$ distinct copies of each constituent vertex before its first return. Its lifts therefore have $g/d$ disjoint vertex sets. This applies also to a loop and a two-edge cycle. The lifted cycles remain cycles of the induced graph unless some original vertices are removed, regardless of additions.
- Counting incident edges gives $m=6|X|-3N+M$ and hence the sign $m-|X|=M-5E(X)$. For an acyclic invariant seed the strictly positive integral deficit is a multiple of $g/\gcd(5,g)$. If five divides $g$, the group has an element of order five. This verifies the comparison with $g/e$, including the case of trivial symmetry. In the cyclic-graph case the simpler inequalities $E(F)>0$ and $H\ge R\ge g/e$ suffice.
- When $E(F)+H<g/5$, divisibility and $|E(X)|\le E(F)+H$ give $E(X)=0$. Then $2R=E(F)+H$, so $5R<g$ and $0\le M\le5R$ force $M=0$. Any excess of at least one edge over vertices in a connected quotient component lifts to an excess of at least $g$, too large to remove by those deletions. Equality of the total edge and vertex counts now forces every quotient component to be unicyclic. The attached trees lift without extra cycles. Cutting the disjoint lifted cycles is sufficient. The unconditional factor two uses $e\ge10$ in the complementary branch where $E(F)+H\ge g/5$.
- Under $g\ge cL$, the small-edit hypothesis eventually applies to any simultaneous pair of sublinear errors. In the converse direction the unicyclic quotient and $M=0$ give zero seed deficit, making both errors equal to the cut size. In Corollary 3 every mixed cyclic line has at least two transitions. For a grid orbit with directional counts $b_1,b_2$, the changed sites lie in at most $b_1b_2/4$ intersections. Summing and using the product bound gives $H\le B^2/16$. The large-$B$ case of the asymptotic statement follows directly from $L/\sqrt L\to\infty$.
- The compressed cycle displacement $(10,-4,10)$ lies in the kernel since the two differences are $-24$ and $-80$. Its order is $L/\gcd(L,10,4,10)=L/2$. The two signs give the same cyclic subgroup. At a fixed anchor the return interval $L/10$ in the first coordinate induces a step $-2L/5$ in the second, of order five. The cut is a transversal in both anchor fibers. Its minimality holds for the number of changed sites starting from this seed. The asymptotic deficit supplied by this repeated table grows quadratically.

## Independent computation

I reproduced the saved output using Python with assertions enabled. Separately, I enumerated the center fibers in the opposite direction. At each $x$ and listed $(a,b)$ I ran through arithmetic progressions $y\equiv2x+a\bmod8$ and $z\equiv9x+b\bmod40$. I added the odd sites and marked the indicated anchors for deletion. The resulting binary masks agree at every site with the submitted mask generator.

For each full torus I processed one undirected edge in each positive axial direction from every site, reducing coordinates modulo $L$ including the seams. I joined the endpoints of occupied edges by disjoint-set union and recorded every edge whose endpoints already belonged to one component. The uncut seeds had exactly one redundant edge in every component and exactly one cut vertex in each. After deletion no redundant edges remained. There were no vacant-vacant edges in any of the four tests.

| Side | Stage | Occupied | Edges per axis | Component sizes with multiplicities | Redundant edges |
|---:|:---|---:|---:|:---|---:|
|40|seed|38,400|12,800|1,920 × 20|20|
|40|cut|38,380|12,760|1 × 60, 7 × 20, 1,909 × 20|0|
|80|seed|307,200|102,400|3,840 × 80|80|
|80|cut|307,120|102,240|1 × 240, 7 × 80, 3,829 × 80|0|

The zero redundant-edge counts establish acyclicity independently of leaf stripping. This AI-assisted review checks the mathematics and exact finite witnesses. It provides neither a formal proof-assistant verification nor a global search for better masks.

## Author response

The estimates are for edits of symmetric seeds. Neither finite construction asserts a globally optimal occupancy. The asymptotic question remains open.

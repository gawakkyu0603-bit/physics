The review hashes refer to the separate manuscripts before assembly. Parts I, II and III in solution.md come from proof.md, outer.md, and the triangle refinement in audit-outer.md, with local references updated, a combined statement added and section headings adjusted. check.py also contains an extra arithmetic test for Part III. The first two reviewers contributed to different refinements. A third agent checked all parts.

# Audit of the chain and two-layer argument for PC-91129

I compared the [question](https://github.com/OpenRSI-Foundation/physics-commons/issues/9965), the [pinned proposal by Zhang and Cui](https://github.com/DelicateNorman/hopper-arches/blob/5c4e9778f5fb1210fdbd5d240e87065a9a89f9c7/proof.md), and the following files.

- proof.md, final SHA-256 FD8C372E0306830DA462371B391412A5690F7DA5266456A7B80975845C9DF7FF
- check.py, reviewed SHA-256 EAA89F0B6069CC3DF07AD42CDE1FDC7271BA2544EE6DA13DBDA0078CE3189774

**Finding.** I found no outstanding mathematical correction in the final text. The rank estimates restrict the number of disks required for a wide opening. They leave both the possibility of unbounded widths and that of a universal cutoff open.

**Review scope and revisions.** I reviewed §§1–5 independently. The original version 0AF7562C… did not explicitly exclude the middle second-layer disk itself from a statement about common neighbors. I requested the qualifier that the common neighbor be distinct from that middle disk. The amended text in §4 now makes this explicit. The proof only needs a remaining disk, so the conclusions were unaffected. I contributed the extra separation count in §6 and verified its incorporation in revision 58BC0AFE… and the final file, including the distinction between the preliminary and improved bounds in §5. I also wrote the further supplement outer.md. The checks of those contributions here are author checks. Their separate reviews should be used for independent corroboration.

## Prior inputs and stability

The column criterion is in §4 of the proposal. Its necessity for unilateral constraints follows because all vectors in the linearized cone yield feasible short straight paths. Every nonzero such vector must have positive work, giving the interior row cone condition and full column rank. Restricting the columns to an arbitrary subset of disks preserves linear independence. The relevant count is the number of rows meeting this set at least once, with a row internal to the set counted once.

I also checked the additional claim about ordinary local minima. If strictness fails, normalize equal-energy displacements and take a subsequential limit. A short straight path at zero work stays in the original neighborhood of minimality. At its new point, each surviving contact equates both components of the velocities at its ends, since a nonzero velocity difference would strictly increase the squared distance. No new contacts appear for sufficiently short times. A connected component meeting at most one wall can translate down along that wall or vertically if it touches neither. Thus every component meets both walls and its common tangent velocity must vanish.

The envelope construction, strict turning, two-vertex attachments, and midpoint conversion of chain length to width are already in §§7–11 of the proposal. In particular the conserved horizontal flow is at most $N/2$ at any one vertex, including ties in horizontal order because vertical contacts carry no such flow. At a lower vertex vertical forces from contacts are downward. This gives the slope drop with the correct sign. An off-chain disk cannot touch two lower vertices separated by two steps because the only unoccupied circle intersection is below the chord, hence below the concave envelope. These facts concern the actual lower chain, with neither a floor nor a symmetry restriction.

## Uniformity of the discarded sets

The total angular range is less than $\pi/2$. Binning at width $10^{-3}$ therefore gives at most 1,572 runs. Trimming the ends and deleting disks attached to the trimmed indices costs a bounded number per run by the six-neighbor bound. Every fixed-radius graph neighborhood of a bounded exceptional set is also bounded by a constant independent of $m,N$. Counts of triples or shared contacts involving such disks stay bounded for the same reason. No error is charged once per untrimmed gap.

A first-layer disk on the left wall attached to an interior vertex requires an attachment angle at least $3\pi/4$. Therefore the preceding step has angle at least $\pi/12$. All earlier steps increase the normal distance to the left wall by at least $\sqrt3/2$ each. At most one such step can precede a vertex within one disk diameter of the wall. The right wall follows by reflection. Endpoint incidences are bounded by degree. A disk of the second layer projects over the trimmed chain and above it in the local frame. The upward local normal increases global height by more than the absolute change of horizontal position, placing the disk strictly inside the wedge.

In the local frame, all relevant first-layer offsets have horizontal modulus below $0.502$ and height above $0.865$. The horizontal separation exceeds $0.99$ for nearby indices by the vertical bound $0.14$, and for more distant indices directly by projection. Thus no inversion of attachment intervals is possible. A gap between occupied indices exceeding two would leave two adjacent interior lower vertices with only three incident rows for their four columns. This also bounds the number of chain indices lost in runs with few or no retained disks. Summing $r_{i+1}-l_i$ counts the covered length plus the interior interval lengths, giving $m+a+O(1)$.

## Pair and path checks

Projecting onto the last lower step gives the strict excess over $k-1$ for $k=2,3$ as
$$
 \tfrac{\sqrt3}{2}\sin x-(k-\tfrac32)(1-\cos x)>0 .
$$
Here $x>0$ follows from strict turning. At $x=0$ the strict inequality would fail, so a straight-chain approximation alone would not justify the incidence count. The midpoint exclusion for a nonconsecutive first-layer pair uses a distance at most $\sqrt{0.01^2+0.14^2}$ from the intervening disk to the midpoint, and a distance below $0.142$ from the putative outer neighbor to that midpoint. Two distinct outer intersections would put the lower one within horizontal distance $1/2$ and vertical distance at most $0.520$ of a lower center. Both alternatives contradict separation.

On a contact path, selecting the inner attachments of successive apices is important. For equal lower indices the angular difference has the clockwise sign by strict horizontal order. For consecutive lower indices, the other two vertices of the unit rhombus are the distinct intersections of two unit circles and sum to the same vector as the opposite pair. The attachment directions therefore agree. The accumulated angle change is an integer multiple of $\pi/3$, contradicting the actual change strictly between $\pi/3$ and $2\pi/3$ for two apices. This proves the path bound on every retained subpath as well as on the full lists.

## The second layer

The lower anchors of two second-layer disks touching or sharing a neighbor are at most six contact steps apart. Their global horizontal separation bounds the index difference by eight. The 12-index trim leaves room for the local comparisons, including a nearest lower vertex. For a pair of parents the horizontal midpoint displacement of a circle intersection is at most $0.15$, because their chord has length at least one. The resulting horizontal distance from each parent exceeds $0.34$. A nearest lower vertex, within $0.5$ horizontally at local height of magnitude below $0.02$, excludes the band between $-0.84$ and $0.84$. The negative alternative would be below the envelope.

For the gap of two slots, both outside disks must be above the intermediate parents when their horizontal distances are at most $0.67$. If the middle second-layer point exists, its lower height estimate is greater than $1.594$, so the common band $[1.59,2.01]$ is valid. The middle point lies within $\sqrt{0.10^2+0.42^2}<0.44$ of the chord midpoint. A distinct common neighbor is also within $0.44$. This rules out a remaining common neighbor across an occupied middle slot. For an empty middle slot the lower of two occupied intersections would be within squared distance at most $0.66^2+0.745^2=0.990625$ of a parent. In adjacent slots the already shared first-layer parent leaves at most one extra intersection. If the two second-layer points also touch, its height is at least $0.855+2\sqrt{1-0.66^2}>2.01$, excluding a first-layer contact. These alternatives justify the joint charge $t_2+z\le q+O(1)$.

## Rank combinations and final checks

Write $\lambda=b-t\ge-O(1)$. With absolute additive errors understood, the first test yields $m+\lambda\le c+q$. The second test gives $m+\lambda\le2(c-q)+t_2+z\le2c-q$. Hence $3c\ge2m$. The span bound and first test give $3m\le3s+2c$. These imply the preliminary coefficient $11/9$ on $s+c$.

The extra separation step uses two successive slots of span four only to derive a contradiction. Their three ordered apices would give four lower disks with seven incident rows. Each separated block of unoccupied second-layer slots containing a span-four slot prevents a charge across it because its two first-layer endpoints are more than two units apart horizontally. If there are $h_B$ such slots and $p_B$ others in a block, nonadjacency gives $h_B\le p_B+1$. The initial and final blocks of each list contribute only a bounded error even if very long, since the excess $h_B-p_B$ is bounded. This proves the improved charge and the inequalities
$$
 3m\le3s+2c-p+O(1),\qquad
 m\le2c-s+2p+O(1).
$$
Taking three copies of the first and one of the second gives $10m\le8(s+c)-p+O(1)$ directly. The resulting $5/4$ bound and the centered midpoint integral give the stated width coefficient $\operatorname{arsinh}(4/9)$.

I replayed check.py. All rational separation checks passed, and the two coefficient vectors printed were $(-11,9,9,9,0,0)$ and $(-10,8,8,-1)$. Finite word enumeration in that script serves as a diagnostic. The argument for arbitrary lengths is the block inequality above.

---

# Independent check of the third rank bound and an optional refinement

I checked the population argument in [outer.md](solution.md) with SHA-256
`5B1EF7F4A17B7A7D5CB4254860CAF97AFD4E6ADF297E2A4EECB356AE733DDE25`
against [proof.md](solution.md) with SHA-256
`FD8C372E0306830DA462371B391412A5690F7DA5266456A7B80975845C9DF7FF`.
I found no correction needed for $4m/3-O(1)$. Below, all variables are those of the two notes, including $G,g,e,\lambda$ from the third test.

## Checks

- A path of at most six contact edges has lower anchors differing by fewer than nine indices. Thus the local $0.84$ to $2.01$ height interval and the exclusion of wall contacts hold away from the bounded trims. In a set of five points on a unit circle separated by at least one, the two angular gaps containing the vertical poles have total length at most $\pi$. Even when a pole lies at a gap endpoint, distances to the two nearest points sum to at most $\pi/2$ and each is at most $\pi/3$. Hence the minimum possible vertical range is bounded below by $1/2+\sqrt3/2>1.17$.
- At a span-four slot, projection onto the last edge gives an excess above three of at least $\sqrt3\sin x/2-5(1-\cos x)/2>0$ for $0<x\le10^{-3}$. It excludes attachments across the cut and contact paths of three edges across it. The two unoccupied end vertices in the block test have no further first-layer neighbors by the index order. An internal block has at least five moving lower vertices, thus at least four incident attachments to $G$, and at least two vertices of $G$ in the block. These checks justify using the saving of three edges per internal block after contraction to a planar hub.
- The first test with $g=c-e$ gives $m+\lambda\le c+q-e+O(1)$. The test including all of $G$ adds at most $2g-3h+4e+O(1)$ incidences and $2g$ columns. The combination in the supplement cancels $e$ and gives $8m+\lambda\le6(s+c)+O(1)$. The possible losses at exceptional list ends are bounded independently of the population.

---

# Independent review of the hopper population bounds

2026-12-27 UTC. I compared [Issue 9965](https://github.com/OpenRSI-Foundation/physics-commons/issues/9965) and [the pinned proposal](https://github.com/DelicateNorman/hopper-arches/blob/5c4e9778f5fb1210fdbd5d240e87065a9a89f9c7/proof.md) with proof.md through §6, SHA256 FD8C372E0306830DA462371B391412A5690F7DA5266456A7B80975845C9DF7FF. I ran check.py, SHA256 EAA89F0B6069CC3DF07AD42CDE1FDC7271BA2544EE6DA13DBDA0078CE3189774. The rational geometry comparisons passed and the combined rank coefficients were $(-11,9,9,9,0,0)$ and $(-10,8,8,-1)$ in the respective conventions.

**Scope.** I found no required mathematical correction to the $5/4$ bound. These results constrain the number of disks needed for a large opening. They leave the existential question open. Throughout the argument a bounded loss per angular run is a bounded loss overall because the slopes decrease and the fixed bin width is positive.

## Separation and rank

The linearized straight displacement follows by convexity. If a local minimum admitted a sequence of equal-energy configurations, normalization and passage to a subsequence indeed give a unit feasible zero-work velocity. The linear displacement at a sufficiently small positive time remains inside the original minimizing neighborhood. Inactive constraints stay slack, and surviving pair contacts require equal velocities. Every remaining component touches both walls, since a component meeting just one wall can be moved down tangentially and a component meeting neither can be moved vertically down. Consequently all the velocities would vanish. The assertion also covers a component consisting of one disk meeting both walls at the origin. If $W=0$ the width conclusion is immediate and the lower envelope can have zero finite edges.

The chain construction, force flow, slope separation and conversion to width agree with §§7–11 of the proposal. The first-layer trimming preserves bounded errors even when a discarded disk has one attachment just inside a retained interval, because it can extend just one index past the boundary. The local horizontal order is forced by unit separation and the narrow vertical band. The span bound for two and three steps uses the strictly positive rotation between the first and last steps. If two attachments coincide along a path, the ordered contacts force a clockwise turn of $\pi/3$. When they are consecutive, the common offset follows from the rhombus, including its orientation since the other two points occupy distinct circle intersections. The resulting integral multiple of $\pi/3$ is incompatible with the angle change between two occupied apices.

The common-neighbor exclusion for a nonconsecutive first-layer pair uses a genuine intervening disk at distance less than $0.15$ from the midpoint and common-neighbor displacement less than $0.142$. Two occupied common neighbors of a consecutive pair would put the lower one too close to the chain. For second-layer disks a projection strictly between their parents follows from the $0.15$ horizontal shift bound. The potential negative height below $-0.84$ is already excluded by their contact with a parent above $0.855$. The positive height puts them strictly inside the wedge by the local upward normal. Two second-layer disks separated by a slot and sharing a neighbor have the two inner offsets at most $0.67$. Their intervening slot, if occupied, puts the intermediate disk and any additional common neighbor within less than $0.88$ of each other. The remaining alternative with two occupied common neighbors and an empty slot is excluded by the bound $0.66^2+0.745^2=0.990625<1$. When the indices are adjacent and the disks touch, the other intersection is above every local first-layer disk by more than a unit. This accounts for both types of charge to the second-layer pair count.

## Strengthening in §6

The partition $s=q+h+p+O(1)$ uses consecutive slots, losing one per nonempty list and boundedly many trimmed disks. Span four forces two two-attachment intervals and gap two. Consecutive such slots require the three apices at lower indices $j,j+3,j+6$. Only the middle apex attaches to $P_{j+2},\ldots,P_{j+5}$. These four interior vertices are separated by at least two indices from the trimming boundaries, so a discarded disk cannot add a row. The five chain rows and two attachments do not give rank eight.

The first-layer horizontal gap at such a slot is at least $3\cos\varepsilon-2\varepsilon>2$. Since the projections of the second-layer disks are strictly between their parents, consecutive present second-layer disks on opposite sides of such a slot cannot touch or share a neighbor. For any maximal block of absent second-layer slots containing $h_B$ span-four slots and $p_B$ others, $h_B\le1+p_B$. Hence the internal separating blocks number at least $h-p-O(1)$ after dropping at most two end blocks per run, including empty second-layer lists.

Equivalently the rank and span inequalities give $3s+2c-p-3m\ge-O(1)$ and $-s+2c+2p-m\ge-O(1)$. Three times the former plus the latter yields $8(s+c)-10m-p\ge-O(1)$ directly. Since $p\ge0$, the resulting bound is $s+c\ge5m/4-O(1)$. The proof only uses the finite word enumeration as a check. The block argument covers lists of every length.

## Third rank test in outer.md

Checked the supplement SHA256 5B1EF7F4A17B7A7D5CB4254860CAF97AFD4E6ADF297E2A4EECB356AE733DDE25. I found no required correction. Its conclusion $N-m-1\ge4m/3-O(1)$ with width coefficient $\operatorname{arsinh}(3/7)$ strengthens the estimate above.

* A first-layer contact makes a member of $G$ at most two edges from a lower anchor. Thus anchors of any two members incident to a common outside disk are at graph distance at most six, giving index difference at most eight. In a common local frame each member lies horizontally within $1.502$ of its anchor, so some lower vertex has horizontal distance at most $1/2$ and height within $0.02$ of the reference height. This forces the claimed height above $0.84$ by clearance and the lower bound $-0.145$. The diameter bound $2.01-0.84=1.17$ excludes five such neighbors of an outside disk. Indeed for any five, the distinct polar gaps have total length at most $\pi$ and each is at most $2\pi/3$. Their half-lengths upper bound the two nearest-pole angles, giving height range at least $(1+\sqrt3)/2$. All omitted wall contacts and end incidences are bounded by the number of trimmed lower indices times a fixed finite degree growth bound.
* The two attachments at a span-four slot have projected gap at least $3-(5/2)(1-\cos x)+(\sqrt3/2)\sin x$ on the last apex direction. This is greater than three because $0<x\le10^{-3}$ and $(\sqrt3/2)(1-x^2/6)>(5/4)x$. More distant pairs straddling the slot have an extra $0.99$ in the local horizontal bound. No path of three edges can bridge this gap. Hence the partition of $G$ into the corresponding blocks is valid after dropping boundedly many exceptional members.
* An internal block between the slots at $j$ and $\ell$ has $\ell\ge j+4$. The interval of moved lower vertices has $n=\ell-j+1\ge5$. Its $n+1$ lower contacts include the two cut edges. The first-layer incidences are exactly those inside the block, by their ordered intervals, and both endpoints are unattached. The inequality $t'\le b'$ holds on each such block separately by the path lemma. Consequently at least four outward contacts arise, requiring two or more members of $G$ in the block. Where an exceptional member is deleted only the saving of three for that block needs to be dropped.
* The hub contraction preserves planarity and creates one hub edge per member after removal of repetitions. It does not identify pairs of retained members. The planar inequality on the hub and $j\ge2$ members therefore gives exactly the stated $2j-3$ bound. The combined new and old tests eliminate $e$. The additional three spacing inequalities and one second rank comparison then give $8m+\lambda\le6(c+s)+O(1)$. The sign $\lambda\ge-O(1)$ suffices. Finally $N=m+1+c+s$ yields $m/N\le3/7+O(1/N)$.

## Triangle refinement

I independently checked the added $136/101$ result in audit-outer.md, SHA256 AF377F1C1272992423229B905ACD95A8412DE1931CA84C43BE4E9D8C2B6F7E4B. I found no required correction. A top tip forces the direction to the first-layer parent within an open $60^\circ$ cone about downward vertical, but the two triangle bonds exclude it. The admissible downward tips and top endpoints have disjoint height ranges, bounded above by $2.01-\sqrt3/2$ and below by $0.84+1/2$, respectively. A shared top with opposite roles would have central angle gap $60^\circ+\beta_R-\beta_L\in(0^\circ,120^\circ)$ between the two downward bonds. With the other two bonds this covers the downward half-circle by open $60^\circ$ neighborhoods. Thus triangle disjointness is valid even when contact-angle constraints allow equality at $60^\circ$.

Each triangular cycle bounds at most one bounded triangular face. The outer facial walk visits all vertices in each connected component, giving $E\le5j/3-2$ on every nontrivial component and on every block with $j\ge2$, including edgeless blocks. Retaining $\lambda$ before the two earlier rank simplifications is valid. Summing the five specified rows with weights $(94,110,21,14,33)$ in rational arithmetic gives left coefficients $(272,84)$ on $(m,\lambda)$ and right coefficients $(94,202,108,108,108,0)$ on $(s,c,q,h,p,e)$. This reduces to $272m+84\lambda\le202(s+c)+O(1)$, hence the asserted bound and width coefficient $\operatorname{arsinh}(101/237)$.

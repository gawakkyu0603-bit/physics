# A finite-side obstruction for concave collapse mechanisms on a clamped rhombus

**Yohtaro Soga** (Independent researcher)

**Partial result for [Physics Commons PC-90969](https://openrsi.foundation/openrsi-physics/commons/p/PC-090969/).** Let $C$ be the infimum over single polyhedral caps and $C_N$ the infimum with at most $N$ sides in the boundary of the moving region. There is no bound on the number of interior folds. For every integer $N\ge4$,
$$
                 C_N-C\ \ge\ 10^{-8}N^{-4}.
                 \tag{1}
$$
Thus no finite cap attains $C$. Even if $K=C$, approaching the clamped coefficient $K$ by caps requires unbounded boundary complexity. The equality of the two limiting values remains open.

## 1. Comparison and normalization

We use the definitions of Zhang and Cui in [proposal #8669](https://github.com/OpenRSI-Foundation/physics-commons/issues/8669) and their [supporting proof, Sections 2 and 7](https://github.com/DelicateNorman/rhombic-slab/blob/f01a10834b203a0a8e9fcbb2b4f036071a89d145/proof.md). Their (4) gives an upper estimate $C_N-C=O(N^{-2})$ by polygonal approximation. Their strict exclusion of single-apex pyramids allows arbitrarily many sides but requires a single apex. Here we prove a lower estimate for unrestricted interiors at bounded side count. The constants and powers in the two estimates need not be optimal.

The plate $\Omega=\{|x|+2|y|<2\}$ has area 4 and diameter 4. Write $P$ for a convex polygon in its closure and $u$ for a positive concave polyhedral roof, zero on $\partial P$ and continued by zero outside. Index the sides cyclically by distinct outward unit normals $n_i$, supporting offsets $h_i$, lengths $\ell_i$ and positive inward slopes $g_i$. Put
$$
   D=\sum_i g_i\ell_i,\qquad V=\int_P u.
$$
The perimeter folds cost $D$. The interior folds have the opposite sign and total cost $D$ by the vanishing total distributional Laplacian. Hence the quotient is $10D/V$. In particular $K\le C$ by shrinking into the plate and smoothing. Each affine piece meeting an open part of a side is a supporting plane from above. Two such planes on the same side must have the same slope since the smaller would dominate everywhere inside. We may therefore increase the roof to
$$
          u(x)=\min_i g_i(h_i-n_i\cdot x),\qquad x\in P,
          \tag{2}
$$
without changing the perimeter cost. This explains why allowing extra interior folds gives exactly the same $C_N$ as in the proposal.

The centered pyramid of height 1 on the whole rhombus has $D=10$, $V=4/3$. Normalize the maximum height to 1 and use a minimizing sequence for $C_N$ with $D/V\le8$. Write $p$ and $r$ for the perimeter and inradius of $P$. Then
$$
  g_i\ge1/4,\qquad p/4\le D\le 8V\le 8|P|\le8rp,\qquad D\le32 .
$$
Indeed, evaluate the side planes at a maximum and use the diameter. Also $|P|\le rp$ by integrating perimeters of the inward parallel polygons up to extinction. These perimeters are nonincreasing by convexity. In particular $r\ge1/32$.

**Attainment at fixed $N$.** Pass to a fixed number of sides and convergent cyclic vertices and normals. Convex hulls converge in Hausdorff distance, and the finitely many limiting segments cover the boundary since each boundary point is a limit of boundary points. The limit contains a disk of radius $1/32$. On every side with positive limiting length the slopes have a convergent subsequence by $D\le32$. Retain just those limiting planes, taking the smallest slope when consecutive sides merge into one. The resulting polygon is the limit, and the new $D$ is at most the lower limit of the costs. At almost every interior point the new roof dominates the upper limit of the old roofs, since dropping constraints can only increase a minimum. Outside the limiting polygon the extended roofs eventually vanish. The old roofs lie between 0 and 1, so the new volume is at least the upper limit of the old volumes by reverse Fatou. It is positive. This gives a minimizer after renormalization. From now on take this minimizer, of $m\le N$ actual sides, and write $\lambda=D/V=C_N/10\le8$.

## 2. A uniform first-variation bound

Let $\alpha_i\in(0,\pi)$ be the angle from $n_i$ to $n_{i+1}$. The symmetric linear map
$$
 (Lh)_i=\frac{h_{i-1}-h_i\cos\alpha_{i-1}}{\sin\alpha_{i-1}}
       +\frac{h_{i+1}-h_i\cos\alpha_i}{\sin\alpha_i}
$$
gives $\ell_i$ by intersecting consecutive support lines. Define $d=Lg$, and write $F_i$ for the planar cell on which the $i$-th plane in (2) realizes the minimum. Put $X_i=g_i|F_i|$.

At the minimum of $D-\lambda V$ we may decrease each $h_i$ separately and vary each slope in either direction. All sides persist for small perturbations. Ties have zero area and the boundary value is zero, so differentiation of the positive part of (2) gives
$$
 d_i\le \lambda X_i,\qquad
 \ell_i=\lambda\int_{F_i}(h_i-n_i\cdot x)\,dx .       \tag{3}
$$
For $v_i=1/g_i$, let $P_z$ be the polygon with constraints $n_i\cdot x\le h_i-zv_i$ and let $b_i(z)$ be its $i$-th side length, zero if absent. Slicing $F_i$ parallel to the side yields
$$
 X_i=\int_0^1 b_i(z)\,dz,\qquad
 \int_0^1 z b_i(z)\,dz=g_i^2\ell_i/\lambda.
$$
The lengths are concave on the interval where the slices exist by convexity of $F_i$. Their initial derivatives are $-(Lv)_i$. Since
$$
 g_i(Lv)_i+d_i/g_i
 =\sum_{j=i\pm1}\frac{g_i/g_j+g_j/g_i-2\cos\alpha_{ij}}{\sin\alpha_{ij}}\ge0
$$
with $\alpha_{ij}$ the adjacent gap, the tangent bound and (3) give $b_i(z)\le\ell_i+\lambda X_i z/g_i^2$, also when the side is absent. If $g_i^2\ge\lambda$, integration gives $X_i\le2\ell_i$. Otherwise integrate up to $1/16$, and then use 16 times the first moment on the rest. As $\lambda/g_i^2\le128$, we get
$$
 X_i\le(1/16+16)\ell_i+X_i/4 .
$$
Consequently
$$
                         d_i\le192\ell_i.              \tag{4}
$$
The estimate is one-sided. It will pay for sides lost during a rounding operation.

## 3. Rounding all horizontal sections

Write $B$ for the closed unit disk. For $0<t<1/64$ form
$$
 E(z,t)=\{x:n_i\cdot x\le h_i-zv_i-t\ \text{for all }i\},
 \qquad R(z,t)=E(z,t)+tB,\qquad z\ge0 .
$$
Empty sections remain empty. This first moves the sides inward and then adds a disk, so $R(z,t)\subseteq P_z$. The solid of all $(x,z)$ with $x\in R(z,t)$ is convex, as the sum of a convex solid and a horizontal disk. Its volume is denoted by $V_t$. Throughout this comparison only heights $0\le z\le1$ contribute.

**Volume estimate.** We claim
$$
                      0\le V-V_t\le400t^2 .             \tag{5}
$$
Write $p(z,s)$ for the perimeter of $E(z,s)$ and $D(z,s)$ for the sum of the lengths of its sides weighted by the original $g_i$, while the section has interior. On a region of fixed active sides use the length matrix $L_*$ for the surviving normals, restricting $g,v$ to this list. Then
$$
 -\partial_z D(z,s)=g^T L_* v
 =\sum_{(i,j)}\frac{g_i/g_j+g_j/g_i-2\cos\theta}{\sin\theta}
 \ \ge\ \sum_{(i,j)}2\tan(\theta/2)=-\partial_s p(z,s),
$$
summing over consecutive surviving pairs and their gaps $\theta$. For fixed $s$ the lengths are continuous piecewise affine in $z$ up to, but possibly excluding, the terminal section. At changes of active set the entering or exiting sides have zero length. All pieces are obtained by finitely many pairwise line intersections. Thus, for almost every $s$,
$$
 \int_{\{z\ge0:\,E(z,s)\ {\rm has\ interior}\}}
             (-\partial_s p(z,s))\,dz \le D(0,s)\le D.
$$
For the first inequality the terminal left limit of $D(z,s)$ is nonnegative and is subtracted, even if it corresponds to a nontrivial segment. The last inequality follows because under uniform inward motion every surviving side shortens at the sum of the two adjacent half-angle tangents. An inactive constraint stays inactive under further erosion, by the identity $(Q\ominus sB)\ominus uB=Q\ominus(s+u)B$ for inner parallel sets, or by writing its normal as a positive combination of its two neighbors with coefficient sum at least 1.

For sections with $E(z,t)$ still having interior the area loss is
$$
 |P_z|-|R(z,t)|=\int_0^t p(z,s)\,ds-tp(z,t)-\pi t^2
 \le\int_0^t s(-\partial_s p(z,s))\,ds .
$$
Here the inward area derivative is minus perimeter and the outward area increment is the sum of side rectangles and corner sectors. Integration bounds this contribution by $Dt^2/2\le16t^2$.

If the eroded section is empty or degenerate, its original inradius was at most $t$. Interpolating between the base disk and any point at height 1 shows that $P_z$ contains a disk of radius $(1-z)/32$ for $0\le z\le1$. Thus these sections lie in a height interval of length at most $32t$. Each has area at most $t$ times its perimeter, hence at most $12t$ by containment in the rhombus. This contributes at most $384t^2$, proving (5) even for extinction along a segment.

## 4. The new boundary cost

Choose $t$ away from the finitely many side losses of $E(0,t)$. The active list is then unchanged for small positive heights. Indeed any inactive support inequality at the base is strict at the eroded vertices, since equality with a redundant constraint occurs only at a transition under uniform erosion. The base contains a disk of radius $1/64$.

For a surviving gap from $i$ to $j$ of size $\theta$, set
$$
 a=\sin(\theta-\phi)/\sin\theta,\qquad b=\sin\phi/\sin\theta,\qquad 0\le\phi\le\theta.
$$
The unit normal at angle $\phi$ from $n_i$ is $a n_i+b n_j$. Define
$$
 A_t=\sum_{(i,j)}(g_i+g_j)\tan(\theta/2),\qquad
 B_t=\sum_{(i,j)}\int_0^\theta\frac{d\phi}{a/g_i+b/g_j}.
$$
We have the admissible comparison
$$
              C\le10D_t/V_t,\qquad D_t=D(0,t)+t B_t . \tag{6}
$$
To see this, replace the added disk by inscribed regular polygons, rotated to avoid coincident side normals with the eroded base. The resulting convex solids are polyhedra. Sections at increasing heights recede by at least the height increment times $\min_i v_i$ in every direction, by the defining inequalities before addition. Hence the top graphs vanish on the base boundary, are continuous piecewise affine, and give admissible caps. Volumes converge by convergence of sections and bounded convergence. The original surviving sides retain their lengths and slopes. Each added side has length $t$ times its length on the unit polygon. Its supporting offset changes with height at rate $-(a v_i+b v_j)$ because its point of support on the eroded polygon is the intersection of sides $i,j$. The inward slope is the reciprocal of the positive recession speed. The side sums converge to the displayed integrals since the ratio of polygon side length to angular step tends to 1. This proves (6) using only finite caps.

Let $S=\sum_{(i,j)}\theta^3$. With $q=a+b\ge1$, Cauchy's inequality gives $1/(a/g_i+b/g_j)\le(ag_i+bg_j)/q^2$. Both $a$ and $b$ integrate to $\tan(\theta/2)$. Since $g_i,g_j\ge1/4$, the difference of integrands is at least $(q-1)/4$. Therefore
$$
 A_t-B_t\ge\tfrac14\sum_{(i,j)}(2\tan(\theta/2)-\theta)\ge S/48.
 \tag{7}
$$
The final inequality follows from $\tan x\ge x+x^3/3$ for $0\le x<\pi/2$.

## 5. The price of disappearing sides

For each original normal $n_k$ record the true support of $E(0,t)$ as $p_k^*-t q_k$. On surviving sides take $p_k^*=h_k$, $q_k=1$. Inside a surviving gap use the coefficients at $n_k$ to set $p_k^*=a h_i+b h_j$, $q_k=a+b$. Inserting the intermediate supporting lines through the same vertex leaves the surviving lengths unchanged and inserts zeros in the original length formula. Hence
$$
 D(0,t)=g^T L(p^*-tq)=D+\sum_{k\ {\rm lost}}d_k(p_k^*-h_k)-t A_t. \tag{8}
$$
Indeed, $g^TLq=A_t$ by differentiating this affine formula on the interval with the same surviving sides, using their shortening rates.

For a lost $k$, subadditivity of the original support function and feasibility of the eroded vertex give
$$
        0\le p_k^*-h_k\le t(q_k-1)\le32t\theta^2 .     \tag{9}
$$
For the last step, the center of an inscribed disk of radius $1/64$ is at distance at most 4 from the vertex. Project the vector from the center to the vertex on the two adjacent outer normals and add. It follows that $\cos(\theta/2)\ge1/256$. Now $q_k\le\sec(\theta/2)$ and $1-\cos(\theta/2)\le\theta^2/8$.

The sum of **original** lengths of sides lost in this gap is at most $2t\tan(\theta/2)\le256t\theta$. To verify this, move from 0 to $t$ with both eventual neighbors still present. The rate of decrease of the sum of intervening lengths is bounded by twice the sum of half-angle tangents over the current subdivision of the gap. This is at most $2\tan(\theta/2)$ by the tangent addition formula. Losses occur at zero length, and at time $t$ the intervening sum is zero. This proof allows simultaneous losses.

Combining (4) and (9) with the length bound, the sum in (8) is at most $192\cdot32\cdot256\,t^2 S$. No minimum side length or lower angular separation has been assumed.

## 6. Conclusion

Choose a nonexceptional $t$ between $10^{-8}/N^2$ and $2\cdot10^{-8}/N^2$. Then $192\cdot32\cdot256\,t<1/96$. Equations (6) through (9) give $D_t\le D-t S/96$. There are at most $N$ surviving gaps summing to $2\pi$, so $S\ge(2\pi)^3/N^2>216/N^2$. By (5),
$$
 D_t-\lambda V_t\le-\frac{216t}{96N^2}+3200t^2
                   \le -\frac{2t}{N^2}.
$$
Using $0<V_t\le4$ in (6) proves (1). In particular a cap within $\eta>0$ of $K$ must have at least $(10^{-8}/\eta)^{1/4}$ sides whenever this bound exceeds 4, by applying (1) with $N$ the larger of 4 and its actual side count.

This argument quantifies an obstruction to a fixed polygonal footprint. It gives no positive gap uniform as $N\to\infty$ and makes no assertion that the true collapse mechanism has one sign of interior bending.

## Sources and verification

- X. Zhang and Z. Cui, [PC-90969](https://github.com/OpenRSI-Foundation/physics-commons/issues/8669), with [supporting analysis](https://github.com/DelicateNorman/rhombic-slab/blob/f01a10834b203a0a8e9fcbb2b4f036071a89d145/proof.md). We use the cap reduction and normalization and compare with their finite approximation and pyramid exclusion.
- The proof above is analytic. The accompanying Python checks exercise the constants and the geometry of side losses independently of the minimization argument.

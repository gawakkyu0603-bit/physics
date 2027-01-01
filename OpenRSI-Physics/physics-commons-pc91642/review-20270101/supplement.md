# Continuation, simultaneous crossings and the pole at infinity

A supplement to [Soga, #16394](https://github.com/OpenRSI-Foundation/physics-commons/issues/16394) on [PC-91642](https://github.com/OpenRSI-Foundation/physics-commons/issues/15978)

The two continuation arguments have different purposes. In §2 we follow **one boundary identity**. A loop can change its coefficients even after all algebraic sheets return. Such a change itself supplies the meromorphic functions needed for the slope estimate. In §§4–6 we follow **all inverse sheets of a common parameter**. The identity at a crossing is particular to the two labels meeting there. Transport back to the same starting sector makes their residues comparable.

These arguments expand [the slope proof, §3](https://github.com/gawakkyu0603-bit/physics/blob/b6f529f9e854b674e72272f3a519130d3e52bf7f/OpenRSI-Physics/physics-commons-pc91642/proof.md) and [the level proof, §§2–3](https://github.com/gawakkyu0603-bit/physics/blob/b6f529f9e854b674e72272f3a519130d3e52bf7f/OpenRSI-Physics/physics-commons-pc91642/all-levels.md). We also give a stronger residue invariant and an explicit family testing the case of a shared pole. The three sufficient conditions remain the same.

## 1. Statement and analytic input

Let $D$ be a bounded simply connected planar domain of centroid zero with smooth ($C^\infty$) Jordan boundary $\Gamma$. Vorticity is one in $D$ and zero outside, with no background flow. The induced velocity minus $\Omega x^\perp$ is tangent everywhere on $\Gamma$ for some real $\Omega$. Assume that a nonzero real polynomial vanishes on the whole boundary.

Write $z=x+iy,\ w=x-iy$ as independent coordinates on complexification. Use the minimal irreducible projective plane model of degree $d$ carrying the boundary, its compact normalization $X$, and the lifted oval $L$.

**Conclusions.** Each of the following hypotheses suffices separately.

1. A smooth complex projective plane model forces an ellipse, including a disk.
2. If the model avoids $[0:1:0]$ and $[1:0:0]$ in homogeneous coordinates $[Z:W:H]$, and every affine branch is immersed, the same conclusion holds. Here $z=Z/H,\ w=W/H$.
3. If a nonconstant rational function sends $\Gamma$ into a generalized circle, the patch is a disk. Equivalently, $\mathbb C(z)\cap\mathbb C(w)$ in $\mathbb C(X)$ contains a nonconstant element.

The following setup follows [Cao, #16181, §§2–3](https://github.com/gitchw/physics-commons-contributions/blob/1c6a0e9c23d0b71ccdef2a7217df2c314dc3e7dc/pc91642/proof.md). Locally a smooth algebraic graph follows a Puiseux root on each side of an exceptional abscissa. Indeed, after removing repeated factors and choosing transverse coordinates without vertical components, a finite power substitution trivializes the permutation of roots in a punctured disk. Polynomial root bounds give meromorphic extensions. Boundedness and Taylor estimates of every order eliminate negative and fractional powers in the chosen roots. Their ordinary Taylor series coincide by smoothness. Thus the graph is real analytic. One irreducible factor contains an arc, hence all of $\Gamma$, and distinct factors cannot share an arc. The selected analytic graph gives a smooth branch even at intersections, and lifts to the embedded oval $L$ fixed by reflection $\sigma$ interchanging $z,w$ with conjugation. Both coordinates are unramified along $L$. In a collar the Schwarz branch $w=S(z)$ equals $\bar z$ on $\Gamma$.

With counterclockwise orientation set
$$
 C(u)=\frac1\pi\int_D\frac{dA(v)}{u-v},\quad
 I(u)=\frac1{2\pi i}\oint_\Gamma\frac{\bar v\,dv}{v-u},\quad
 f=I|_D,\quad h^*(u)=\overline{h(\bar u)}.
$$
Cauchy–Pompeiu gives $I_{\rm in}=\bar u-C$ inside and $I_{\rm out}=-C$ outside. Both extend holomorphically through each small boundary arc. Move that arc of integration to either side, using $S(v)$ as density. The kernel pole gives
$$
 I_{\rm in}-I_{\rm out}=S .
$$
The reflected pair has the analogous jump over the reflected domain $D^*=\{\bar z:z\in D\}$. Put $M=|D|/\pi>0$. Then $C(u)=M/u+O(u^{-2})$ at infinity. The complex velocity $i\overline{C}/2$ gives $\mathrm{Re}((f-\lambda w)\,dz)=0$ along the boundary, where $\lambda=1-2\Omega$. Adding the conjugate and continuing from $L$ gives
$$
 A\,dz+B\,dw=0,\qquad A=f(z)-\lambda w,\quad B=f^*(w)-\lambda z. \tag{1}
$$
Assume henceforth a nondisk. By [Gómez-Serrano, Park, Shi and Yao, Theorem 2.2](https://arxiv.org/pdf/1908.01722#page=9), $0<\lambda<1$. Indeed the tangency condition says precisely that the logarithmic potential divided by $2\pi$ minus $\Omega |x|^2/2$ is constant along the connected boundary, and $D$ satisfies their simple connectivity and $C^1$ assumptions. Neither coefficient in (1) vanishes identically. Otherwise both would vanish and $0=\oint_\Gamma f\,dz=2i\lambda |D|$.

## 2. A finite cover for the slope estimate

For meromorphic coordinates $a,b$ on $X$ let $e_p(a)$ denote local degree and $h_p(b)$ pole order, zero wherever $b$ has no pole. Define the effective rational divisor
$$
 D(a,b)=\sum_{v\in\mathbb P^1}
   \left(\max_{a(p)=v}\frac{h_p(b)}{e_p(a)}\right)a^*[v].
$$
Write $D_z=D(z,w),\ D_w=D(w,z)$ and $G=dw/dz$. Only images of poles of $b$ contribute. We claim that on some connected finite cover $\pi:Y\to X$ of compact surfaces there are nonzero meromorphic functions $u,v$ satisfying
$$
 u=-v(G\circ\pi),\qquad (u)_\infty\le\pi^*D_z,\qquad
 (v)_\infty\le\pi^*D_w. \tag{2}
$$

**The algebraic sheets.** For each projection $a$ delete from its target the point at infinity, all branch values, images of poles of $b$, and values where two distinct sheets have coincident $b$-values. The last set is finite off the preceding exceptions since $(z,w)$ is birational onto the model. Delete the inverse images of both exceptional lists from $X$ to obtain $X^\circ$. Take the connected cover $Y^\circ$ corresponding to the kernel of the simultaneous permutation action of $\pi_1(X^\circ)$ on the two lists. Its degree is finite. Fill its ends by the local power maps of finite punctured-disk covers. This gives $\pi:Y\to X$.

For $y\in Y$ above a deleted point put $m=e_y(a\circ\pi)$. A listed $b$-sheet over $a\circ\pi$ tends to a branch at some $p$ with $a(p)=a(\pi y)$. Indeed the preimage of a sufficiently small target disk splits into disjoint local power-map disks, and the sheet stays in one on a sector. With target coordinate vanishing there, including the reciprocal at infinity, the sheet has growth $O(|\eta|^{-m h_p(b)/e_p(a)})$ in a parameter $\eta$ at $y$. The estimate holds around the puncture by the power-map description. Single-valuedness then gives a meromorphic extension with pole order at most $(\pi^*D(a,b))_y$. This also treats poles of one coordinate above finite values of the other and multiple branches of unequal orders over the same value.

**Continuation on the punctured cover.** Take a base point in the lifted collar off the two projected contours and the deleted fibers. In each small chart choose a reference determination for the first integral. Away from $\Gamma$ use the ordinary integral on that side. At $\Gamma$ choose either holomorphic extension from §1. On a connected overlap two references agree or differ by a signed sheet from the first list. To check this, compare the germs at an off-contour point of the overlap and use the jump formula if the two sides differ. The chart at a contour is chosen small enough to see just one physical arc. The sheet is determined at that point and is single-valued on $Y^\circ$, so the comparison holds on the overlap by the identity theorem. The same construction works for the reflected integral, independently of which charts meet the first contour.

A path on $Y^\circ$ admits a finite chain of such charts using connected overlap components along the path. Transport a reference by adding the differences on successive overlaps, retaining any initial correction from the collar. This works for tangency, for a path lying on a contour, and even for infinitely many crossings in one chart. Thus continuation exists along every path. The change of a coefficient around a based loop is an integral linear combination of its listed sheets, as a germ. The distinguished terms proportional to $\lambda$ return unchanged. This is the local jump mechanism of [Pakovich, Roytvarf and Yomdin, Lemma 4.3 and Theorem 4.4](https://arxiv.org/pdf/math/0312353#page=24) in the analytic closed-contour setting.

**Two alternatives.** If a loop changes either coefficient as a germ, subtract (1) before the loop from its continuation. The two changes extend as the indicated sheet sums on $Y$, and the difference identity extends meromorphically from the base germ. Both changes are nonzero since $G$ is a nonzero meromorphic function. They give (2), even if the original coefficients have infinitely many continuations.

If every based loop preserves both germs, reversing one of any two paths with the same endpoints proves that $A,B$ are single-valued on $Y^\circ$. At each puncture choose a reference integral holomorphic on a full target disk, using a local contour extension or the exterior germ at infinity as needed. On one sector the coefficient is this reference pulled back plus a constant linear combination of sheets, including the distinguished term. Both sides are single-valued on the punctured disk, so one sector suffices. The sheet bounds give (2) with $u=A,\ v=B$. In this second case the use of the actual coefficients will matter below.

## 3. Consequences for the plane model

Let $\vee,\wedge$ be coefficientwise maximum and minimum. Equation (2) bounds $\mathrm{div}v$ below by both $-\pi^*D_w$ and $-\pi^*(D_z+\mathrm{div}G)$. The principal divisor has degree zero. Since pullback scales degrees by $\deg\pi$, we obtain
$$
 0\le\deg\big(D_w\wedge(D_z+\mathrm{div}G)\big),
 \qquad \deg G\le\deg(D_z\vee D_w). \tag{3}
$$
For the second inequality replace both divisors by their maximum $P$ and use $P\wedge(P+\mathrm{div}G)=P-(G)_\infty$.

Write $g$ for the genus, $r$ for the number of points above infinity and $c$ for the sum of $\min(e_p(z),e_p(w))-1$ over affine points on $X$. Then
$$
 \deg G=2g-2+d+r-c.
$$
Indeed subtract the sum of the pointwise minima of the orders of $dz,dw$ from the canonical degree $2g-2$ of $dz$. The affine terms sum to $c$. At infinity the minimum is $-1-\max(h_p(z),h_p(w))$, and the maxima are the line-section multiplicities, summing to $d$. We use the standard canonical degree and genus-zero identification, for example [Riemann surface notes, Corollary 13.7 and §§14–15](https://www.mat.univie.ac.at/~armin/lect/Riemann_surfaces.pdf#page=62).

### Smooth case

For a smooth plane curve the genus formula gives $\deg G=d(d-2)+r$. Assume $d\ge3$. Denote the line section at infinity by $J$.

* If both isotropic points are absent, both pole divisors equal $J$, hence $P=J$ and $\deg G>d$.
* Otherwise both occur by reflection with equal contact order $e$. If $e=1$, then at $p=[0:1:0]$ the coordinate $w$ has a simple pole while $z$ is finite, say $a$. At $p'=\sigma p$ the roles reverse. Both maps have degree $d-1$. At the fiber over $a$ the maximum exponent for $D_z$ is $1/e_p(z)\le1$, giving coefficient one at $p$ itself. All shared poles have equal orders. Thus $P\le J+z^*[a]-[p]+w^*[\bar a]-[p']$, of degree at most $3d-4$. For $d=3$ there is a third point at infinity and $\deg G=6>5$. For $d\ge4$, $d(d-2)+2>3d-4$.
* For $e\ge2$ use the chart $W=1$ at $p$. Smoothness makes $Z$ a parameter and $H$ has order $e$. Thus the pole orders are $e-1,e$, reversed at $p'$. Every pole is shared, so $P\le2J$. Here $d\ge2e\ge4$ and $d(d-2)+r>2d$.

Each case violates (3). A line cannot carry $\Gamma$, and a real conic containing a compact Jordan oval is an ellipse. Reflection ensures an equation real in the original plane coordinates by rescaling its irreducible factor.

### Immersed affine branches without isotropic points

Here $c=0,\ P=J$ and $2g-2+r\le0$. Thus $X$ is a sphere. An antiholomorphic involution of a sphere with a fixed oval fixes just that circle, as one sees by sending three fixed points to $0,1,\infty$. No pole is on $L$, so there are exactly two, exchanged by reflection. In a sphere parameter $\tau$ they are $0,\infty$, reflection is $\tau\mapsto1/\bar\tau$, and the local side over $D$ is $|\tau|<1$. Both $z,w$ are Laurent polynomials with pole order $h\ge1$ at both ends.

Here the single-valued alternative of §2 applies to the actual coefficients. For generic $a$ the integral for $I(a)$ is the contour integral of $w(\tau)z'(\tau)/(z(\tau)-a)$ on the unit circle divided by $2\pi i$. The moving residues are listed sheets and the fixed-pole residues are rational in $a$ by Laurent expansion. The same holds for $I^*$, so any loop trivializing both permutations preserves both expressions. Extra finite exceptional fibers may be deleted first. Consequently
$$
 \frac{A}{\tau w'(\tau)}=-\frac{B}{\tau z'(\tau)}
$$
is holomorphic on $Y$. Away from the ends one denominator is nonzero by immersion, and at the ends each denominator has the full allowed pole order. The derivatives are taken before pulling back. Thus the ratio is a nonzero constant $b$. In the collar, $f(z(\tau))=F(\tau)=\lambda w+b\tau w'$ and $-C(z(\tau))=F-w$ on the exterior side.

Here is the inverse-branch argument from [the equality proof](https://github.com/gawakkyu0603-bit/physics/blob/b6f529f9e854b674e72272f3a519130d3e52bf7f/OpenRSI-Physics/physics-commons-pc91642/equality.md). At least one of $\mathbb C(z,Q)$ for $Q=F,F-w$ is $\mathbb C(\tau)$. For a proper such field write $z=Z_0(y), Q=Q_0(y)$ for a rational $y(\tau)$ of degree greater than one, by Lüroth's theorem. The poles of $Z_0$ have total inverse image $\{0,\infty\}$. If there were two, $y$ after a Möbius change would be a power of $\tau$ up to scaling. Both $z$ and its reflection $w$ would be invariant under a nontrivial root of unity, contradicting $\mathbb C(z,w)=\mathbb C(\tau)$. Put the sole pole at infinity. Then $y$ has both ends as poles, $Z_0,Q_0$ are polynomials, and $\deg Q_0\le\deg Z_0$ by the pole bounds (also allowing constant $Q_0$). Thus $Q/z$ has equal finite limits at the two ends. If this held for both choices, $w/z$ would have a common nonzero limit $a$, whereas $\tau w'/z$ would have opposite limits $\pm ha$, contradicting the formula for $F$.

Recover $\tau$ rationally from the generating pair, substituting $f$ on $D$ or $-C$ on the exterior including infinity. This gives a meromorphic inverse of $z$ there by the identity theorem, since the denominator is nonzero as a germ and isolated indeterminacies of a one-variable quotient are meromorphic. Its image misses $L$, is open, and is relatively closed in the corresponding side. Indeed for a convergent sequence in the image, the arguments converge under $z$ and a limit on $\Gamma$ would force the image limit onto $L$ by collar agreement. Hence the inverse fills that side. The interior alternative is impossible because its image would contain a pole. The exterior alternative forces $h=1$ by biholomorphicity at infinity. The boundary is then a nondegenerate real affine image of a circle.

## 4. A path that detects a prescribed pole

Suppose a nonconstant rational function sends $\Gamma$ into a circle or extended line. A Möbius change of values takes this circle to the extended real line. If the image of infinity is real and finite, use a further real Möbius transformation to send that value to infinity. Call the resulting rational function $T$, and set
$$
 a=T(\infty)\in(\mathbb C\setminus\mathbb R)\cup\{\infty\},
 \qquad k=e_\infty(T)=e_\infty(T^*).
$$
On $X$ we have $t=T(z)=T^*(w)$ as a meromorphic identity by continuation from $L$. This relation alone gives algebraicity by clearing denominators. Only the component containing the physical boundary is used for $X$.

Choose **any** pole $p$ of $z$ on $X$. It lies over $a$. Delete from the target sphere the set
$$
 E=\{\infty,a,\bar a\}\cup\mathrm{CritVal}(T)
                 \cup\mathrm{CritVal}(T^*).
$$
Off $E$ each inverse list consists of distinct finite regular preimages. Locally the entire relation in the product of spheres is a disjoint union of graphs of pairs of inverse functions over the target disk. In particular the normalization of any component maps unramifiedly to that disk. This is why one can follow every inverse label, even if the full relation is reducible.

Start in a small open sector at $a$ avoiding the real axis and $E$. If $a=\infty$, use a sector in $1/t$. Choose the lift at $p$ of this sector and a point on that lift. Over the starting sector label **all** inverses $z_i(t)$ of $T$ and $w_j(t)$ of $T^*$. The chosen lift specifies one pair $(i_0,j_0)$. A label is called infinite if it tends to infinity at the vertex of this sector, and finite otherwise. This designation will travel with the label, independently of its current position. Infinite $w$ labels require $a=\infty$ because $T^*(\infty)=\bar a$.

The punctured surface $X\setminus t^{-1}(E)$ is connected. Choose $q\in L$ there, possible since $t$ is nonconstant. A short segment transverse to the real line through $t(q)$ lifts through $q$ and crosses $L$. Join the starting point to the initial end of that segment on the punctured surface and then follow the segment across $q$. One can make the projected path piecewise linear with all vertices nonreal and only finitely many transverse crossings. Indeed cover a connecting path by a finite chain of unramified coordinate disks mapping to round disks off $E$, choose nonreal intermediate points in the successive overlaps on the surface, and join them by straight segments in those charts. Keep the prescribed last segment. This constructs the path on the selected component first. Uniqueness of lifting ensures that following the chosen two labels on its projection realizes the specified crossing at $q$, even after prior loops.

At a real-axis crossing $t_0$, pair each $z_i(t_0)\in\Gamma$ with the unique $w_j(t_0)=\overline{z_i(t_0)}$. Every label on the reflected contour is paired in this way. The inverse function theorem gives
$$
 w_j(t)=\overline{z_i(\bar t)}
$$
on a small disk centered at $t_0$. The real line there maps onto the physical arc because $T|_\Gamma$ has nonzero derivative. Hence $\overline{w_j(t)}=z_i(\bar t)$ and $z_i(t)$ lie on opposite sides for nonreal $t$ near $t_0$. The two labels exchange interior and exterior status. Every such pair lies on the physical component locally by uniqueness of the graph through the real point. Other parts of the real level have no physical jump. Critical points on $\Gamma$, poles on $\Gamma$, and branch values caused by entirely different sheets were all excluded from the path by $E$. No global regularity of the full real level is required. Simultaneous pairs have disjoint labels, so we can process them in any order.

## 5. Backward transport and signed residues

Use a fixed determination of
$$
 s=(t-a)^{1/k}\quad(a\ne\infty),\qquad
 s=t^{-1/k}\quad(a=\infty).
$$
Infinite labels are $c/s+O(1)$ with $c\ne0$. Finite labels have form $b+c s^{k/\ell}+\cdots$ with $c\ne0$ and $\ell$ the local degree of the appropriate map at $b$. These convergent expansions follow by inverting local power maps. Use a common power $s=\xi^e$ for all the lists and write $\mathrm{res}$ for the residue at $\xi=0$ divided by $e$. This convention is unchanged by further power substitutions.

Between successive events take the ordinary integral on the **current side** for each label and analytically continue that germ **backwards** along the path already traversed. Denote the germs obtained on the starting sector by $F_i$ for $I(z_i)$ and $H_j$ for $I^*(w_j)$. They remain unchanged until the next jump because the current determination continues on its own side. A finite initial limit on the contour causes no ambiguity. The sector avoids the real axis, hence all its points for that label lie on a single side, whose germ extends across the limit. For an initial infinite label the exterior determination is $-M/z_i+O(z_i^{-2})$, or its reflected counterpart. Thus
$$
 U_i=\mathrm{res} F_i\,dz_i,\qquad
 V_j=\mathrm{res} H_j\,dw_j
$$
initially equal $M$ at infinite labels and zero at finite labels. Indeed $-M\,dz_i/z_i$ contributes $+M$ in this convention.

At a crossing $(i,j)$ put $\epsilon=1$ for $z_i$ entering and $-1$ for $z_i$ leaving. The ordinary new-side value minus the continued old-side value is the signed jump, giving
$$
 F_i'=F_i+\epsilon w_j,\qquad H_j'=H_j-\epsilon z_i. \tag{4}
$$
Here primes denote updates only. To see why the labels in (4) are the original ones, continue the local Schwarz correction backwards along the very same path. It is the inverse germ $w_j$ at the crossing by the real-arc identity, so unique continuation recovers $w_j$ at the start. The reflected argument gives $z_i$. This also constructs the backward continuation inductively. Every earlier correction is already a listed germ on the sector, and only finitely many are added. All resulting functions are meromorphic in $\xi$. No path independence is asserted.

For (1) both determinations must be **interior**. Immediately before the crossing they are obtained as follows, with all entries transported to the start.

| Motion of $z_i$ | Motion of $w_j$ | Interior pair for (1) | New current-side pair |
| --- | --- | --- | --- |
| enters | leaves | $(F_i+w_j,H_j)$ | $(F_i+w_j,H_j-z_i)$ |
| leaves | enters | $(F_i,H_j+z_i)$ | $(F_i-w_j,H_j+z_i)$ |

The local identity on this particular pair therefore gives on the starting sector
$$
 (F_i+\delta w_j)\,dz_i+(H_j+(1-\delta)z_i)\,dw_j
     =\lambda\,d(z_iw_j),\qquad \delta=(1+\epsilon)/2. \tag{5}
$$
No global identity for arbitrary unrelated pairs was used. Put $r_{ij}=\mathrm{res} w_j\,dz_i$. The differential of the product has residue zero, so $\mathrm{res} z_i\,dw_j=-r_{ij}$. Taking residues in (5) and then applying (4) gives
$$
 U_i+V_j+\epsilon r_{ij}=0,\qquad
 (U_i',V_j')=(U_i+\epsilon r_{ij},V_j+\epsilon r_{ij})=(-V_j,-U_i). \tag{6}
$$
Interior status likewise exchanges. Thus every currently interior label has zero residue throughout.

## 6. Mixed pairs and the obstruction at a shared pole

Call a pair mixed if exactly one of its labels is infinite. The first crossing involving any infinite label exists by §4. It must be mixed because all infinite labels start outside. Work up to, but excluding, the first putative crossing of two infinite labels, processing disjoint events in the order fixed above.

**Every mixed pair in this portion has finite limit zero.** Suppose $z_i\sim c/s$ and $w_j=b+O(s^\beta)$, $\beta=k/\ell>0$. Induct over mixed events. Earlier corrections to $F_i$ all came from mixed events of that label, so they tend to zero by induction. Thus $F_i=o(1)$ and $H_j=O(s^{-1})$ by (4). Move the right side of (5) to the left. The coefficient of $dw_j/ds$ is $O(s^{-1})$, so that term is $O(s^{-2+\beta})$. Since $dz_i/ds\sim-c s^{-2}$ the leading comparison gives $(\delta-\lambda)b=0$. As $0<\lambda<1$, $b=0$. If $w_j$ is infinite interchange the two lists and replace $\delta$ by $1-\delta$.

**The degrees agree.** At the first mixed event let $z_i$ be the infinite label, by the same symmetry. It enters, $F_i=-C(z_i)$, and $H_j$ is bounded since no infinite label has previously participated. Write $z_i\sim c_0 w_j^{-\mu}$, $\mu=\ell/k>0$. Equation (5) reads
$$
 H_j=\lambda z_i+\big((\lambda-1)w_j+C(z_i)\big)\frac{dz_i}{dw_j}.
$$
The first two terms involving $\lambda$ or $\lambda-1$ combine to leading order $(\lambda+(1-\lambda)\mu)c_0 w_j^{-\mu}$. The Cauchy term has leading order $-M\mu/w_j$. These derivative asymptotics follow from the convergent power expansions. Boundedness forces $\mu=1$. This determines the local degree at zero for both $T$ and $T^*$ by conjugation. Their **values** at zero need not coincide. In particular if $a$ is nonreal, $T^*(0)=a$ and $T(0)=\bar a$.

**A signed invariant.** Every mixed pair in the portion under consideration now consists of a simple pole and a simple zero in $s$. Put $P_{ij}=\lim_{s\to0}z_iw_j\ne0$. Then $r_{ij}=-P_{ij}$ for $z_i$ infinite and $r_{ij}=P_{ij}$ for $w_j$ infinite. In fact throughout this portion
$$
 \begin{array}{c|cc}
 &\text{currently inside}&\text{currently outside}\\ \hline
 \text{infinite label}&0&M\\
 \text{finite label}&0&0\ \text{or}\ -M
 \end{array}
 \qquad\text{and}\qquad P_{ij}=M\ \text{at every mixed event}. \tag{7}
$$
The table gives residues. It holds initially. In a finite-finite pair $r_{ij}=0$, so both residues must vanish by (6) and the interior rule. In a mixed pair the exterior residue is nonzero by (6). It is therefore $M$ for an exterior infinite label and $-M$ for an exterior finite one, by the induction hypothesis. The signed exchange preserves the table. For $z_i$ infinite the two possibilities give $\epsilon(U_i+V_j)=M$, and for $w_j$ infinite they give $\epsilon(U_i+V_j)=-M$. Substitution in (6) yields (7).

**Two infinite labels cannot meet.** They require $a=\infty$. At their first meeting one is exterior and the other interior, so (6)–(7) force $r_{ij}=\pm M$. On the other hand write $T(z)\sim A_0 z^k$ at infinity. Taking local $k$th roots of $1/T$ and $1/T^*$ gives coordinates in which the relation is equality of $k$th powers. It has $k$ smooth branches at $(\infty,\infty)$ with distinct slopes $\alpha=\lim w/z$ satisfying $\alpha^k=A_0/\overline{A_0}$. Each has modulus one. Reflection sends $\alpha$ to $1/\bar\alpha=\alpha$, hence fixes each branch separately. The variable $s$ is a local parameter there up to a root of unity, so the normalized residue equals the ordinary branch residue. Conjugating the Laurent expansion under reflection gives
$$
 \overline{\mathrm{res}w_j\,dz_i}
       =\mathrm{res}z_i\,dw_j=-\mathrm{res}w_j\,dz_i .
$$
This contradicts $M>0$.

The prescribed pair at $p$ must consequently be mixed. Its product tends to $M$. Since $p$ was arbitrary this removes every possible pole of $zw$ at a pole of $z$, and reflection does the same at poles of $w$. Compactness gives $zw=M$ everywhere. On the boundary $|z|^2=M$, so $\Gamma$ is the circle and $D$ its disk, contradicting our nondisk assumption.

Finally $h^\#=\overline{h\circ\sigma}$ interchanges the two coordinate fields and preserves their intersection. Given a nonconstant $h$ there, one of $h+h^\#$ and $i(h-h^\#)$ is nonconstant. Each is fixed by $\#$ and takes extended real values on $L$. Conversely $T(z)=T^*(w)$ provides a common function. This proves the equivalence in §1.

## 7. Coverage and an example with infinity on the level

[Hmidi, §§4.3–4.4](https://arxiv.org/html/2609.07895v1#Ch4.S3) presents the finite Laurent exterior-map result and the broader conjecture. [Cao, #16181](https://github.com/OpenRSI-Foundation/physics-commons/issues/16181) already covers the generic smooth case under high transitivity, with additional hypotheses covering some lower-symmetry cases. [Titov, #16575, §§1, 4](https://github.com/DTitovAI/physics-commons-research/blob/9fe098e44412a834c921bda1b1c4a1f4fb5c6503/pc-91642/proof.md) gives the double-transitivity criterion and uses the common-field result of #16394. We use neither monodromy theorem here. No general claim about the monodromy of generic rational levels is needed.

For example, the smooth quartic $x^4+y^4=1$ in Cao's §7 has the invariant pairing $w\leftrightarrow-w$ because its equation is $w^4+6z^2w^2+z^4=8$. It has four shared simple poles, so if $L$ separates there are two on each side by reflection. This is the smooth example already in #16394.

For a different test, let $m\ge2$ be an integer and put
$$
 u=z^m+i/2,\qquad T(z)=u+u^{-1}+i,\qquad R=(T-i)/(T+i).
$$
Then $R(\infty)=1$. We exhibit a bounded smooth centered oval of $|R|=1$ for which the very component containing the oval has branches with $z=w=\infty$.

**The oval.** In the $u=x+iy$ plane take the boundary of
$$
 \mathcal B=\{y>0,\ x^2+y^2<y/(1+y)\}.
$$
The two graphs $x=\pm\sqrt{y/(1+y)-y^2}$ meet at $y=0$ and $y=\rho=(\sqrt5-1)/2$. The two zeros of the radicand on this interval are simple. This gives a smooth Jordan oval, including $u=0$ where the rational map has a pole. It lies on the extended real level of $u+u^{-1}+i$ by taking imaginary parts. The point $i/2$ is strictly inside. Consequently its inverse boundary under $u=z^m+i/2$ is a single smooth Jordan curve, since one circuit about $i/2$ cycles the $m$ roots. The bounded inside maps into $\mathcal B$ and has centroid zero by rotational symmetry. The radii above $u=0$ and $i\rho$ differ, so this is no circle.

**The component and the poles.** Write $v=w^m-i/2$, so $T^*(w)=v+v^{-1}-i$. The two sets of finite critical values are $\{2+i,-2+i,-i/2\}$ and $\{2-i,-2-i,i/2\}$. They are disjoint. Choose generating loops in the finite $t$-plane around the latter three points, using access paths avoiding both sets. They generate the monodromy of $T^*$ because the loop at infinity is redundant. Each such loop lifts closed through any given regular inverse of $T$, since its small central circle encloses no branch value of $T$. Thus the projection to $z$ on the full relation has transitive monodromy on all $2m$ inverse $w$ labels. The relation has a single component, and the two sets of $m$ roots grouped by their value of $v$ give a nontrivial invariant partition. Double transitivity fails.

In particular all $m$ branches over $(\infty,\infty)$ belong to this component. There are also $m$ different finite limits of $z$ with $u=0$ when $w$ tends to infinity. They yield distinct branches at the same isotropic point $[0:1:0]$ in the projective plane, so neither plane-model hypothesis applies. The normalization has positive genus. Over each of $t=\pm2-i$ there are $2m$ regular $z$ values, each supporting $m$ simple ramification points of the $z$ projection, one for each root with $v=\pm1$ of the corresponding sign. These contributions alone give $2g-2\ge -4m+4m^2$ by Riemann–Hurwitz. In particular there is no rational parametrization, as would arise from a finite Laurent exterior map and its reflection.

**The two extreme counts.** If $L$ separates, let $K$ count $z$-poles with multiplicity on the side locally over the interior. The argument principle on that side gives $K+1$ sheets over a regular interior point and $K$ over a regular exterior point. For $K=0$ the distinguished sheet would therefore be fixed by interior loops. For $K=2m-1$ it would be fixed by exterior loops, by counting on the other side. Neither happens.

Start at $t=0$ with $u=i\rho,\ v=-i\rho$ and a conjugate pair of $z,w$ roots. Follow $t=r(2-i)$ for $0<r<1$. The inner $u$ root stays in $\mathcal B$ because its image is in the lower half-plane and the boundary maps to the extended real line. It never reaches $i/2$, and remains regular through $r=1$. The two $v$ roots coalesce at $v=1$ there, away from $w=0$. A small loop at the endpoint with the access path retraced moves the distinguished sheet inside. For the exterior take $t=ir$, $0<r<1/2$. Write $u=iY,\ v=-iV$. Then $Y-1/Y=r-1$ and $V-1/V=-1-r$. The positive $Y$ increases from $\rho$ and the positive $V$ decreases to $1/2$. Hence the $z$ path stays outside, remains regular, and $w^m=v+i/2$ reaches a simple zero. A small endpoint loop cycles these $m$ roots. In both arguments the small circle replaces the final part of the segment, and the loop is based just off the initial boundary point. This excludes the two extreme counts whenever they are defined.

The rational-level theorem therefore rules out rotation for this family. There is overlap with the more general necessary condition (3). Indeed the $3m$ branches at infinity are the $m$ shared ones and $m$ with just one pole in each order of the coordinates, all poles simple. Thus $d=r=3m$. Every affine branch is immersed by disjointness of the finite critical values and simplicity of the finite poles. For $D_z$ the exponent at infinity is one, and at each of the $m$ zeros of $u$ as a function of $z$ it is $1/m$ because $w$ has a simple pole with $z$ of local degree $m$ there. Hence $\deg D_z=\deg D_w=4m$, whereas $\deg G\ge4m^2+2m>8m$. This test also excludes the family.

The example compares the stated hypotheses and tests the shared-pole case. It makes no priority claim, and the three criteria leave the unrestricted algebraic-boundary problem unresolved.

For comparison, the later [#16575](https://github.com/OpenRSI-Foundation/physics-commons/issues/16575) addresses the mixed separating case under double transitivity. Here we expand the continuation and crossing arguments in [#16394](https://github.com/OpenRSI-Foundation/physics-commons/issues/16394). No priority is claimed for the double-transitivity criterion.

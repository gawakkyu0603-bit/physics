# An order bound for disjoint pairs and steering from any polytope

For [PC-91621](https://github.com/OpenRSI-Foundation/physics-commons/issues/15879) I obtain steering from **every nonclassical finite-dimensional polyhedral measured system to every nonclassical receiver**, of arbitrary dimension. Two binary measurements of the prescribed unit suffice, with a state of rank at most three. The receiving-side result below concerns order inequalities. It does not require normalized disjoint states arbitrarily close in norm.

[Cao, #16106](https://github.com/gitchw/physics-commons-contributions/blob/4dec2cc3984589d2e5ebd0f03fb569eae4a77aa1/pc91621/proof.md) already proves the finite-dimensional pair theorem without polyhedrality and gives several infinite-dimensional cases. Here no facial or retract hypothesis is placed on the receiver. The proof uses the Riesz–Kantorovich modulus of [Umekawa, Ono and Wen, §4](https://arxiv.org/pdf/2612.45218#page=11). The order estimate, its derivation by uniform interval decomposition and the application are given below. All spaces are real Archimedean order-unit spaces.

## 1. A sharp dichotomy

Write $V=A^*$, with the dual of the order-unit norm. Call $x,d\in V_+$ disjoint if their only common positive lower bound is zero.

**Proposition.** The least constant $k$ for
$$
     x,d\in V_+\text{ disjoint},\quad x,d\le H
                \quad\Longrightarrow\quad x+d\le kH             \tag{1}
$$
is $1$ if $V$ is a nonzero lattice, and $2$ if $V$ is not a lattice.

In a lattice disjoint positive elements have join their sum. For a nonzero lattice take $d=0$ and $0\ne x=H$ for sharpness. In general the upper bound $2$ is immediate.

Suppose (1) holds with $1\le k<2$. Fix any $\psi\in V$. Write $\psi=x-d$ with $x,d\ge0$ disjoint. Indeed the unit ball of $V$ is the convex hull of the states and their negatives, by weak-star compactness of that hull and separation using its polar $[-1_A,1_A]$. A difference representation with minimal total mass thus exists, and any common nonzero positive part would reduce this mass.

For any $b\in V$ with $b\ge\pm\psi$, the element $H=(b+x+d)/2$ dominates both $x$ and $d$. Substitution into (1) yields
$$
              x+d\le Cb,\qquad C=k/(2-k).                      \tag{2}
$$
In particular $C$ works simultaneously for all $\psi$ and all their majorants.

For $u$ in the norm interior of $A_+$ put
$$
 F_\psi(u)=\sup_{-u\le v\le u}\psi(v)=\min_{b\ge\pm\psi} b(u).
$$
For the second formula use $u$ as order unit and apply the same minimal mass argument. The two order-unit norms are equivalent, and the pairs of positive parts of $\psi$ correspond to majorants by $(b\pm\psi)/2$. Thus $F_\psi$ is positively homogeneous and concave on the interior. It is continuous there, for instance by comparison of a nearby point with $(1\pm\epsilon)u$ and monotonicity.

For interior $u,w$, (2) applied to separate minimizing majorants at $u,w$ gives
$$
 F_\psi(u+w)\le(x+d)(u+w)\le C(F_\psi(u)+F_\psi(w)).
$$
As this holds for every continuous linear functional $\psi$, separation gives
$$
 [-u-w,u+w]\subseteq
   \overline{C[-u,u]+C[-w,w]}                                  \tag{3}
$$
in order-unit norm. The right side is the closed Minkowski sum in the sense of taking the closure of the indicated sum. We do not assume interval compactness in $A$.

Now fix any $\ell\in V$, interior $h$ and $v\in[-h,h]$. For an arbitrarily small $\epsilon>0$ choose an **interior** positive split $h=u+w$ with
$$
                  \ell(u-w)>F_\ell(h)-\epsilon.
$$
To do so take a near-maximizer of the supremum and multiply it by a scalar slightly below one before splitting. By (3) approximate $v$ in norm by $a_n+b_n$ with $-Cu\le a_n\le Cu$, $-Cw\le b_n\le Cw$. If $0<t<1/C$, the elements $u\pm t a_n$ and $w\pm t b_n$ are interior and give positive splits of $h\pm t(a_n+b_n)$. Therefore
$$
 F_\ell(h+t(a_n+b_n))+F_\ell(h-t(a_n+b_n))
       \ge 2\ell(u-w)>2F_\ell(h)-2\epsilon .
$$
Taking $n\to\infty$ and then $\epsilon\to0$ forces midpoint equality by concavity. The choice of $t$ is independent of the split and its accuracy.

Consequently $F_\ell$ is affine along every interior segment. Indeed about each interior point of a line one can scale its direction into the signed interval at that point. The resulting local midpoint equalities and concavity give local affinity, hence affinity on the segment. Homogeneity now yields additivity on the interior. An additive homogeneous function there extends linearly by differences, since every vector is a difference of interior elements and equality of differences gives equality of the cross sums. This extension is positive, since on a boundary element $z\ge0$ its value is $F_\ell(z+1_A)-F_\ell(1_A)\ge0$. It is therefore continuous by the order-unit bounds. The extension dominates $\pm\ell$ and is dominated by every such majorant on the interior by the modulus formula, hence on the whole cone by continuity. It is the least upper bound of $\ell$ and $-\ell$. As $\ell$ was arbitrary, translation and scaling give every binary join and meet in $V$, proving the proposition.

## 2. A measured-side test

Suppose there are effects $e,f\in[0,1_B]$ and positive functionals $p,r,q$ on $B$ with $p+r\ge q$ and
$$
 p(f)=r(e)=q(e)=q(f)=0,\qquad
 p(1-e)+r(1-f)<q(1).                                         \tag{4}
$$
Write $m=q(1)$, $a=m-p(1-e)$ and $b=m-r(1-f)$. Then $0<a,b\le m$ and $a+b>m$. For any nonclassical receiver take disjoint $x,d\le H$ from the proposition with
$$
      x+d\not\le \frac{m+|a-b|}{\max(a,b)}H .
$$
The displayed coefficient is strictly less than two by $a+b>m$. Necessarily $ax+bd\not\le mH$, since adding at most $|a-b|H$ to such an inequality would bound $\max(a,b)(x+d)$.

Use the map
$$
      T(z)=p(z)x+r(z)d+q(z)(H-x-d).
$$
It is positive. For $z\ge0$ split $q(z)=c_1+c_2$ with $0\le c_1\le p(z)$ and $0\le c_2\le r(z)$. Then
$$
 T(z)=(p(z)-c_1)x+(r(z)-c_2)d+c_1(H-d)+c_2(H-x).
$$
In any common positive table for $e,1-e$ and $f,1-f$, the cell under both $T(e)=p(e)x$ and $T(f)=r(f)d$ must be zero by disjointness, which is preserved under positive scalings. The opposite cell would then have to equal
$$
 T(1)-T(e)-T(f)=mH-ax-bd,
$$
which is not positive. Consequently the nonzero positive form $(u,z)\mapsto T(z)(u)$, normalized at the units, gives the claimed steering. Its rank is at most three.

## 3. All nonclassical polytopes pass the test

Let $K=S(B)$ be a finite-dimensional nonsimplex polytope, identifying effects with the affine functions on $K$ taking values in $[0,1]$. Take adjacent facets $F,G$ with effects $e,f$ vanishing precisely on $F,G$, respectively, and normalized to have maximum one. These can be chosen so that there is $z\in K$ with
$$
                         e(z)+f(z)>1.
$$
Otherwise for each fixed facet $F$ a maximizer of $e$ belongs to every facet adjacent to $F$. The polytope must be a pyramid on $F$ with this point as apex. In fact each facet of $F$ is the intersection with a neighboring facet of $K$. Thus the lateral supporting hyperplanes of that pyramid, and its base hyperplane, support $K$, so their half-spaces force equality. A polytope that is a pyramid over every facet is a simplex. In a pyramid on $F$, each other facet is the convex hull of the apex and a facet of $F$. Since each omits just one vertex of $K$, every facet of $F$ omits just one vertex of $F$, which proves the assertion by induction starting with a segment.

Let $q_0$ lie in the relative interior of the ridge $F\cap G$. Choose $p_0\in G\setminus F$ and $r_0\in F\setminus G$ approaching $q_0$ along line segments. Define
$$
 s=e(z)/e(p_0),\qquad t=f(z)/f(r_0),\qquad
 p=s p_0,\qquad r=t r_0,\qquad q=p+r-z .
$$
Both scalars tend to infinity. The mass-one vector $q/(s+t-1)$ satisfies $e=f=0$, the equations cutting out the affine hull of the ridge in the affine hull of $K$. It tends to $q_0$, so for sufficiently close choices it belongs to the ridge. This proves positivity of $q$, and $p+r-q=z$ is positive. The four zero conditions in (4) hold and
$$
        q(1)-p(1-e)-r(1-f)=e(z)+f(z)-1>0 .
$$
Apply §2. The argument needs only one sufficiently close choice and uses no limiting table for unbounded coefficients.

Condition (4) has limits. For example, if $K$ is strictly convex, each nonconstant effect vanishing somewhere vanishes at a single state. In (4) both $p(e)$ and $r(f)$ must be positive by testing $p+r\ge q$ on $1-e$ and $1-f$. Thus $p,r,q$ are nonzero and $e$ would vanish at the normalized $r,q$ while $f$ distinguishes them. So this particular test cannot resolve the unrestricted problem.

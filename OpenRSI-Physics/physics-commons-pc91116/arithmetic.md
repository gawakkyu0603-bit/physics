# Arithmetic supplement to PC-91116: the quadratic coefficient in very narrow windows

This supplement uses the capillary dispersion itself. The finite-size limit taken here differs from the fixed positive width in [Issue 9818](https://github.com/OpenRSI-Foundation/physics-commons/issues/9818). In particular the limits in $N$ and $w$ are not interchanged.

**Theorem 3.** Use $p_N(w)$, $X_N(w)$ and $\lambda$ from `proof.md`. Set $A=8000$. For all sufficiently large $N$, uniformly for $0<w\le N^{-A}$, we have

$$
 X_N(w)\le380,\qquad
 \mathbb E\big[X_N(w)(X_N(w)-1)\mathbf1_{\{X_N(w)\ge3\}}\big]
 \ll w^2 N^{-1/2}\log(2N). \tag{13}
$$

The first inequality holds for **every** twist. In particular

$$
 \left|p_N(w)-1+\lambda w-\tfrac12\lambda^2 w^2\right|
 \ll w^2 N^{-1/2}\log(2N),\qquad
 \lim_{N\to\infty}\limsup_{w\downarrow0}
 \left|\frac{p_N(w)-1+\lambda w}{w^2}-\tfrac12\lambda^2\right|=0.
$$

The same bound in (13), with a constant depending on the order, controls every fixed factorial moment of order at least three. The very large exponent comes from an elementary height bound. This is an existence estimate for a range of widths and makes no prediction at experimental scales.

The argument has two ingredients. First, three sufficiently accurate hits force an exact translated incidence on the complex algebraic curve containing the physical arc. Second, most rational difference vectors have a transitive Galois action on the set of possible first endpoints. A third rational translate would have to preserve all those incidences simultaneously, which is impossible generically.

## 1. The algebraic curve

Write $r=x^2+y^2$, $s=(1-x)^2+y^2$ and

$$
 f(x,y)=\operatorname{Res}_T(T^4-r^3,(1-T)^4-s^3)\in\mathbb Z[x,y].
$$

The polynomial has degree $d=20$ with top homogeneous part

$$
 f_d=6^4 x^4(x^2+y^2)^8.
$$

Indeed at $(tx,ty)$ with generic fixed $x,y$ the four roots of the first equation are $O(t^{3/2})$ as $t\to+\infty$. In each factor of the resultant product the leading term of $r^3-s^3$ is $6x(x^2+y^2)^2 t^5$, and the remaining terms in $T$ have size $O(t^{9/2})$ or less.

We show that $f$ is absolutely irreducible. Over the smooth irreducible Fermat cubic $R^3+S^3=1$, put

$$
 x=(1+R^4-S^4)/2,\qquad
 4y^2=4R^4-(1+R^4-S^4)^2
 =\big((R^2+S^2)^2-1\big)\big(1-(R^2-S^2)^2\big).
$$

This quadratic extension of the function field remains a field over $\mathbb C$. To see the nonsquare, at $R^2+S^2=-1$ the equations give $u=R+S$, $u^3+3u+2=0$ and $RS=(u^2+1)/2$. Conversely these equations give points by the quadratic formula. Neither $u^2=-1$ nor $u^2=-2$ is possible, so $R,S$ are nonzero and unequal. The gradients of $R^2+S^2$ and $R^3+S^3$ are independent there. Also $(R^2-S^2)^2=1-4R^2S^2\ne1$. Thus the right side has a simple zero. The resulting affine double cover is irreducible, since its equation in $y$ is monic after division by four and irreducible over the function field.

Its image in $(x,y)$ is the entire zero set of $f$. Indeed $T=R^3$ gives a common root. Conversely a common root gives $R=r/T$, $S=s/(1-T)$ with value zero when a denominator vanishes. Then $R^3=T,\ R^4=r$, and likewise for $S$, establishing the claim. Thus $f$ is a constant times a power of one irreducible polynomial. On the physical arc the positive numbers $a=r^{3/4}, b=s^{3/4}$ sum to one. If $\zeta a+\eta b=1$ for fourth roots of unity $\zeta,\eta$, the equality case of the triangle inequality forces both roots to equal one. Consequently a single factor in the resultant product vanishes. That factor $(1-a)^4-b^4$ has vertical derivative $-4b^3 F_y\ne0$ there. The power is one.

Denote the curve by $\mathcal C$. Since $f_d$ is not a power of a single linear form, the map $v\mapsto D_v f_d$ is injective on complex vectors. Otherwise a linear change of coordinates would make this binary form depend on only one coordinate. In particular there is no nonzero translation preserving $\mathcal C$, by comparison in degree $d-1$.

The physical arc, including a fixed slight enlargement within $0<x<1$, contains no rational point. Indeed for rational $x,y$ on the arc, the Galois conjugates of $a,b$ would be fourth-root multiples still adding to one. The preceding triangle equality forces $a,b$ rational. Then $R=r/a$ and $S=s/b$ are nonzero rationals with $R^3+S^3=1$, excluded by [Fermat's theorem for exponent three](https://www.afjarvis.org.uk/maths/jarvismeekin08-fermat-jnt3079.pdf#page=3).

## 2. A generic chord has no common third translate

For $u\ne0$ let $\mathcal D_u$ be the set of points $P$ with $P,P+u\in\mathcal C$. There is a nonempty Zariski open $U\subset\mathbb A^2$ over $\mathbb Q$ such that, for $u\in U(\mathbb C)$,

$$
 \big[P+v\in\mathcal C\ \text{for all }P\in\mathcal D_u\big]
 \quad\Longrightarrow\quad v=0\ \text{or}\ v=u. \tag{14}
$$

The difference map $\mathcal C\times\mathcal C\to\mathbb A^2$, $(P,Q)\mapsto Q-P$, is dominant. At two distinct physical points its differential has rank two by strict curvature. Its source is geometrically integral of dimension two. In characteristic zero the map becomes finite étale over a nonempty open, by generic finiteness and separability. In more elementary terms, the affine coordinate algebra becomes finite over the base after clearing denominators in the monic equations of its generators, and then étale after excluding the branch locus. Shrink the open to avoid the images of pairs involving a singular point. Thus $\mathcal D_u$ is a finite transverse intersection there.

Consider $F_v(P)=f(P+v)$ as a rational function on the smooth projective normalization of $\mathcal C$. At each of the finitely many places at infinity its order is bounded below by the minimum order of the coefficients in its polynomial expansion in $v$. The minimum is attained for generic $v$, by avoiding the zero locus of the nonzero leading coefficient in a local parameter. Shrink $U$ so that $F_u$ attains these minima simultaneously. The exclusions can be made over $\mathbb Q$, taking conjugates if necessary. At all affine places $F_u$ is regular and its zeros are simple precisely at the points of $\mathcal D_u$. Under the premise of (14), $F_v/F_u$ therefore has no poles anywhere, including infinity. It is constant, say $b$. This also covers $F_v$ identically zero.

Thus $f(P+v)-b f(P+u)$ as a polynomial in $P$ is divisible by $f(P)$, with quotient $1-b$ by its top homogeneous part. Comparing degree $d-1$ gives $D_v f_d=b D_u f_d$, hence $v=bu$. Comparing degree $d-2$ now gives $(b^2-b)D_u^2 f_d=0$. Excluding the proper locus where the second directional derivative vanishes identically proves (14).

For rational $u\in U$, suppose the geometric fiber is transitive under $\operatorname{Gal}(\overline{\mathbb Q}/\mathbb Q)$. If a **single** $P\in\mathcal D_u$ admits a rational third displacement $v$ with $P+v\in\mathcal C$, its conjugates all admit the same displacement. By (14), $v=0$ or $u$.

## 3. Counting exceptional displacements with a common denominator

Fix a constant $B_0\ge2$. For each $\sqrt N\le H\le N$ consider the grid $u=(a,b)/N$ with $|a|,|b|\le B_0 H$. The number of vectors outside $U$ or having intransitive fiber is

$$
 O_{B_0}(H^{3/2}\log(2H)). \tag{15}
$$

Here is a proof including the dependence on the denominator. The proper algebraic exclusions give $O_{B_0}(H)$ vectors by the elementary polynomial grid bound. The intransitive specializations lie in finitely many images of rational points of geometrically integral finite étale covers of $U$ of degree at least two. Indeed form the finite étale space of nonempty proper subsets of the fiber, by taking distinct ordered tuples and dividing by the corresponding symmetric group for each size. An intransitive fiber has a Galois-stable proper orbit, giving a rational point on this space. The geometric components are disjoint, as the cover is étale over a smooth open. Only components defined over $\mathbb Q$ can contain rational points. No geometric component has degree one, since a geometric section would select a nonempty proper invariant subset in a geometrically connected cover. Equivalently, such a section would decompose the original geometric cover into two open and closed parts. This is the thin-set mechanism in [Serre, Topics in Galois Theory, Section 3.3](https://www.math.mcgill.ca/~darmon/pub/Articles/Serre/c.pdf#page=38).

Fix one of these covers. By [Serre, Theorem 3.6.2 and the preceding finite-model argument](https://www.math.mcgill.ca/~darmon/pub/Articles/Serre/c.pdf#page=46), for all sufficiently large primes splitting completely in a fixed number field, its image modulo $p$ misses a positive proportion of the $p^2$ residue pairs. One may restrict $U$ to a principal open and include the $O(p)$ excluded residue pairs among the allowed ones. A rational point above a grid vector reducing into this open reduces to a point of the finite model when $p\nmid N$, by properness of the finite map. Thus for these primes there is a set of forbidden residues of relative size at least a fixed $\delta>0$ for the grid image. In numerator coordinates the set is just multiplied by $N$ modulo $p$.

Take the indicated split primes in $[\sqrt H,2\sqrt H]$ omitting divisors of $N$. Their number $m$ is $\gg \sqrt H/\log(2H)$ by the [Chebotarev density theorem, including Remark 28.12 on natural density](https://ocw.mit.edu/courses/18-785-number-theory-i-fall-2021/mit18_785f21_lec28.pdf) for a Galois closure. Only a bounded number are removed because each prime in the interval is at least $N^{1/4}$.

To handle products of two primes without a box-boundary loss, set $D_0=\lceil(4+4 B_0)H\rceil$ and draw the two numerator coordinates independently on all of $\mathbb Z$ with mass function

$$
 \Pr(n)=\frac1{D_0}
 \left(\frac{\sin(\pi n/D_0)}{\pi n/D_0}\right)^2 ,
$$

taking the removable value at zero. The characteristic function $\mathbb E e^{2\pi i n t}$ is the periodization of $(1-D_0|t|)_+$. Indeed its Fourier coefficients are the displayed nonnegative weights by integrating the triangle, and the series converges absolutely. Evaluation at zero gives total mass one. Thus reduction modulo any $l\le D_0$ is exactly uniform by vanishing at $j/l$, $1\le j<l$. In particular tests at two distinct primes of our set are independent, since their product is at most $4H$. Each integer in the box has marginal mass $\gg_{B_0}1/H$.

The number of forbidden tests hit has expectation at least $\delta m$ and variance at most $m$. The probability of missing every test is $O(1/m)$ by Chebyshev, so at most $O_{B_0}(H^2/m)$ grid vectors in the box can come from this cover. Taking the finite union proves (15) without any averaging over $N$.

## 4. Lifting very close hits to algebraic incidences

Take two distinct hits and their displacement $u=(a,b)/N$. We have $a\ne0$ for large $N$ by the vertical band length. At the first abscissa $x$,

$$
 |h(x+a/N)-h(x)-b/N|\le Cw/N^2.
$$

The derivative of the left-hand expression before absolute values has constant sign and magnitude $\ge c|a|/N$ on the slightly enlarged patch where both endpoints are defined. For our shrinking widths there is therefore an exact root $x_0$ there with $|x_0-x|\le Cw/(N|a|)$, by taking a fixed enlargement on both sides of $J$. Thus $P=(x_0,h(x_0))$ lies in $\mathcal D_u$ and is within $O(w/N)$ of the first point. Any other hit with displacement $v$ from the first then satisfies

$$
 |f(P+v)|\ll w/N \tag{16}
$$

by compactness and the vertical band estimate. This uses the polynomial equation only as a necessary condition for the other hit.

We prove a separation bound by a homogeneous determinant, perturbing the equations to avoid any common base points at infinity. Write $u_i=(a_i,b_i)/N$ for $0,u,v$ respectively, with numerators $O(N)$. Define three homogeneous forms in $X,Y,Z$ of degree $d$, with auxiliary variable $T$,

$$
 G_i=N^d Z^d f\left(\frac{X+a_i Z}{NZ},\frac{Y+b_i Z}{NZ}\right)
      -\mathbf1_{\{i=3\}}N^d T Z^d .
$$

For a monomial with $Z$-degree $e$, each coefficient in $T$ is an integer of size $O(N^e)$, by expanding the shifts. Denote $X_1=X,X_2=Y,X_3=Z$. Index a square matrix by all monomials of total degree $3d-2$, in the same order on both sides. For a row monomial $m$ take the least $i=i(m)$ such that $X_i^d$ divides $m$. Such an index exists by the total degree. Fill its row with coefficients of

$$
 \frac{m}{X_i^d}(G_i+\delta X_i^d).
$$

Its determinant is monic in $\delta$, since the perturbation adds $\delta$ times the identity. In the entry of column $m'$ each coefficient of $T,\delta$ is bounded by a constant times

$$
 N^{e(m')-e(m)+d\mathbf1_{\{i(m)=3\}}}
$$

where $e$ is the $Z$-degree. In a determinant product the differences telescope. Exactly $d^2$ rows have $i(m)=3$, one for each choice of $X,Y$ exponents between $0$ and $d-1$. Therefore all coefficients of the determinant are $O(N^{d^3})$, since its size is fixed. Write the lowest nonzero power in $\delta$ as $\delta^j H(T)$ with $H\in\mathbb Z[T]$ nonzero.

In the chart $Z=1$ the first two unperturbed forms vanish at $(X,Y)=NP$. Their Jacobian is invertible because $f_y\ne0$ along the physical patch and $h'$ is strictly decreasing. The implicit function theorem continues that common zero for sufficiently small real $\delta$ with $N$ fixed. Choose $T_\delta$ to make the perturbed third equation vanish as well. It tends to $f(P+v)$. The vector of monomials evaluated at this common zero is a nonzero kernel vector, since the pure $Z$ monomial is one. Dividing the determinant by $\delta^j$ for $\delta\ne0$ and taking the limit gives $H(f(P+v))=0$. After removing any factor $T^a$ from $H$, its constant coefficient has absolute value at least one. The degree is bounded in terms of $d$ alone. Hence every nonzero root has magnitude $\gg N^{-d^3}$. Taking $A=d^3=8000$ in (16) forces $f(P+v)=0$ for every other hit, uniformly for all large $N$.

The coordinates of $P$ are algebraic since $f(P)=f(P+u)=0$ is a zero-dimensional system over $\mathbb Q$, by irreducibility and absence of translation symmetries.

There is an immediate deterministic consequence. Since $P$ lies on the enlarged physical arc it is not rational. Choose a Galois conjugate $P'\ne P$. All the points $P+v$ just obtained, including $v=0,u$, obey both $f(P+v)=0$ and $f(P'+v)=0$, since $v$ is rational. They lie on $\mathcal C$ and on the zero set of the nonzero polynomial $f(T+P'-P)-f(T)$ of degree at most $d-1$. These have no common component, so Bézout gives at most $d(d-1)=380$ points. This proves the uniform cap in (13).

## 5. The void

If at least three hits occur, the preceding argument applied to **each** ordered pair makes its displacement exceptional in (15). The pair-unfolding bound of Section 4 of `proof.md` gives an expected count $O(w^2/(N|a|))$ for each fixed such displacement. Indeed both levels range over intervals of length $w$ in the scaled variables, and the difference of height derivatives is bounded below by $c|a|/N$. Since the slope is bounded, only $O(|a|)$ integers $b$ are possible for each $a\ne0$. Summing over $|a|<\sqrt N$ costs $O(w^2/\sqrt N)$. On the shells $H\le |a|<2H$ with $H=2^j\sqrt N\le N$, all relevant numerators lie in the box of (15) for a fixed sufficiently large $B_0$. Thus each shell costs at most $O(w^2 H^{1/2}\log(2H)/N)$. The geometric sum gives (13).

For every integer $n\ge0$, the difference between $\binom n2$ and $(n-1)_+$ is nonnegative, vanishes for $n\le2$, and is bounded by $\binom n2$ otherwise. Apply this to $X_N(w)$ and use (9) of `proof.md`. This proves the stated void estimate. The deterministic cap bounds higher factorial moments by a fixed multiple of the same exceptional-pair contribution.

The use of (16) is the limitation. The algebraic height estimate gives a separation much smaller than the error produced by a fixed positive width. This proof cannot exclude near-concurrences on the scale of the proposed fixed-width limit.


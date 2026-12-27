# The typical loss of spectral resolution

A supplement to *Beyond the leading ice-line resolution law*, on [PC-91145](https://github.com/OpenRSI-Foundation/physics-commons/issues/10150).

## 1. A limit distribution

Retain the notation of the [main proof](solution.md). In particular $L=\log(1/d)$, $e^{-2y}=(3/2)d^2(y-1/2)$ and $\mathcal B=1/(3\pi d^3y^2)$. The main proof gives the sharp uniform scale of the integer effect. We now study its size at a typical diffusivity. The randomness below comes solely from sampling the parameter $d$.

**Theorem.** Take $d$ uniformly in $[\delta,2\delta]$. As $\delta\downarrow0$,
$$
 X_d=\frac{\mathcal B-M(d)}{\mathcal B^{3/5}}
     \ \Longrightarrow\ X.
$$
The limit is positive and finite almost surely. Its continuous distribution function is
$$
 \Pr(X\le s)=\Pr\{\Lambda+\xi \text{ meets }\Omega_s\},
 \qquad
 \Omega_s=\{(x,t):0<x<s,\ |t|<b x^{3/2}\},\qquad
 b=\frac{\sqrt2}{3\pi},\quad s>0.                                  \tag{T1}
$$
Here $\Lambda$ is a random covolume-one planar lattice with invariant probability measure, and $\xi$ is uniform modulo $\Lambda$ conditionally on it. Section 4 gives elementary coordinates for both. The two tails satisfy
$$
 \begin{aligned}
 \Pr(X\le s)&=\frac{4b}{5}s^{5/2}+O(s^5) &&(s\downarrow0),\\
 \Pr(X>s)&\sim\frac{1}{4b\,\zeta(2)}s^{-5/2} &&(s\to\infty).
 \end{aligned}                                                       \tag{T2}
$$

Thus the typical relative loss has scale $\mathcal B^{-2/5}$ in the sense that its ratio to this scale lies in $[1/K,K]$ with limiting probability tending to one as $K\to\infty$. This is much smaller than the sharp uniform scale $(dL)^{2/3}$ in the main proof. Measurability follows already from the original problem. At fixed $N$ the stationary equations, distinctness, strict spectral test and profile tests are first-order conditions over the reals on polynomials, so the set of successful $d$ is semialgebraic by quantifier elimination. Taking the supremum over a countable set preserves measurability.

For context, planar lattice counting laws under a random shear have a substantial literature, for example [Marklof and Strömbergsson, §6](https://annals.math.princeton.edu/wp-content/uploads/annals-v172-n3-p12-p.pdf). Here the center of the counting window, the shear and the scale all vary with the same physical parameter. We prove the required joint convergence directly by subdividing into Farey intervals. We also include the short derivation of the lattice integration formulas used below.

## 2. Sharper local estimates

Write $\epsilon=u_*$, $r=\pi/(2\epsilon)$, and let $\mathcal K$, $D_N$, $\theta$ and $q$ have the meanings in §§3–4 of the main proof. As there, $N\ge\kappa H$ for fixed $0<\kappa<1/(3\pi)$, $H=d^{-3}L^{-2}$. For bounded $z$ we improve (6) to
$$
 \begin{aligned}
 D_N(z)&=-z+q\sin(\theta+z)+O(d^2 L^3),\\
 D_N'(z)&=-1+q\cos(\theta+z)+O(d^2 L^3).
 \end{aligned}                                                       \tag{T3}
$$

**Amplitude.** Write $R(u)$ for the homogeneous solution in angular variables and set $\rho=R'/R$, $\eta=\rho+1/d-\tfrac12\tan u$. On a fixed small compact neighborhood of zero $\eta=O_{C^3}(d)$ by ZC (11), where ZC is [Zhang and Cui's note](https://github.com/DelicateNorman/ice-line-resolution/blob/03ec2a445d3d047b6beb6c45f1358c667563a808/proof.md). The equation for $\sqrt{\cos u}\,R$ gives
$$
 \eta=\frac d2(\eta'+\eta^2+V),\qquad
 V=\tfrac12+\tfrac14\tan^2u.
$$
Hence $\eta=dV/2+O_{C^2}(d^2)$. With $B(u)=R(-u)$ define
$$
 J=B'/B-\rho=2/d+O_{C^2}(d),\qquad
 h=\tfrac12(B'/B+\rho)=\tfrac12\tan u+O_{C^2}(d^2)
$$
using evenness of $V$. Therefore
$$
 A=\tfrac34U-\frac{U'-hU}{2J}
   =\tfrac34U-\tfrac d4(U'-\tfrac12U\tan u)+O_{C^2}(d^3).
$$
Moreover the exact expression $C_0=(U-A)e^{2u/d}R(u)/R(-u)$ has exponential ratio
$\exp(\int_{-u}^u\eta(t)\,dt)=1+O(d|u|)$. At $u=\epsilon\sim dL$ we get
$$
 A'=-3\epsilon/4+3d/8+O(\epsilon^3),\quad
 A''=-3/4+O(\epsilon^2),\quad C_0=1/4+O(\epsilon^2).
$$
Here $U-s$ is even and $O_{C^2}(d^2)$, with $s=1-\sin^2 u/2$. Using $C_0'=O(\epsilon)$, $C_0''=O(1)$ in the calculation of (4) now gives
$$
 \epsilon/d=y+O(\epsilon^2),\quad
 \mathcal K=(3/2)\epsilon/d+O(L\epsilon^2),\quad
 \frac{s(\epsilon)}{\pi d^2\mathcal K\sin(2\epsilon)}
   =\mathcal B(1+O(\epsilon^2)).                                    \tag{T4}
$$

**Tail.** For the first line of (T3) the remaining errors in §4 of the main proof are
$O(1/(Nd)+u^2+u/(d^2N)+1/(Nu))=O(d^2L^3)$. For the second, use the same notation $m,\lambda,P,Q$ there. The identities
$$
 P''=\tan u\,P'-\lambda P,\qquad
 Q''=(s\cos u)'P+s\cos u\,P'
$$
and the estimates for $v,v'/m$ give
$$
 (PQ)''=-\frac{4s}{\pi}\sin(2mu)+O(u/m+m^{-2}).
$$
Indeed the leading term is $4s\cos u\,PP'$ and the lower order coefficients multiplying $P^2$ or $(P')^2/m^2$ are $O(u)$, with an additional $O(m^{-2})$ error from the leading coefficient. Weighting as in §4 gives
$$
 F''-F_N''=-\frac{2s}{\pi d^2}
  \sum_{k>N}\frac{\sin((4k+1)u)}{k+1/4}
       +O(d^{-2}u N^{-1}+d^{-4}N^{-2}).
$$
The series equals $\cos((4N+3)u)/(2N\sin(2u))+O(N^{-2}u^{-2})$ by the same two geometric sum bounds. This locally uniform formula and (T4) prove (T3). In particular $d^2L^3=o(\mathcal B^{-3/5})$.

**Dependence on $d$.** We also need
$$
 \epsilon'(d)\sim L,\qquad \frac{dr}{dd}\sim-\frac rd,\qquad
 \left|\frac{d\mathcal B}{dr}\right|=O(\mathcal B/r).               \tag{T5}
$$
These estimates use derivatives with respect to the parameter. To justify them, set $\sigma=\partial_d\rho$. Differentiating the homogeneous equation gives
$$
 \sigma'=-2d^{-3}+(\tan u-2\rho)\sigma,\qquad
 \sigma(u)=2d^{-3}\int_u^{\pi/2}
             \frac{\cos t\,R(t)^2}{\cos u\,R(u)^2}\,dt .
$$
In this display the prime is angular. The boundary term vanishes by regularity of $R$ at the pole, also immediate for each $d$ by ZC §8's positive hypergeometric series. Uniformly for $u$ near zero and $0\le t-u\le c_0$ with $c_0$ small and fixed, the integrand is $e^{-2(t-u)/d}(1+O(d(t-u)))$ by the bound on $\eta$. The rest is exponentially small by monotonicity of $R$. Hence $\sigma=d^{-2}+O(1)$ and $\sigma'=O(1/d)$ by its differential equation.

Consequently $\partial_d h=O(1)$, $\partial_d J=-2/d^2+O(1)$, and the angular derivatives of these parameter derivatives are $O(1/d)$. The exact formula for $A$ with $J,h$ now gives $\partial_d A,\partial_d A'=O(1)$. The ratio in $C_0$ uses $\partial_d\eta=\sigma-d^{-2}=O(1)$, so $\partial_d C_0,\partial_d C_0'=O(1)$ as well. In $F'=A'+e^{-2u/d}(2C_0/d-C_0')$ this gives, at $u=\epsilon$,
$$
 \partial_d F'=O(1)+(-A')\big[2\epsilon/d^2+O(1/d)\big]\sim 3L^2/2 .
$$
Implicit differentiation at the critical point proves the first two parts of (T5). The last follows from (1) by implicit differentiation of $y$.


## 3. Counting candidate indices

Set
$$
 W=\mathcal B^{3/5},\qquad Q=W/r,\qquad J_0=\mathcal B/r .
$$
For integer $N,j$ consider the points
$$
 (x,t)=\left(\frac{J_0-j}{Q},\ Q(N+3/4-jr)\right).                 \tag{T6}
$$
They form an affine unimodular lattice. Whenever $(x,t)$ stays bounded, $N/\mathcal B\to1$ and
$$
 \frac{\mathcal B-N}{W}=x+O(1/W),\qquad
 (q-1)\mathcal B^{2/5}=x+o(1),\qquad W\theta=2\pi t .              \tag{T7}
$$
Indeed the small phase representative is $4\epsilon(N+3/4-jr)$. This change of variables explains the scale $W$. A relative loss of order $W/\mathcal B$ permits a phase of order $(W/\mathcal B)^{3/2}$ by the quartic profile. With $W$ candidate indices, the product $W(W/\mathcal B)^{3/2}$ is of order one at $W=\mathcal B^{3/5}$.

For any fixed $s>0$ the following implications hold as $d\downarrow0$.

* Points of (T6) in any fixed compact subset of $\Omega_s$ eventually give successful indices with $(\mathcal B-N)/W<s$.
* If $X_d\le s$, there is a point of (T6) whose distance to $\overline{\Omega_s}$ tends to zero.

To check this, repeat §5 of the main proof with $\epsilon$ as a **scaling parameter** replaced by $1/W$, retaining the exact $\epsilon$ in the phase and in the center. Indeed (T3) has errors $o(1/W)$. For a successful index with $(\mathcal B-N)/W\le s$, (T3) at the intermediate critical point implies $q\ge1-o(1/W)$, so $(q-1)W^{2/3}$ is bounded. The same cosine and sine tests then force $z=O(W^{-1/3})$ and $\theta=O(1/W)$. Taking $j$ for this principal phase gives bounded $(x,t)$. For any converging sequence of bounded points the local profile in (8) now has limiting coefficients $a=\lim x$ and tilt $2\pi\lim t$, by (T7). Thus success requires $a\ge0$ and $|2\pi\lim t|\le(2\sqrt2/3)a^{3/2}$, with strict inequality sufficient. Applying this at $N=M$ proves the second assertion by subsequences. The first follows by compactness and the sufficiency test, which also checks the global temperature and stability conditions.

## 4. Joint limit of the lattice and the translation

We give explicit coordinates for the limiting probability. Take
$$
 0<X,Y\le1,\qquad X+Y>1,\qquad 0<\rho_0<1
$$
with joint density
$$
 \frac{dX\,dY\,d\rho_0}{\zeta(2)XY}.                              \tag{T8}
$$
For this section $X,Y$ are basis parameters. Form the two columns
$$
 v=(X,\rho_0/Y),\qquad w=(Y,-(1-\rho_0)/X) .
$$
Use the lattice they span and translate it by $\gamma_1v+\gamma_2w$ for independent uniform $\gamma_1,\gamma_2$ on $[0,1)$, independent of the basis. The columns have determinant $-1$.

We prove directly that (T6) converges to this law. By (T5) we may use $r$ as the integration variable. Its range has length comparable to its lower endpoint, which tends to infinity. The density $|dd/dr|/\delta\sim d/(r\delta)$ has relative variation $o(1)$ on each unit interval uniformly throughout this range. We can discard the two incomplete intervals with total probability $o(1)$. It suffices to prove convergence under uniform measure on any $[m,m+1]$ for integers $m\to\infty$. Throughout this interval
$$
 \mathcal B\sim C m^3\log m,\quad Q\asymp m^{4/5}(\log m)^{3/5},
 \qquad J_0'=O(J_0/m)
$$
by (T5) and §7 of the main proof, where now the prime means $d/dr$.

Set $n=\lfloor Q(m)\rfloor$ so $Q(r)/n\to1$ uniformly. Subdivide the unit interval by all reduced fractions of denominator at most $n$, translated by $m$. For neighboring fractions $a/q_1<a'/q_2$ including the integer translation, write
$$
 r=a/q_1+\rho_0/(q_1q_2).
$$
The denominator pairs occur once each with $q_1,q_2\le n$, $q_1+q_2>n$, $\gcd(q_1,q_2)=1$, and $a'q_1-aq_2=1$. For completeness, starting with $0/1,1/1$, a pair of determinant one has intermediate reduced fractions given by positive coprime integer combinations of the columns, since the inverse matrix is integral. The smallest intermediate denominator is $q_1+q_2$, attained at the mediant. Inserting these successively proves the neighbor rule. Conversely for every allowed denominator pair the determinant equation has a unique solution with $0\le a/q_1<1$ before translation, and it gives neighbors by the same denominator bound.

A basis of (T6) before translation is precisely $v,w$ above with $X=q_1/Q(r)$, $Y=q_2/Q(r)$. Indeed use $(j,N)=(-q_1,-a),(-q_2,-a')$ for the linear part. The offset $(J_0/Q,3Q/4)$ has coordinates
$$
 \gamma_1=(1-\rho_0)J_0/q_1+3q_2/4,\qquad
 \gamma_2=\rho_0 J_0/q_2-3q_1/4\pmod1 .                            \tag{T9}
$$

First consider basis variables alone. The measure of each interval is $1/(q_1q_2)$ and $\rho_0$ is uniform therein. Pairs with $\min(q_1,q_2)<\eta_0 n$ have total mass $O(\eta_0)$ for $0<\eta_0<1/2$, by summing over the smaller denominator and at most that many choices of the larger. On the remainder replace $Q$ by $n$ in the basis with error $o(1)$. Weighted coprime Riemann sums yield (T8). Indeed the indicator for coprimality is $\sum_{k\mid q_1,q_2}\mu(k)$ by Möbius inversion. Each fixed $k$ gives the usual Riemann integral times $1/k^2$, and the absolute contributions for $k>K$ are bounded by a constant depending on $\eta_0$ times $\sum_{k>K}k^{-2}$. The coefficient is therefore $1/\zeta(2)$. Letting $\eta_0$ tend to zero also shows the total mass is one.

To prove independence it suffices, by approximation on compact subsets, to integrate a continuous basis test against every nonconstant torus character with integer frequencies $(k_1,k_2)$. Keep $\min(q_1,q_2)\ge\eta_0 n$. Replace $J_0$ in (T9) by its value at the left endpoint of each interval. The absolute error in the two coordinates is
$$
 O_{\eta_0}(J_0/(mn^3))=o(1).
$$
Then the Fourier phase in cycles is linear in $\rho_0$, with slope
$$
 \frac{J_0}{n}\left(-\frac{k_1}{q_1/n}+\frac{k_2}{q_2/n}\right).
$$
The factor $J_0/n$ tends to infinity. Off any neighborhood of the line $k_2X=k_1Y$ the integral tends uniformly to zero, by uniform continuity of the test and direct integration on short subintervals. The excluded line has zero mass in (T8), so its neighborhood can be taken arbitrarily small in limiting probability. This proves the asserted joint limit. It also rules out bias from the fixed fractional offset $3/4$.

For the limiting translated lattice the probability of meeting the boundary of $\Omega_s$ is zero. Indeed a uniform translation has expected count in any bounded Borel set equal to its area, by tiling with a fundamental cell. Thus the convergence just proved and the two implications of §3 give the limit in (T1), by exhaustion from the inside by compact sets and from the outside by shrinking closed neighborhoods. For these approximations, meeting an open set is open in basis and shift coordinates, and meeting a bounded closed set is closed at any invertible basis. The same area argument implies continuity in $s$. The tails below show that the limit is a proper distribution.


## 5. Lattice measure and the small tail

We verify the invariant measure identification and the required instance of Siegel's mean value formula. On matrices with columns $v=(X,Z)$, $w=(Y,T)$ and determinant $XT-YZ=-1$, the measure
$$
 d\nu=dX\,dY\,dZ/|X|
$$
on $X\ne0$ is invariant under determinant-one left and right multiplication. Indeed disintegrate four-dimensional Lebesgue measure by the determinant, eliminating $T$. The same calculation in other charts covers $X=0$. In (T8) we have $\rho_0=ZY$, hence the probability there is $d\nu/\zeta(2)$ restricted to the displayed region.

That region gives one basis for almost every lattice. To see this discard lattices with a horizontal or vertical vector, a countable union of null conditions. In the strip $0<X\le1$ select the smallest positive slope and the largest negative slope of lattice points, choosing primitive representatives. Both signs occur. For example, given a basis with first horizontal coordinate positive, reduce integer multiples of the second vector modulo the first so the horizontal coordinate lies in $(0,1]$. This is possible for infinitely many multiples in each direction by irrationality of the ratio of horizontal coordinates, and the vertical coordinate then grows with opposite signs in the two directions. The slope extrema exist by discreteness on compact sets.

These two vectors $v,w$ must be a basis. Otherwise an extra lattice point $av+bw$ in their fundamental parallelogram has $0<a,b<1$ by primitivity. Either this point or $v+w-(av+bw)$ has horizontal coordinate at most one, contradicting the empty sector between them. Also $X+Y>1$ by the same test on $v+w$. Conversely a basis satisfying those conditions has no intermediate slope in the strip, since such a vector would be a positive integer combination of $v,w$. Thus the region is a fundamental domain up to null sets, proving the invariant probability claim.

For any nonnegative Borel function $f$ on the plane we obtain
$$
 \mathbb E\sum_{v\in\Lambda\ {\rm primitive}}f(v)
    =\frac{1}{\zeta(2)}\int_{\mathbb R^2} f(v)\,dv .                 \tag{T10}
$$
Indeed, summing over the marked primitive column unfolds the domain for unmarked lattices to the domain for bases modulo $w\mapsto w+k v$, $k\in\mathbb Z$. Every primitive vector extends to such a basis by Bézout's identity, and those are exactly the possible changes of the second column. The domain has arbitrary $v$ with $X\ne0$ and $0\le Y/X<1$. Integration in $Y$ removes the factor $1/|X|$ by right invariance. This proves (T10), counting both signs. Summing over positive integer multiples gives the same identity for all nonzero vectors with constant one.

Let $Z_s$ count translated lattice points in $\Omega_s$, of area $A_s=(4b/5)s^{5/2}$. Averaging over the translation and then the lattice gives
$$
 \mathbb E Z_s=A_s,\qquad
 \mathbb E[Z_s(Z_s-1)]
   =\mathbb E\sum_{v\in\Lambda\setminus\{0\}}
               |\Omega_s\cap(\Omega_s-v)|=A_s^2 .
$$
Thus $A_s-A_s^2/2\le\Pr(Z_s>0)\le A_s$. This proves the first line of (T2).

## 6. Empty regions and the large tail

By diagonal determinant-one scaling and invariance, the void probability for $\Omega_s$ equals that for $R\Omega_1$, with $R=s^{5/4}$. Write $\ell$ for the shortest nonzero vector length of the lattice. If $R\Omega_1$ is empty of translated lattice points, then $\ell\le C_0/R$ for some fixed large $C_0$. Indeed choose a shortest vector, extend it to a basis and reduce the second along it until the parallel component has size at most $\ell/2$. The perpendicular component has size $1/\ell$. Since the second length is at least $\ell$, this implies $\ell^4\le4/3$. A centered fundamental parallelogram now shows that the covering radius is $O(1/\ell)$. The region $R\Omega_1$ contains a disk of fixed positive radius times $R$, proving the bound.

For large $R$ the disk of radius $C_0/R$ can contain at most one primitive pair $\pm v$, since two independent lattice vectors have determinant of absolute value at least one. Suppose such a vector has direction $e$ and length $z/R$ with $0<z\le C_0$. In the coordinates scaled down by $R$, the translated lattice lies in rows parallel to $e$ at perpendicular spacing $1/z$. Each row has spacing $z/R^2$ along itself. The transverse offset is uniform modulo $1/z$ under a uniform translation. Let $w(e)$ be the width of the projection of $\Omega_1$ on $e^\perp$. This projection is an open interval because $\Omega_1$ is connected and open.

Uniformly in the possible row shifts, the conditional void probability tends to
$$
                        (1-zw(e))_+ .
$$
In detail, if no row crosses the projection then the region is empty. If a row crosses its interior the row contains an open interval inside $\Omega_1$ of some positive length. Once the spacing is smaller than this length the region is hit irrespective of the longitudinal shift. Averaging over the transverse offset proves the claim by dominated convergence for fixed $z,e$.

To integrate this limit, count both signs by (T10) and divide by two. The preceding lower and upper tests depend only on the short vector, since for the upper bound one can allow every configuration in which no row has an open interval longer than $z/R^2$ inside the region. Thus the limit can be squeezed without any independence assumption on the other basis column. In polar coordinates, with $C_0$ enlarged so $C_0 w(e)>1$ for every direction, this gives
$$
 \lim_{R\to\infty}R^2\Pr\{(\Lambda+\xi)\cap R\Omega_1=\varnothing\}
   =\frac1{2\zeta(2)}\int_0^{2\pi}\int_0^{C_0}
               z(1-zw(e))_+\,dz\,d\theta
   =\frac1{12\zeta(2)}\int_0^{2\pi}\frac{d\theta}{w(e)^2}.          \tag{T11}
$$
Here $\theta$ can be taken as the angle of the normal to $e$. The closed convex hull of $\Omega_1$ is the triangle with vertices $(0,0),(1,b),(1,-b)$, since $x^{3/2}\le x$ on $[0,1]$. Hence
$$
 w(e)=\max\{|\cos\theta|+b|\sin\theta|,2b|\sin\theta|\}.
$$
With $t=\tan\theta$ in the first quadrant, the last integral in (T11) equals
$$
 4\left(\int_0^{1/b}\frac{dt}{(1+bt)^2}
      +\int_{1/b}^\infty\frac{dt}{4b^2t^2}\right)=\frac3b .
$$
Since $R^2=s^{5/2}$, this proves the second line of (T2) and completes the distributional result.

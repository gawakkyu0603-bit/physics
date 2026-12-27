# No loss of energy at a reservoir in the symmetric exclusion design problem

**PC-91078. Partial result.** For the continuum minimizer in [the question](https://github.com/OpenRSI-Foundation/physics-commons/issues/9553) we prove a uniform quadratic tail bound and exact saturation for every rescaling limit, even with a singular design. We also exclude atoms in the original minimizing design and in every tangent measure. We identify every homogeneous tangent and show that slow variation of the normalized endpoint mass would suffice for the stated limit. This leaves the exclusion of nonhomogeneous tangents.

## 1. Statement

Let $C,\mu,A,E$ be as in the question and let $f$ be a maximizing kernel with horizontal section energies at most $C$ and trace $C$, as constructed below. Set

$$
  m_r(B)=r^{-3/2}\mu(rB),\qquad
  f_r(x,y)=r^{-1/2}f(rx,ry),\qquad 0\le x,y\le r^{-1}.
$$

Extend by zero outside this square, and write $E_y(u)=\int_0^\infty |u_x(x,y)|^2dx$.

**Theorem.** With a constant independent of $r,y,R$,

$$
 \int_R^\infty |(f_r)_x(x,y)|^2dx \le K(y/R)^2,\qquad R\ge 2y>0. \tag{1}
$$

Every sequence $r\downarrow0$ has a subsequence with $m_r\to m$ vaguely on the closed half-line and $f_r\to u$ locally uniformly. Every such limit satisfies

$$
 E_y(u)\le C\quad(y\ge0),\qquad E_y(u)=C\quad(m\text{-a.e.}), \tag{2}
$$

and, for compactly supported continuous $\psi$ on the closed quadrant,

$$
 \lim_{r\downarrow0}\iint\psi(x,y)|(f_r)_x|^2 dx\,dm_r(y)
       =\iint\psi(x,y)|u_x|^2 dx\,dm(y) . \tag{3}
$$

Here and below limits for a selected pair are along its subsequence. If $m$ is homogeneous, i.e. $m(sB)=s^{3/2}m(B)$ for all $s>0$, then necessarily

$$
 m(dx)=\sqrt{E/C}\,\sqrt x\,dx,\qquad
 u(x,y)=\sqrt{C/E}\,\sqrt{\max(x,y)}\, A\left(\frac{\min(x,y)}{\max(x,y)}\right).
 \tag{4}
$$

Consequently, for $L(r)=r^{-3/2}\mu([0,r])$ the conjecture is equivalent to

$$
 \frac{L(sr)}{L(r)}\longrightarrow 1
 \quad\text{for each fixed }s>0. \tag{5}
$$

In particular any existing limit must have the proposed value. The equivalence also holds if (5) is required only for two multiplicatively independent scales, for example 2 and 3.

## 2. Finite-interval facts and weak equations

The starting facts are due to Zhang and Cui, [*Quiet exclusion networks*, Sections 4, 5, 7–9](https://github.com/DelicateNorman/quiet-exclusion-networks/blob/2417cf1770c0fa02d21f7d456daeda1d171de849/proof.tex). We give the necessary details to specify what is being used. Write $T(v)=\int v(x,x)dx$.

Compactness of probabilities and lower semicontinuity give a minimizer. For smooth symmetric zero-boundary tests,

$$
 C=\sup_v (2T(v)-\max_y E_y(v))=\sup_{v\ne0}\frac{T(v)^2}{\max_y E_y(v)}.
$$

Indeed, for $b<C$ compactness gives finitely many tests whose payoff vectors as the probability varies form a compact convex set disjoint from the orthant with all coordinates $\le b$. Separation gives nonnegative weights summing to one, and concavity gives a single convex combination of tests beating $b$ uniformly. The last equality follows by scaling. Thus $0<C<\infty$ by a positive-trace test and the elementary one-dimensional point evaluation bound.

Take a sequence with maximum energy $C$ and traces tending to $C$. The row bound implies uniform $1/2$-Hölder control in both variables by symmetry. Along a subsequence the kernels converge uniformly to a continuous symmetric zero-boundary $f$ with $E_y(f)\le C$ for every row by weak lower semicontinuity. In $L^2(dx\,d\mu)$ the derivatives converge weakly to $f_x$ and in fact strongly. The payoff at $\mu$ tends to $C$ and the midpoint bound by $C$ makes the derivatives Cauchy. Thus $E_y(f)=C$ $\mu$-almost everywhere. In particular there are no endpoint atoms. Optimizing in a signed perturbation by any smooth symmetric test gives the weak equation. By symmetrization, with $D_m(v,w)=\iint v_x w_x\,dx\,dm(y)$ and $v^\top(x,y)=v(y,x)$, it reads

$$
 D_\mu(f,v)+D_\mu(f,v^\top)=2T(v). \tag{6}
$$

Here $v$ need only vanish on the perimeter. Both this equation and the row energies are preserved by the stated scaling on the rescaled square.

We record two uniform bounds

$$
 \mu((a,b))\ge \frac{(b-a)^{3/2}}{6\sqrt C}, \qquad
 \mu([0,z])\le K z^{3/2}. \tag{7}
$$

The first follows from (6) on a product of identical height-one triangular hats supported on $[a,b]$, by one-dimensional Sobolev approximation and Cauchy–Schwarz. The squared norm of a hat is $(b-a)/3$, and its derivative norm is $2/\sqrt{b-a}$.

For the second, put $d(x)=f(x,x)$, $e(x)=\int f_x(x,y)^2d\mu(y)$ and $I(x)=\int f(x,y)^2d\mu(y)$. For a smooth compactly supported interior $\varphi$ set $U(x)=x+t\varphi(x)$. Compose the smooth maximizing tests with $U^{-1}$ in both variables, choosing the trace error $o(|t|)$. The trace acquires the factor $1+t\varphi'(x)$ and the energy becomes

$$
 \iint |\partial_1 f_j(x,U^{-1}y)|^2(1+t\varphi'(x))^{-1}dx\,d\mu(y).
$$

The term with factor one is at most $C$. For almost every $y$ with respect to $\mu$, shifted derivatives converge strongly in $L^2(dx)$ as $t\to0$ and $j\to\infty$ since the weak limit follows from uniform convergence and has the full allowed norm. Expanding, using dominated convergence and both signs gives $\int(2d+e)\varphi'=0$, hence $e+2d=3C$ almost everywhere by integration. Equation (6) on $(\varphi(x)+\varphi(y))f$ by strong approximation gives

$$
 I''/2=(e-2d)\,dx+C\mu .
$$

Here $|d(x)|\le\sqrt{Cx}$ and $I(x)\le x\int_0^x e(s)ds=O(x^2)$, so twice integrating introduces no affine term at zero. Comparing with this upper bound gives

$$
 C\int_0^x(x-s)d\mu(s)\le \int_0^x(3x-4s)d(s)ds=O(x^{5/2}),
$$

as desired by taking $x=2z$ for small $z$. All constants in (7) survive rescaling to subintervals of $[0,r^{-1}]$.

## 3. Testing with nonsmooth functions

For use also on rectangles, let $m$ be a finite positive measure of full interior support on an interval $J=(a,b)$, restricted to its open interior. The Dirichlet string eigenfunctions satisfy

$$
 \int_J e_i'v'\,dx=\lambda_i\int_J e_i v\,dm,\qquad v\in H^1_0(J).
$$

They form an orthonormal basis of $L^2(m)$, and $e_i/\sqrt{\lambda_i}$ form an orthonormal basis for the derivative norm on $H^1_0(J)$. This follows by the compact spectral theorem for the embedding $H^1_0(J)\to L^2(m)$ and its adjoint, using compactness by equicontinuity, injectivity by full support and density by continuous approximation. In particular

$$
 \sum_i\lambda_i^{-1}\le |J|\,m(J),\qquad
 \|e_i'\|_\infty\le \lambda_i\sqrt{m(J)}. \tag{8}
$$

For the sum apply Parseval to point evaluation, obtaining $\sum_i |e_i(z)|^2/\lambda_i\le |J|$ for each $z$, and integrate in $z$. For the derivative use the total variation bound from $-e_i''=\lambda_i e_i m$ and the zero integral of $e_i'$.

We will extend weak equations on rectangles to continuous zero-boundary test functions with square integrable section derivatives in both mixed norms $dx\,dm(y)$ and $dm(x)\,dy$, taking Sobolev sections for almost every spectator. Such tests can be approximated uniformly and in both derivative norms by finite sums of products of one-dimensional smooth Dirichlet tests. Here are details to handle singular measures. The product eigenbasis with coefficients $a_{ij}$ gives the sum of the squared derivative norms as

$$
   \sum_{i,j}(\lambda_i+\lambda_j')|a_{ij}|^2
$$

by sectionwise Parseval, where primes on eigenvalues distinguish intervals. Apply the product resolvent with factors $(1+\epsilon\lambda_i)^{-1}$ and $(1+\epsilon\lambda_j')^{-1}$. This converges in the derivative norms by the sum formula. Each one-dimensional resolvent contracts the uniform norm by truncating the minimizer of $\int|u-g|^2dm+\epsilon\int|u'|^2dx$ at $\pm\|g\|_\infty$. It tends uniformly to the identity on continuous functions vanishing at the endpoints, first on $H^1_0$ by derivative convergence, then by density. The same conclusions hold for the product by approximation by finite sums of continuous separable functions. For fixed $\epsilon$ the product series also converges uniformly under finite truncation since

$$
 \sum_{i,j}\lambda_i\lambda_j'
 \frac{|a_{ij}|^2}{(1+\epsilon\lambda_i)^2(1+\epsilon\lambda_j')^2}<\infty.
$$

This bounds uniform tails by Cauchy–Schwarz using the two point evaluation bounds in the proof of (8). Approximate the finitely many factors in $H^1_0$ by smooth compactly supported functions. The approximation proves the asserted extension, including for the diagonal source.

Thus a continuous weakly harmonic function on a rectangle, with finite mixed energies and specified continuous boundary values, is unique. In this terminology harmonic means

$$
 \iint u_x v_x\,dx\,dm(y)+\iint u_y v_y\,dm(x)\,dy=0
$$

on interior tests. Apply the extension to the difference of two solutions as test and use full support. The same argument with the positive part gives the comparison principle. Only the measures on the open sides enter these interior assertions. When restricting from a larger square, any atom at an artificial endpoint makes no contribution because the test has zero tangential derivative on that side.

## 4. Off-diagonal estimate

Fix $s\in(0,1]$. In coordinates scaled by $s$ consider

$$
 J\times H=(a,b)\times(0,d),\qquad
 a=3/4,\quad b=\min(5/4,1/s),\quad d=5/8 .
$$

The function $f_s$ is harmonic there for $m_s$ by (6), since the rectangle misses the diagonal. The measures on both intervals have bounded mass and satisfy the lower bound (7), with uniform constants. The four boundary functions are uniformly bounded in supremum and derivative norm. Subtract the bilinear polynomial interpolating the four corner values, which is separately affine and harmonic. It vanishes on the bottom edge, and its $x$-derivative is $O(y)$. If $b=1/s$ it also vanishes on the right edge. The remaining boundary traces on top and on the two vertical sides have zero endpoints and bounded $H^1_0$ norms.

Consider a single side, with trace $\sum_i c_i e_i$ in its tangential variable, using the measure on that side's coordinate interval. Its harmonic extension with zero data on the other three sides is

$$
 \sum_i c_i e_i(\text{tangential coordinate})\,B_{\lambda_i}(\text{normal coordinate}).
 \tag{9}
$$

Here $B_\lambda$ solves $B_\lambda''=\lambda B_\lambda m_s$ on the normal interval, with boundary values one at this side and zero at the opposite side. Existence follows by minimizing $\int |B'|^2+\lambda\int B^2dm_s$ with the prescribed endpoints. Truncation and convexity show it is in $[0,1]$ and monotone. Each term in (9) satisfies the weak equation. The sum converges uniformly by the one-dimensional point evaluation bound and $\sum_i\lambda_i c_i^2<\infty$. It converges in the mixed derivative norms by orthogonality in the tangential variable and the normal energy bound $O(1+\lambda_i)$ obtained with the affine competitor. Thus adding the three series and the bilinear polynomial gives $f_s$ by uniqueness.

We need a uniform interior estimate for the normal factor. At distance at least $\delta>0$ from its side with value one,

$$
 |B_\lambda|+|B_\lambda'|\le K_{\delta,k}(1+\lambda)^{-k}
 \qquad(k=1,2,\ldots). \tag{10}
$$

The derivative bound is essential and also holds for interior one-sided derivatives. Indeed orient the interval so that the factor increases from zero to one. On a length-$h$ interval from $z$ toward the side with value one, integration twice, convexity and (7) give

$$
 B_\lambda(z+h)\ge B_\lambda(z)\big[1+c\lambda h^{5/2}\big].
$$

Use the mass in the first half of the interval. Iterate $k$ times with $h=\delta/(2k)$ and use the remaining distance to bound the derivative by a secant. For the derivative estimate one can first apply the value estimate at distance $\delta/2$ and use the forward secant of length $\delta/2$. This proves (10), including the bound up to the zero end.

Apply (10) on $7/8<x<\min(9/8,b)$ and $0\le y\le1/2$. On the top series we have $|B_\lambda(y)|\le K_k y(1+\lambda)^{-k}$ by integrating (10) from zero, and the tangential derivative is bounded by (8). On a vertical side series we have $|e_i(y)|\le K y\lambda_i$ by (8), with (10) for the normal derivative. A nonzero right side series occurs only for $b=5/4$. In each case the differentiated terms are bounded in sum by

$$
 K y \sum_i |c_i|\lambda_i(1+\lambda_i)^{-3}\le K' y,
$$

using the bounded coefficients and (8). This yields a horizontal Lipschitz estimate $K y$ for every row in the indicated region.

Returning to original coordinates, for each $y$,

$$
 |f_x(x,y)|\le K y x^{-3/2}\quad\text{for a.e. }2y<x<1. \tag{11}
$$

For instance use a countable cover by the indicated neighborhoods with rational $s$ satisfying $s>2y$. The bound holds unchanged under scaling. Squaring and integrating proves (1).

## 5. Passage to every tangent

The uniform row bound and (7) give local compactness by equicontinuity and bounded mass on compact sets. The limiting measure has full support, as is seen by applying the lower bound on compact subintervals of open intervals. It has no atom at zero by the upper bound. The limiting kernel is symmetric, vanishes on the axes and satisfies $E_y(u)\le C$ by lower semicontinuity on each bounded row segment. In particular

$$
 |u(x,y)|\le\sqrt C\,\sqrt{\min(x,y)} .
$$

The scaled weak equation passes to the limit for smooth compactly supported tests vanishing on the axes. Integrate by parts in the differentiated variable and use local uniform convergence and vague convergence. We obtain

$$
 D_m(u,v)+D_m(u,v^\top)=2T(v). \tag{12}
$$

Section 3 applies on any finite square and permits zero-boundary tests there, extended by zero. Use first compactly supported smooth interior products and then the approximation of Section 3.

Let $\theta$ be a smooth symmetric compactly supported multiplier on the closed quadrant. Test the scaled equation with $\theta f_r$ and (12) with $\theta u$. The former gives

$$
 \iint \theta |(f_r)_x|^2dx\,dm_r(y)
  = \int\theta(x,x) f_r(x,x)\,dx
    +\frac12\iint\theta_{xx} f_r^2 dx\,dm_r(y).
$$

The right side converges to its counterpart for $u,m$, which equals the desired limiting energy. For a general nonnegative smooth compactly supported multiplier $\psi$ the liminf inequality follows by bounding the energy below by

$$
 \iint\psi\,[2b(f_r)_x-b^2]\,dx\,dm_r(y)
$$

for smooth $b$, integrating the linear term by parts, passing to the limit and taking the supremum by density in the limiting weighted $L^2$ space. Apply this also to $\psi^\top$. Equality for their sum yields equality for each. Local mass bounds, linearity and uniform approximation prove (3).

For a compactly supported continuous $\zeta(y)$ the multiplier $\zeta(y)$ alone can now be used in (3) by cutoff at $x=R$. The discarded part tends to zero uniformly in $r$ by (1), and for $u$ by the same estimate from sectionwise lower semicontinuity. Thus

$$
 \int \zeta(y)E_y(u)\,dm(y)
   =\lim_r C\int\zeta(y)\,dm_r(y)=C\int\zeta(y)\,dm(y).
$$

This proves (2), ruling out derivative energy lost at large rescaled distances and local energy defects, including on the diagonal.

## 6. Homogeneous tangents

For any fixed limiting measure the kernel in (12) is unique in the class of continuous symmetric kernels vanishing on the axes with locally finite mixed energies and growth $O(\sqrt{\min(x,y)})$. The difference is harmonic. On a square of side $R$ its absolute boundary values are bounded by $K(x+y)/\sqrt R$, a harmonic majorant. Apply comparison to both signs and let $R\to\infty$.

If $m$ is homogeneous, its cumulative mass is proportional to $x^{3/2}$ and $m(dx)=c\sqrt x\,dx$ with $0<c<\infty$. For completeness the ODE in the question has a unique solution. For initial slope one the solution $B$ satisfies

$$
 ((1+t^{5/2})^{2/5}B')'=\tfrac14\sqrt t\,(1+t^{5/2})^{-3/5}B .
$$

Hence it remains positive and increasing for $t>0$, and $B(1)\le 2^{2/5}B'(1)$. Rescaling enforces the required terminal condition.

Use the profile of Zhang and Cui, $g(x,y)=\sqrt y\,A(x/y)/c$ for $x\le y$, reflected for $x>y$ and extended continuously by zero at the origin. It has the required growth and solves $-\sqrt y\,g_{xx}-\sqrt x\,g_{yy}=0$ off the diagonal by the ODE. The horizontal derivative from the left minus the one from the right at $x=y$ is $1/(c\sqrt y)$, so the two derivatives in (12) produce the prescribed factor two. The row energy, split at the diagonal and computed with $t=x/y$ on the left and $t=y/x$ on the right, is $E/c^2$ for $y>0$. This verifies finiteness and the weak equation, so uniqueness gives $u=g$. Identity (2) forces $c=\sqrt{E/C}$, proving (4).

Finally suppose (5) holds just for scales 2 and 3. The bound (7) allows passage along any sequence to $L(r)\to l\in(0,\infty)$ after extraction. By replacing $r$ by multiples and telescoping, $L(sr)\to l$ for $s$ in the dense subgroup generated by 2 and 3. Its density follows from irrationality of $\log 2/\log 3$. Monotonicity of $m_r([0,s])$ squeezes these distribution functions to $ls^{3/2}$ for every $s>0$. Thus the tangent is homogeneous, so $l=\frac23\sqrt{E/C}$ by (4). Every subsequence has such a further subsequence, proving the implication. The converse is immediate from positivity of the claimed limit.

The missing step for PC-91078 is to prove (5), or equivalently to show that no nonhomogeneous tangent can occur for the minimizing design. Neither a density assumption nor an assertion of convergence of numerical grids is used in (1)–(4).

## 7. Diffuseness at every scale

There is one further restriction on the remaining possibility. **Neither the original design nor any tangent measure has an atom.** We prove this separately because it requires a bound on the derivative in the other coordinate.

First the same rectangles as in Section 4 give, for fixed $x$ and an interval $I=[a_0,b_0]\subset (0,x/2)$,

$$
 \|(f_r)_y(x,\cdot)\|_{L^\infty(I)}\le K x^{-1/2},\qquad
 |(f_r)_{yy}(x,\cdot)|(I)\le K b_0 x^{-3}m_r(I). \tag{13}
$$

The second derivative is a measure and vertical bars denote total variation. For clarity, in the unit rectangle the corresponding bounds are $K$ and $K y\,dm_s(y)$, respectively, for the first derivative and the absolute second derivative measure. The bilinear term has bounded derivative and zero second derivative. In the top series the first derivative uses (10), and the second derivative uses $\lambda_i B_{\lambda_i}m_s$ with $B_{\lambda_i}(y)=O_k(y(1+\lambda_i)^{-k})$. The vertical series use (8) for $e_i'$ and $-\lambda_i e_i m_s$ for the second derivative, with $|e_i(y)|\le K\lambda_i y$ and a rapidly decreasing normal factor. All sums converge by (8) with $k=4$. Set $s=rx$ and use $f_r(x,y)=\sqrt{x}\,f_s(1,y/x)$ and $m_s(I/x)=x^{-3/2}m_r(I)$. This proves (13), also trivially when $x\ge1/r$.

Take $0<a_0<b_0$ and $R>2b_0$. The scaled identity in Section 2 says, for almost every $y\in I$ and sufficiently small $r$,

$$
 \int_0^\infty |(f_r)_y(x,y)|^2dm_r(x)
       =3C r^{-1/2}-2 f_r(y,y).
$$

Its essential oscillation on $I$ is bounded uniformly. The integral over $x>R$ has bounded essential oscillation too, by (13) and Fubini, since

$$
 K b_0 m_r(I)\int_{(R,\infty)} x^{-7/2}dm_r(x)
$$

is uniformly bounded by (7) on dyadic shells. The remaining integral over $[0,R]$ therefore has bounded essential oscillation, and its integral in $y\in I$ is at most $C m_r([0,R])$. In particular it is bounded almost everywhere by a constant depending only on $I,R$. Integrating along sections gives

$$
 \int_{[0,R]}|f_r(x,y)-f_r(x,z)|^2dm_r(x)\le K_{I,R}|y-z|^2
       \quad(y,z\in I).
$$

This passes to $u,m$ on any slightly smaller $x$ interval by compact continuous cutoffs. The argument subtracts only oscillations, so the divergent constant in the scaled identity causes no loss.

Suppose $m$ has an atom of mass $\alpha>0$ at $p\in\operatorname{int} I$. Write $U(x)=u(x,p)$ and

$$
 w_h(x)=\frac{u(x,p+h)+u(x,p-h)-2u(x,p)}{h}.
$$

These functions are bounded in $L^2(m)$ as $h\downarrow0$. On compact intervals this follows from the preceding estimate. For $x>2b_0$ the absolute second derivative bound in (13) applied to the height-one hat at $p$ of radius $h$ gives $|w_h(x)|\le K_I x^{-3}$ by passing to the limit in the centered difference for each fixed $x,h$. This gives the remaining bound by (7). Pass to a subsequence weakly convergent to $w$ in $L^2(m)$.

Testing (12) with $v(x)$ times the same hat in $y$, for smooth compactly supported $v$ in $(0,\infty)$, gives in the limit

$$
 \int w v\,dm=\alpha\int U'v'\,dx . \tag{14}
$$

Indeed, integration against the hat derivative gives $-w_h(x)$, and the source tends to zero. The remaining row pairing is continuous in $y$ by integration by parts against $v''$, and the hats tend pointwise to the indicator of the atom. For each fixed $h$, (14) also holds with $v=w_h$. To see this, $w_h$ vanishes at zero, has derivative in $L^2(dx)$ and belongs to $L^2(m)$. It is bounded at infinity for fixed $h$ by the growth bound for $u$. Cut it off between $B$ and $2B$ and pass to infinity, using a cutoff derivative $O(1/B)$. On each finite interval $H^1_0$ approximation is uniform, hence also in $L^2(m)$.

By (2), $\|U'\|_2=\sqrt C$ at the atom, and each neighboring row derivative has norm at most $\sqrt C$. Therefore $\int U' w_h'\,dx\le0$. Letting $h\to0$ weakly on the left side of (14) gives $\|w\|_{L^2(m)}^2\le0$. Equation (14) now makes $U$ affine on the half-line. Its finite derivative norm and zero value at the origin then force $U=0$, contradicting $C>0$.

For the original measure use the same proof on the finite interval. The boundedness of $e$ from Section 2 gives the $L^2(\mu)$ Lipschitz estimate directly, and the finite-interval version of (14) uses zero boundary values at both ends.

As a consequence the scaled cumulative masses $m_r([0,s])$ are asymptotically equicontinuous on every compact $s$ interval as $r\downarrow0$. Otherwise take a contradicting subsequence and extract a tangent. Vague convergence to a measure with continuous distribution function implies uniform convergence of these monotone distribution functions on compact intervals by finite partitions. This excludes concentration in narrow relative bands but still allows oscillation on fixed logarithmic scales.

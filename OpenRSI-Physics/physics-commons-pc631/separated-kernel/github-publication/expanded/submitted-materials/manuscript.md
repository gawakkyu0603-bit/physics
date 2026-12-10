# Sharp separated-point bounds for the trace-constrained Green kernel of a harmonic chain

**Yohtaro Soga · Independent researcher · 10 December 2026**

The stationary energy-covariance conjecture for the harmonic chain with momentum exchange specifies its continuum shape through an inverse fractional heat operator. A cosine series for that inverse was obtained in the preceding supplement. It gives a positive semidefinite quadratic form, but cancellation in the series obscures even the sign of an individual off-diagonal entry. Here we isolate a product of two one-point profiles. The entire remaining two-point contribution is a positive integral. This yields an optimal lower bound at opposite ends and a sharp hierarchy of determinant inequalities for separated observation points. The microscopic convergence statement and its prefactor remain open. [PC-631](https://openrsi.foundation/openrsi-physics/#commons/p/PC-631) · [previous supplement](https://github.com/OpenRSI-Foundation/physics-commons/issues/17#issuecomment-7343813973)

## Result

Take \(1<a<2\). On the unit interval the energy form is \(\sum_{m\ge1}(m\pi)^a u_m v_m\), using the orthonormal cosine modes \(\sqrt{2}\cos(m\pi t)\). Take continuous finite-energy functions with both endpoint values zero. Its inverse kernel is \(G_a\). The exponent in PC-631 is \(a=3/2\). Define
\[
 F(t)=\sum_{m\ge1}(m\pi)^{-a}\cos(m\pi t),\quad L=F(0)-F(1),\quad
 h(t)=\frac{F(0)-F(t)+F(1-t)-F(1)}{2L},\quad k=\frac{\sin(\pi a/2)}{\pi}.
\]
The weight \(h\) rises from endpoint value 0 to endpoint value 1 in the sense of its boundary data. It minimizes energy among functions with those data. It satisfies \(h(1-t)=1-h(t)\). The odd-mode sum for its numerator shows \(0<h(t)<1\) in the interior.

Measure \(x\) from the left and \(z\) from the right, so the physical sites are \(x\) and \(1-z\), with \(x,z\ge0,\ x+z\le1\). Write
\[
 R(x,z)=G_a(x,1-z)-4L h(x)h(z).
\]
Then
\[
 R(x,z)=2k\int_0^\infty
 \frac{(\cosh(sx)-1)(\cosh(sz)-1)}{s^a\sinh s}\,ds. \tag{1}
\]
In particular,
\[
 G_a(x,1-z)\ \ge\ 4L h(x)h(z)+C_a x^2z^2,\qquad
 C_a=k\,\Gamma(5-a)(1-2^{-(5-a)})\zeta(5-a). \tag{2}
\]
The coefficient of \(x^2 z^2\) is optimal with the stated profile product fixed. The inequality is strict at all interior pairs, including coincident interior sites. For \(x,z\downarrow0\), \(R(x,z)/(x^2z^2)\to C_a\), independently of their relative rates. Thus (2) gives a pointwise, shape-specific prediction for the proposed covariance kernel.

For any \(r\ge1\), take strictly increasing positive lists \(x_1,\ldots,x_r\) and \(z_1,\ldots,z_r\) with \(x_r+z_r\le1\). Put \(V(u)=\det[u_i^{2j}]_{i,j=1}^r\), and
\[
 M_{ij}=\int_0^\infty \frac{s^{2i+2j-a}}{\sinh s}\,ds
 =2\Gamma(p_{ij})(1-2^{-p_{ij}})\zeta(p_{ij}),\quad p_{ij}=2i+2j+1-a.
\]
The optimal constant uniform over both lists in
\[
 \det[R(x_i,z_j)]_{i,j=1}^r\ \ge\
 B_{a,r} V(x)V(z)
 \quad\text{is}\quad
 B_{a,r}=\frac{(2k)^r\det M}{\prod_{j=1}^r((2j)!)^2}>0. \tag{3}
\]
In particular all these minors are positive. The order on the right is the order of *distance from the right endpoint*. As the physical right sites increase, reversing their order introduces the determinant sign \((-1)^{r(r-1)/2}\). The minor assertion concerns \(R\) after the displayed product is removed.

## Pinning the two endpoint values

First pin only the left endpoint. Express evaluation at \(v\) using independent energy coordinates on the nonconstant modes with coefficients \(\sqrt{2}(m\pi)^{-a/2}(\cos(m\pi v)-1)\). Their Gram kernel is
\[
 A(v,w)=F(v-w)+F(v+w)-2F(v)-2F(w)+2F(0).
\]
The left constraint fixes the mean. Since \(\sum_m(m\pi)^{-a}<\infty\), these evaluations are bounded and the corresponding representatives are continuous. Projecting orthogonally to evaluation at the right endpoint gives \(G_a(v,w)=A(v,w)-A(v,1)A(w,1)/A(1,1)\). This is the Riesz kernel for the inverse by testing against evaluation and integrating the load. In particular \(A(1,1)=4L\) and \(A(v,1)=4Lh(v)\). The function \(h=A(\cdot,1)/A(1,1)\) is the unique minimum-energy interpolant. These steps also recover the preceding supplement's kernel at \(a=3/2\).

Let \(E(t)=F(1-t)-F(1)\), extended evenly. Substituting these expressions and \(h(1-z)=1-h(z)\) gives
\[
 R(x,z)=E(x+z)+E(x-z)-2E(x)-2E(z). \tag{4}
\]
For \(|t|\le1\),
\[
 E(t)=k\int_0^\infty\frac{\cosh(st)-1}{s^a\sinh s}\,ds . \tag{5}
\]
The integrand is uniformly bounded in absolute value by an integrable multiple of \(s^{1-a}\) at zero and \(s^{-a}\) at infinity. For \(m\ge1\) the unnormalized cosine coefficient (twice the integral against \(\cos(m\pi t)\) from zero to one) on the right is
\[
 2k(-1)^m\int_0^\infty\frac{s^{1-a}}{s^2+(m\pi)^2}\,ds=(-1)^m(m\pi)^{-a}.
\]
Here integration of the hyperbolic cosine gives the fraction, and the last equality is Euler's beta integral. These are the nonconstant coefficients of \(E\). Both continuous functions vanish at zero, which fixes the constant. Equation (1) follows from (4) and the hyperbolic addition formulas. This proof includes \(x+z=1\).

## Optimal constants

In (1), \(\cosh u-1\ge u^2/2\), strictly for \(u>0\). Expanding \(1/\sinh s=2\sum_{j\ge0}e^{-(2j+1)s}\) evaluates the lower bound. For the limit at the opposite corner, divide by \(x^2z^2\) and use dominated convergence with \(x+z\le1/2\), using \(\cosh t-1\le t^2 e^{t}/2\). This proves (2) including sharpness.

To obtain (3), insert (1) into the continuous Cauchy–Binet identity. With \(f(u,s)=\cosh(us)-1\), the determinant is \((2k)^r\) times the integral on \(0<s_1<\cdots<s_r\) of \(\det[f(x_i,s_j)]\det[f(z_i,s_j)]\) against the product measures \(ds_j/(s_j^a\sinh s_j)\). One may first truncate the measure away from zero and infinity and then pass to the limit by entrywise convergence. Expand each determinant by the power series for \(f\) and finite Cauchy–Binet, then pass to the limit. Each term has two positive generalized Vandermonde factors, because its exponents are strictly increasing positive even integers. This standard positivity also follows by factoring out the ordinary Vandermonde in the squared nodes; the remaining Schur polynomial has nonnegative coefficients. Keeping exponents \(2,4,\ldots,2r\) in both determinants gives (3) by a second continuous Cauchy–Binet integral, now of a squared Vandermonde. The moment Gram determinant is positive since the monomials are independent on every positive interval.

For optimality take \(x_i=\epsilon u_i,\ z_i=\epsilon v_i\) with fixed strictly increasing positive lists. In a neighborhood of zero the integral has an absolutely convergent double power series, since \(|x|+|z|<1\). In the determinant all surviving index sets on each side must be distinct. Its lowest nonzero homogeneous term is exactly the contribution from \(1,\ldots,r\) on both sides, of degree \(2r(r+1)\) in \(\epsilon\), with coefficient \(B_{a,r}V(u)V(v)\). All other terms have larger degree. This proves optimality. The case \(r=1\) agrees with (2).

## Physical scope and credit

The profile product is known once the one-point boundary interpolation and the form normalization are fixed. Equation (1) describes the additional contribution measured between separated sites. Equations (2) and (3) quantify how small it can be; they do not identify a microscopic normalization. The finite-chain bath comparison, the prior continuum inverse and its review are documented in [Issue #17](https://github.com/OpenRSI-Foundation/physics-commons/issues/17), [the earlier kernel supplement](https://github.com/OpenRSI-Foundation/physics-commons/issues/17#issuecomment-7343813973) and [the organizer's ruling](https://github.com/OpenRSI-Foundation/physics-commons/issues/17#issuecomment-7550010823). The physics conjecture is Kundu et al., §4.4, Eq. (57) in v1. The general determinant composition and generalized Vandermonde positivity are classical. Source comparisons and reproducible numerical checks accompany this manuscript.

Yohtaro Soga is credited as author. OpenAI Codex assisted with research, proof, verification, independent review and writing. Text and reported data are licensed under CC BY 4.0, and verification code under Apache-2.0.

# Vacuum quasisymmetry at a pole and on exterior domains of polynomial growth

**Yohtaro Soga**  
Independent researcher

**Partial answer to PC-90961.** The extra assumptions below concern continuation of the magnetic field alone. Neither the generator nor the flux function has to continue. The argument treats both values $C=0$ and $C\ne0$ in the question. It gives no conclusion for a general germ with no such continuation.

## 1. Results and scope

Let $B$ be a nonzero vacuum field on a connected open set $\Omega\subset\mathbb R^3$, so $\operatorname{div}B=\operatorname{curl}B=0$. On some open ball in $\Omega$ assume the equations of [Physics Commons #8551](https://github.com/OpenRSI-Foundation/physics-commons/issues/8551),
$$
\operatorname{div}u=0,\qquad B\times u=\nabla\psi\ne0,\qquad B\cdot u=C.
$$
Here $C$ is constant. Write $K(x)=a+\omega\times x$. A rotation below means rotation about some line, with $[K,B]=0$ and $K\cdot B=0$ throughout $\Omega$. A translation means $[K,B]=0$ for some nonzero constant $K$.

**Theorem 1 (uniform field at infinity).** Suppose $\Omega$ contains $\{|x|>R\}$ and $B(x)\to b\ne0$ there. Then there is a rotation about a line parallel to $b$. Even the single determinant condition (1) below suffices.

**Theorem 2 (isolated singularity).** Suppose $\Omega$ contains a punctured ball about $c$, and $B$ has a nonremovable singularity there with $|B|=O(|x-c|^{-N})$ for some finite $N$. Then there is a rotation about a line through $c$. For a simple pole of the potential, the determinant condition (1) alone suffices.

**Theorem 3 (polynomial growth).** Suppose $\Omega$ contains $\{|x|>R\}$ and $B$ has at most polynomial growth there. Then there is a rotation or translation. A nonzero decaying tail of the exterior potential forces a rotation. If $B\to0$, the single determinant condition (1) suffices for a rotation, with no restriction on the flux.

The case $B=O(|x|^{-3})$ in Theorem 3 is already covered in greater generality by Gadgil and Pingali [GP, Theorems 1.1 and 2.2]. The polynomial case is due to Zhang and Cui [ZC, Theorem 1]. The additions include the interaction between a growing polynomial and an infinite decaying tail, the nonzero uniform limit, the decaying monopole with arbitrary higher multipoles, and the isolated pole with arbitrary regular terms. In particular one cannot obtain Theorem 1 by subtracting $b$ and invoking [GP]. The differential identity used there is nonlinear in the field.

The proposed problem asks about a ball, with no restriction on continuation. The source of the question is Chiba [C1, C2], as recorded by [ZC]. The hypotheses here do not require a magnetic axis, a toroidal domain or nested surfaces, as in the global problems considered in [C2, GZ]. We make no claim to exhaust the literature. The local example discussed in [C3, Remark 2.4] has nonzero curl and a translation, so does not answer this vacuum question.

## 2. Preliminaries

Use $Bf=B\cdot\nabla f$ and $[U,V]=(U\cdot\nabla)V-(V\cdot\nabla)U$. Set
$$
 h=B\cdot B,\quad J=Bh,\quad L=BJ,\quad X=\nabla h\times\nabla J,\quad D=B\cdot X .
$$
Curling the cross product gives $[u,B]=0$. In a local potential $B=\nabla\Phi$ we have $u\Phi=C$, hence $uh=u(B\Phi)=0$, $uJ=uL=0$. As $u$ is nonzero,
$$
 \det(\nabla h,\nabla J,\nabla L)=0 . \tag{1}
$$
This is the weak-quasisymmetry test of [GP, (1.5), Proposition 2.1]. It also follows just from $[u,B]=0$, $uh=0$ and $u\ne0$. We will additionally use [ZC, §2]
$$
 X D=0,\qquad D[X,B]+(BD)X=0 . \tag{2}
$$
Indeed on $D\ne0$ we have $C\ne0$ and $u=C X/D$. Use $\operatorname{div}X=0$ and $[u,B]=0$ there. If $D$ vanishes identically the equations are automatic. All tests continue throughout $\Omega$ by analyticity of the harmonic components of $B$. The same argument propagates the claimed symmetry once proved on any open set.

The punctured ball and the exterior of a closed ball are simply connected. On each we may take a harmonic potential. Its Laurent expansion [ABR, Chapter 10] comprises homogeneous harmonic polynomials and terms
$$
 P_{-n-1}=\frac{H_n(x)}{Q^{n+1/2}},\qquad Q=x^2+y^2+z^2,\quad n\ge0, \tag{3}
$$
where $H_n$ is homogeneous harmonic of degree $n$ and coordinates are centered at the expansion point. A polynomial bound for $B$ gives one for $\Phi$ by integration on rays, increasing the exponent if necessary. Projection on each spherical harmonic then eliminates terms violating the bound. At infinity the growing part is thus polynomial, and at a finite pole there are finitely many negative degrees. The remaining series is an ordinary harmonic Taylor series or its Kelvin transform, so all finite differentiations and comparisons of orders used below converge locally on a smaller end. If $B\to b$ at infinity, its polynomial part is just $b$. A constant in the potential can always be dropped.

A nonzero $H_n$ cannot be divisible by $Q$. Indeed $\Delta(Q^j T)$ for homogeneous $T$ of degree $d$ equals $2j(2d+2j+1)Q^{j-1}T+Q^j\Delta T$, so removing a maximal positive power of $Q$ would contradict harmonicity. We use this also over $\mathbb C$, where the rank-three quadratic $Q$ is irreducible.

## 3. The uniform limit

Normalize $b=e_z$ by rotating and scaling. A constant field is immediate. Otherwise write the potential as $z+P_m+\cdots$, with the first decaying degree $m\le-1$, followed by strictly decreasing degrees. Put $g=\partial_z P_m$, of degree $d=m-1\le-2$. It is nonzero, since a decaying function independent of $z$ is zero. It too has form (3), by differentiation.

The leading perturbations of $h,J,L$ are $2g,2g_z,2g_{zz}$ respectively. Thus (1) gives
$$
 W_z(g_x,g_y,g_z)=0 , \tag{4}
$$
where the three rows of $W_z$ are the three functions and their first and second $z$ derivatives, and we take their determinant. At fixed $(x,y)\ne(0,0)$ these are analytic functions of $z$. A vanishing Wronskian implies constant linear dependence on this line. For completeness, independent analytic germs can be put into a basis with distinct leading Taylor orders by elimination. Their Wronskian then has nonzero leading coefficient by the Vandermonde determinant.

Write $g=H/Q^\nu$, with $\nu>0$ and $Q\nmid H$. For a dense open set of real $(x,y)$, $H$ is nonzero at both complex roots $z=\pm i\sqrt{x^2+y^2}$ of $Q$. Indeed division in $z$ leaves a nonzero remainder $A(x,y)z+B_0(x,y)$, with real coefficients, which vanishes there only if both coefficients vanish. By (4) some nonzero real $v$, constant along the line, satisfies the polynomial identity
$$
 Q\,v\cdot\nabla H-2\nu H(v_x x+v_y y+v_z z)=0 .
$$
Evaluation at the two roots forces $v_z=0$ and $xv_x+yv_y=0$. Consequently $\partial_\theta g=0$ for the azimuth $\theta$. By continuity and decay, $\partial_\theta P_m=0$ as well, since its $z$ derivative vanishes.

**Fixing the axis position.** Near the positive $z$ axis, with $\rho^2=x^2+y^2$, a nonzero axial harmonic of degree $m$ starts as
$$
 P_m=A z^m-\tfrac14 A m(m-1)\rho^2 z^{m-2}+\cdots,\qquad A\ne0.
$$
Harmonicity determines successive even powers of $\rho$, proving also the assertion $A\ne0$. Translating the transverse origin adds a linear combination of $\partial_xP_m,\partial_yP_m$ to the next term $P_{m-1}$. These derivatives have independent transverse linear terms, so we can eliminate both linear coefficients of $P_{m-1}$. This change of center is legitimate at infinity and leaves $b$ unchanged.

Suppose $R$ is the first nonaxial term, of degree $k<m$, after removing its angular average. Write $q=\partial_\theta\partial_z R$. In cylindrical coordinates the determinant in (1) uses the derivative columns $\partial_\rho,\rho^{-1}\partial_\theta,\partial_z$. Its first possible nonzero coefficient is, up to sign and the factor $8/\rho$,
$$
 W_z(g_\rho,g_z,q)=0. \tag{5}
$$
Indeed the angular column must contain a nonaxial term. Its first possible entries are $2(q,q_z,q_{zz})/\rho$, and the other two columns must use the leading axial perturbation. Any product using an additional decaying term has lower degree.

On each fixed line $\rho>0,\theta$ the first two functions have nonzero leading terms proportional to $\rho z^{d-2}$ and $z^{d-1}$ as $z\to+\infty$, by the same axial expansion applied to $g$. They are independent. But $q=o(z^{d-2})$. To see this, each transverse term of positive degree $j$ contributes at order $z^{k-1-j}$, and the only possible equality $k=m-1,j=1$ was eliminated by translation. Thus (5) makes $q$ identically zero. Decay again gives $\partial_\theta R=0$, a contradiction. This proves Theorem 1.

## 4. A simple pole and the parity of the second correction

Set $c=0$, normalize the pole to $1/r$, and put $s=1/r$, $\omega=x/r$. If the regular part is constant we are done. Otherwise remove the constant and write
$$
 \Phi=s+\sum_{j\le t}s^{1+j} f_j(\omega),\qquad
 t=-\ell-1\le-2,\qquad f=f_t\ne0.
$$
Here $f_j$ is a spherical harmonic of degree $-j-1$. Introduce $p=\Phi$, keeping $\omega$ fixed. Near the pole this change is regular since $\Phi_s\to1$. All expansions after division by their leading powers are convergent in $1/p$ by the analytic implicit function theorem. Use $\nabla_S,d_S$ for sphere derivatives and $A=|\nabla_S f|^2$.

Write $h=p^4 F,\ J=p^7 G,\ L=p^{10} M$ in these coordinates and let $V=(F,G,M)^T$. For any function $T(p,\omega)$,
$$
 h=s^4\Phi_s^2+s^2|\nabla_S\Phi|^2,\qquad
 BT=hT_p+s^2\nabla_S\Phi\cdot\nabla_S T .
$$
The sphere derivative of $\Phi$ on the right is at fixed $s$, that of $T$ at fixed $p$. Set
$$
 a_j=2j-2,\qquad v_j=(1,8+j,28+(7+j)(8+j))^T .
$$
The constant vector of $V$ is $(1,4,28)^T$. At orders $2t<j\le t$, the coefficient of $p^j$ is $a_j v_j f_j$. At order $2t$ it is
$$
 a_{2t}v_{2t} f_{2t}+w A+v_* f^2,\qquad
 w=v_{2t}+\frac{a_t}{t}(v_{2t}-v_t), \tag{6}
$$
for a constant vector $v_*$ whose value will drop out.

Here are the details. In $F$, the linear coefficient comes from $2(1+j)-4$ after substituting $s/p=1-f_j p^j+\cdots$ to first order in that mode. At order $2t$, only the $t,t$ pair contributes quadratically. Its sphere derivative term is $A$, and the remaining quadratic terms are multiples of $f^2$. Passing to $G$ gives the radial product $F(4F+pF_p)$ and an angular contribution $a_t A$ at order $2t$. Passing to $M$ gives $F(7G+pG_p)$ and angular contribution $(8+t)a_t A$. Thus the $A$ coefficient in $M$ is $28+(7+2t)(8+2t+a_t)+(8+t)a_t$, as in (6).

After removing nonzero powers of $p$, condition (1) is the determinant with columns
$$
 \operatorname{diag}(4,7,10)V+pV_p,\quad \partial_1 V,\quad \partial_2 V,
$$
with the last two derivatives in angular coordinates. Its first column starts with $4v_{-1}$. The vectors $v_i,v_j,v_k$ are independent for distinct indices, by the Vandermonde determinant.

First, for every $2t<j<t$ we have $d_S f\wedge d_S f_j=0$. Descend in $j$ and compare the coefficient of $p^{t+j}$. The only surviving pair of angular orders is $t,j$, since pairs of earlier modes give parallel differentials wherever $d_S f\ne0$, hence zero wedge everywhere by analyticity. The determinant multiplier $4a_t a_j\det(v_{-1},v_t,v_j)$ is nonzero. At $j=2t$, the same comparison using (6) gives
$$
 d_S f\wedge d_S\left(a_{2t} f_{2t}+(1+a_t/t)A\right)=0 . \tag{7}
$$
The radial column correction at this order can only multiply two copies of $d_S f$, giving zero. The harmonic $f_{2t}$ has odd degree $2\ell+1$, while $A$ is even under the antipodal map. Pulling (7) back by that map separates the two terms. In particular
$$
 d_S f\wedge d_S A=0,
$$
because $1+a_t/t=3-2/t\ne0$.

**Why this forces an axis.** On a regular patch of $f$, $A$ is a function of $f$ and $\Delta_S f=-\ell(\ell+1) f$. Change the level parameter to $\sigma$ with $d\sigma/df=A^{-1/2}$. Then $|\nabla_S\sigma|=1$ and $\Delta_S\sigma$ is a function of $\sigma$. The normal curves are unit speed geodesics by differentiating the norm identity. Along one level arc with unit tangent $T$ and normal $n=\nabla_S\sigma$, the ambient derivative of $n$ along $T$ equals $\kappa T$ with $\kappa=\Delta_S\sigma$ constant on the arc. Thus $n-\kappa\omega$ is a fixed nonzero vector there. The arc lies in a plane perpendicular to this vector, and its neighboring normal offsets $\cos(\tau)\omega+\sin(\tau)n$ do too, in parallel planes. So $f$ is locally axial and hence axial everywhere.

Finally, if $f_j$ is the first nonaxial mode after $f$, every nonlinear contribution at order $j$ is axial. Take an angular column along the azimuth about the axis just found. At total order $t+j$ its first nonzero candidate pairs with $d_S f$ and gives $d_S f\wedge d_S f_j=0$ by the same nonzero Vandermonde factor. This implies axiality on a regular patch and then everywhere. The contradiction proves the simple-pole assertion under (1).

## 5. Higher poles and the axial variation

For a higher pole the first homogeneous potential $P$ has degree $m\le-2$. At infinity with a growing polynomial of degree at least two we instead have $m\ge2$. In both settings take $P$ at the dominant end of the series, dropping constants. Formulae (1) and (2) are homogeneous differential identities. Their extreme possible coefficients give those same identities for $P$ alone. In particular, $X_P D_P=0$, where subscripts indicate the potential used.

**The leading higher pole.** One can apply [GP, Theorem 2.2] to $P$ alone since its gradient decays at least cubically at infinity. Here is a direct argument using (2) and the pole calculation of [ZC, §§6–9], which will also explain the range of its variation formula.

First $D_P=0$. Otherwise start with $P D_P\ne0$ and follow $\pm X_P$ in the direction of increasing $|P|$. The speed of increase is the positive constant $|D_P|$, while $h_P$ stays fixed and positive. This bounds $r$ above by decay at infinity, and below by $|mP|\le r\sqrt{h_P}$ from Euler's identity. The trajectory therefore continues in a compact annulus for all forward time, a contradiction.

Scale and rotate so $P$ has absolute maximum one on the unit sphere, attained with value one at the north pole. With diagonal transverse Hessian write
$$
 P=z^m+z^{m-2}(a x^2+b y^2)+\cdots,\qquad a+b=-m(m-1)/2 .
$$
Put $n=-m-1\ge1$. On the sphere $P$ is a spherical harmonic of degree $n$. On either principal great circle its second derivative at the pole is at least $-n^2$. Indeed the even part is a polynomial of degree at most $n$ in the cosine, bounded by one and equal to one at the endpoint. Interpolating at $\cos(j\pi/n)$, the derivative weights at $1$ alternate signs, as seen by differentiating each Lagrange basis product. Hence the derivative there is at most that of the Chebyshev polynomial, $n^2$. Since the two second derivatives sum to $-n(n+1)$, each is at most $-n$. In particular $2a-m,2b-m<0$ and $a,b<0$.

Use coordinates $(p,x,y)$, $p=P$, near the pole. Let $H=h_P$, $V=(P_x,P_y)$ in this chart, $s=p^{1/m}$, and $\partial$ denote transverse derivatives at fixed $p$. Then
$$
 J_P=H H_p+V\cdot\partial H,\qquad D_P=P_z(H_x J_y-H_y J_x).
$$
With $c_t=2t(2t-m)$, the transverse quadratic part of $H$ is $s^{2m-4}(c_a x^2+c_b y^2)$. In $J_P$ each term gains the multiplier $s^{m-2}[m(4m-6)+4t]$ with $t=a,b$ respectively. These formulas follow by substituting $z=s-(a x^2+b y^2)/(ms)+\cdots$. Thus at $p=1$ the $xy$ coefficient in $D_P$ is $16m c_a c_b(b-a)$. Both $c_a,c_b$ are nonzero, so $a=b$.

**The coefficient used in the comparison.** Let $Z$ be the axial homogeneous harmonic of degree $m$ with the indicated value at the pole. Here $a=b=-m(m-1)/4$ and $c=c_a$. We record the extension of [ZC, (8)–(9)] to signed integer degrees. For a homogeneous harmonic variation $R$ of degree $k$ starting with $z^{k-l}T_l(x,y)$, $l\ge1$, its transverse leading polynomial $T_l$ is planar harmonic by the Laplace equation. At $p=1$ the degree $l$ part of the variation of $D$ is
$$
 2m c\,\Lambda\,\partial_\theta T_l,\quad
 \Lambda=2m^2\left[q(q-m)+\frac{(m^2-1)l}{4}\right],
 \qquad q=k+1-\frac{(m+1)l}{2}. \tag{8}
$$
All lower transverse parts vanish. To check it, at fixed $p$ use $\delta z=-R/P_z$. The first terms of $\delta H,\delta V$ are
$$
 d\,s^{m+k-l-2}T_l,\quad s^{k-l}\partial T_l,\qquad
 d=4al+2m(k-l-m+1).
$$
With $\lambda=m(4m-6)+4a$, the degree $l$ coefficient of $\delta J-\lambda\delta H$ at $s=1$ is
$$
 [m(k-m-l+2)+2al-4a]d+2cl=\Lambda
$$
times $T_l$. Taking the transverse determinant gives (8). This only uses the common terms through quadratic order, so also holds along an interpolation preserving them. At $Z$, where $D_Z=0$, the Cartesian variation agrees with the chart variation. For $l\ge2$ the discriminant $m^2-(m^2-1)l$ is negative. For $l=1$ the bracket in (8) is $(k-m)(k-m+1)$.

For the leading higher pole, if $P\ne Z$, interpolate $Z+\tau(P-Z)$. The first difference has $l\ge3$, $k=m$. The degree $l$ variation (8) is constant in $\tau$ and nonzero, since a nonzero planar harmonic of positive degree cannot be axial. Integrating contradicts $D_P=D_Z=0$. Hence $P=Z$.

**All later degrees.** This step works both for $m\le-2$ at a finite pole and for $m\ge2$ with axial leading term at infinity. In the latter case translate the transverse origin to remove the two linear coefficients at degree $m-1$ as in §3. At a pole later degrees have $k>m$ so no translation is needed. The field $X_Z$ is azimuthal and nonzero on an open set. Indeed, using $\rho^2$ as second variable at the pole,
$$
 H_p(J_Z)_{\rho^2}-H_{\rho^2}(J_Z)_p=-m^2(2m-2)c\ne0
$$
at $p=1,\rho=0$, by the preceding quadratic formulas.

Suppose $R$ is the first nonaxial part, of degree $k$, with its angular mean removed. The first possible term of $D$ is $E=\delta D_Z[R]$, since axial terms alone give zero and every other use of a later term costs additional orders. Equation (2) implies $X_Z E=0$, so $E$ is axial. Yet averaging $E$ over rotations gives zero, by linearity and rotation equivariance at the axial background. This contradicts (8), as the exceptional $l=1$ degrees have been excluded. The proof of Theorem 2 is complete.

## 6. The growing polynomial with planar leading term

For $m\ge2$ at infinity, [ZC, §§5–9] classify the leading homogeneous harmonic polynomial satisfying $X_P D_P=0$ as axial or, after a rigid coordinate change and scaling,
$$
 P=\operatorname{Re}(z+iy)^m .
$$
This classification concerns only $P$. The first possibility was treated in §5. In the second, every polynomial degree below $m$ is independent of $x$ except possibly a linear term $c_0 x$. To specify exactly why [ZC, §§11–12] apply here, take the highest offending degree $2\le k<m$. In the dominant comparison for $D$, products of higher degrees vanish by $x$ independence. The first possible term is the variation $E$ at $P$ in degree $k$, and no negative degree can enter it. The same holds for the resulting equations $X_P E=0$ and $E[X_P,B_P]+(B_P E)X_P=0$. These are precisely the hypotheses used in [ZC, §§11–12] to exclude this degree, using their nonvanishing test (11) and the impossibility of a Laurent order $-(k-1)/m$.

If the decaying part is empty we have a translation. Otherwise let $R$ be its first term. A linear term $c_0 x$ needs care. For a potential $c_0 x+F(y,z)$, $h,J$ are independent of $x$, so $X$ is parallel to $e_x$ and $D=c_0 X_x$. Thus (2) holds but $D$ need not vanish. In this case use the identity
$$
 X D=X_x\,\partial_x D+X_y\,\partial_y D+X_z\,\partial_z D=0 .
$$
For the polynomial background alone this is identically zero. The dominant term containing $R$ uses only copies of $P$ besides $R$, because $m\ge2$ and all polynomial corrections including $c_0 x$ have strictly smaller degree. Since $D_P=0$, this term is $X_P E$ with $E=\delta D_P[R]$. Now $X_P$ is a nonzero multiple of $e_x$ on an open set, hence $\partial_x E=0$.

Write $h_0=h_P$, $B_0=\nabla P$, and $J_P=G(P,h_0)$ with
$$
 h_0=m^2(y^2+z^2)^{m-1},\qquad
 G(p,h)=2m^3(m-1)(h/m^2)^{(m-2)/(m-1)}p .
$$
As in [ZC, (10)], subtracting $G(\Phi,h)$ from $J$ in the determinant for $D$ gives
$$
 E=(\nabla P\times\nabla h_0)_x
 \left[\nabla S\cdot\nabla h_0+2 B_0(B_0 S)-G_p S-2G_h B_0 S\right],\quad S=R_x . \tag{9}
$$
All coefficients are independent of $x$. For fixed real $(y,z)\ne(0,0)$, $E\to0$ as $x\to\infty$. It would follow that $E=0$.

This is impossible. In (3) write $R=H_n Q^{-\nu}$, $\nu=n+1/2$. Multiply the bracket in (9) by $Q^{\nu+3}$ and clear denominators in $y,z$. Modulo $Q$, only the three derivatives on the denominator in $2B_0(B_0 R_x)$ survive. Up to the nonzero clearing factor the result is
$$
 -16\nu(\nu+1)(\nu+2)\,x\,m^2 P^2 H_n .
$$
Here $B_0 Q=2mP$. No factor is divisible by $Q$, including the denominator clearing factor, and the prefactor in (9) is not identically zero. This contradiction excludes the tail.

Finally, for $B\to0$ with zero flux, (3) has no monopole by integration over spheres. Thus $B=O(r^{-3})$ and the cited theorem [GP] applies. The remaining case, $B\to0$ with nonzero flux, is proved in Appendices A and B, completing Theorem 3.

## 7. Limits and checks

The hypotheses do not follow from analyticity on a ball. For instance, analytic continuation could encounter a set of singularities separating the ball from infinity. A hypothetical asymmetric germ cannot extend as a single-valued vacuum field to a connected domain containing either a finite-order pole or a whole exterior end of polynomial growth. More general singular sets, essential behavior and the unrestricted question on a ball remain open in this analysis.

Run `python check.py` with Python 3.10 or later and [SymPy 1.13.1](https://pypi.org/project/sympy/1.13.1/) and compare with `check-output.txt`. The script uses exact rational arithmetic to check the variations and sample Cartesian fields. In its output $Y$ is the left side of (1) and $XD$ the first left side in (2). It compares two cubic coefficients from independent fourth-order Cartesian Taylor expansions with the Wronskian and the spherical calculation. It also uses symbolic polynomial arithmetic to check the appendices. These are finite consistency checks. The proofs above do not depend on a numerical search or formal verification.
## Appendix A. A decaying exterior field with nonzero flux

Equation numbers and symbols introduced in each appendix are local to that appendix. Start with the determinant test (1) of the main text. Remove the additive constant of the exterior potential and scale the nonzero monopole coefficient to one. Both the determinant test and the symmetry conclusion are invariant under this change. Translate to eliminate the dipole, since the shift $x_{\rm old}=x_{\rm new}+a$ changes the dipole coefficient by $-a\cdot\omega$. With $s=1/r$, $\omega=x/r$, the convergent expansion is
$$
 \Phi=sF,\qquad F=1+\sum_{j\ge2}s^j f_j(\omega).
$$
Here $f_j$ is a real spherical harmonic of degree $j$. The pure monopole is immediate. Let $t$ be the index of the first nonzero correction. We obtain a rotation through the centered origin for every $t\ge2$.

### A.1. The weak determinant forces $D=0$

Use $p=\Phi$ and local angular labels $q=(q_1,q_2)$ of the field lines at $s=0$. To justify these coordinates, $h=s^4 H$ with $H=1+O(s^t)$, and $p=s+O(s^{t+1})$ determines $s$ analytically at fixed $\omega$. Along a field line
$$
 \frac{d\omega}{dp}=\frac{s^2\nabla_S\Phi}{h}=\frac{\nabla_S F}{sH}=O(s^{t-1}),
$$
where angular derivatives on the right are taken at fixed $s$. This analytic ordinary differential equation extends to $p=0$. Its solutions with initial angle $q$ give an analytic coordinate map with locally invertible angular part. Consequently $B=h\partial_p$, $h=p^4(1+O(p^t))$, $h_p=4p^3+O(p^{t+3})$ and $h_{q_i}=O(p^{t+4})$.

As $J=hh_p$ and $L=hh_p^2+h^2h_{pp}$, the weak determinant is equivalent on the end to
$$
 0=dh\wedge dJ\wedge dL=h^3 dh\wedge dh_p\wedge dh_{pp}.
$$
The last three-form has coefficient given by the Wronskian in $p$ of $h_p,h_{q_1},h_{q_2}$. At each fixed $q$, analytic functions with identically vanishing Wronskian are linearly dependent over constants. Indeed if independent, elimination of Taylor coefficients gives a basis with distinct initial orders, with nonzero Vandermonde factor in its leading Wronskian. The lower initial order of $h_p$ forces its coefficient in the dependence to vanish. The same constant relation on the angular derivatives holds after differentiating in $p$. Therefore $dp\wedge dh\wedge dJ=0$, or $D=0$. No choice of coefficients smooth in $q$ is needed. The argument continues only the magnetic field.

For the original strong equations one also has $C=0$ in this decaying nonzero-flux case. For a centered monopole $h=p^4$, so $\nabla h=4h^{3/4}B$ on the normalized end. Equivalently the end field is $-x/|x|^3$ in centered coordinates. By analyticity on $\Omega$ away from the center, this field formula holds throughout that punctured domain, which is connected. The center itself cannot belong to $\Omega$. Thus $uh=0$ gives $C=0$ on the original ball. For a first correction $f_t$, the coefficient of $s^{11+t}$ in the $(\log s,\theta)$ component of $dh\wedge dJ$ is $8(t+1)(t-1)\partial_\theta f_t$, as follows from the formulas below. It is nonzero for some angular direction and point. Thus $X$ cannot vanish identically on the original ball. Wherever $X\ne0$ there, $u$ is parallel to $X$, and $B\cdot X=0$. Rescaling the field does not change the conclusion that $C$ vanishes.

### A.2. The angular determinant for $t=2$

Assume $t=2$ until the end of Appendix A.

Write $F=\Phi/s$, $H=h/s^4$, $P=J/s^7$, $E=s\partial_s$ and $\Gamma(a,b)=\nabla_S a\cdot\nabla_S b$ on the sphere. Then
$$
 H=((1+E)F)^2+\Gamma(F,F),\qquad
 P=((1+E)F)((4+E)H)+\Gamma(F,H).
$$
Since $D=0$, in any angular chart $(x,y)$,
$$
 \mathcal D=\det\begin{pmatrix}
 (1+E)F & F_x & F_y\\
 (4+E)H & H_x & H_y\\
 (7+E)P & P_x & P_y
 \end{pmatrix}=0. \tag{1}
$$
This just uses the coordinates $(\log s,x,y)$ in $d\Phi\wedge dh\wedge dJ$ and removes the common powers of $s$.

Let $f=f_2$. The first contribution involving $f_j$, for $j>2$, occurs at order $s^{j+2}$. In the angular columns its linear vector is
$$
 b_j=(1,2(j+1),(j+1)(12+2j))^T .
$$
Pairing with $b_2$ and the initial radial column gives
$$
 \det((1,4,28)^T,b_2,b_j)=4(j-1)(j-2).
$$
Thus the new term is this multiplier times the coefficient of $df\wedge df_j$. If $f$ is axial, taking the first nonaxial $f_j$ gives $df\wedge df_j=0$, since every earlier term is axial. On a regular patch this implies invariance under the same rotation, hence everywhere by analyticity. It remains to exclude the triaxial case.

Write
$$
 x=f=\omega^T M\omega,\qquad y=\omega^T M^2\omega,\qquad
 T=\operatorname{tr}(M^2),\qquad U=\det M
$$
with $M$ real symmetric and traceless. A repeated eigenvalue is axial. If the eigenvalues are distinct, $(x,y)$ give coordinates on each open octant in an eigenbasis. Indeed $(1,x,y)$ are an invertible Vandermonde transform of the three squared components of $\omega$. From $M^3=(T/2)M+UI$ one obtains
$$
\begin{aligned}
 \Gamma(x,x)&=4(y-x^2),&
 \Gamma(x,y)&=4(Tx/2+U-xy),&
 \Gamma(y,y)&=4(Ty/2+Ux-y^2),\\
 \Delta_S x&=-6x,& \Delta_S y&=2T-6y .
\end{aligned} \tag{2}
$$
For $j>2$, a spherical harmonic of degree $j$ depending locally on $x$ alone must vanish. Indeed its eigenvalue equation for $Z(x)$ is
$$
 4(y-x^2)Z''-6x Z'+j(j+1)Z=0.
$$
The $y$ coefficient forces $Z''=0$, and the remaining equation forces $Z=0$. In particular all odd $f_j$ vanish by induction, since the earlier even modes cannot contribute to odd order $s^{j+2}$ in (1).

### A.3. Fourth-order obstruction

Set $\lambda=s^2$ and $G_n=f_{2n}$, so $F=1+\lambda x+\sum_{n\ge2}\lambda^n G_n$. Let $R_n$ denote $[\lambda^{n+1}]\mathcal D$ computed with $G_n$ and all later terms set to zero. Then
$$
 4(2n-1)(2n-2)\partial_y G_n=-R_n. \tag{3}
$$
The three successive remainders, using the preceding coefficients found below, are
$$
 \begin{array}{c|c|l}
 n & 4(2n-1)(2n-2) & R_n\\ \hline
 2 &24&32\\
 3 &80&560x\\
 4 &168&5096x^2-1568y+208T .
 \end{array} \tag{4}
$$
For a reproducible expansion of this small table, put $G_0=1,G_1=x$ and sum over nonnegative indices. With $G_i=0$ for $i\ge n$, form
$$
\begin{aligned}
 H_i&=\sum_{a+b=i}\left[(1+2a)(1+2b)G_aG_b+\Gamma(G_a,G_b)\right],\\
 P_i&=\sum_{a+b=i}\left[(1+2a)(4+2b)G_a H_b+\Gamma(G_a,H_b)\right],\\
 V_i&=(G_i,H_i,P_i)^T,\qquad
 A_i=\operatorname{diag}(1+2i,4+2i,7+2i),\\
 R_n&=\sum_{a+b+c=n+1}\det(A_aV_a,\partial_x V_b,\partial_y V_c).
\end{aligned} \tag{5}
$$
In (5) use $\Gamma(g,h)=\sum_{i,j\in\{x,y\}}g_i h_j\Gamma(i,j)$ where subscripts on $g,h$ here denote derivatives.

At $n=2,3$, integrating (3) and applying $\mathcal L_n=\Delta_S+2n(2n+1)$ determines
$$
 G_2=\frac73 x^2-\frac43 y+\frac{2}{15}T,\qquad
 G_3=\frac{77}{12}x^3-7xy+\frac76 Tx+\frac43 U .
$$
Indeed these have the required $y$ derivatives and $\mathcal L_n G_n=0$ by (2). Uniqueness follows from the preceding $x$-only argument. Thus the inputs to row four in (4) are forced even without any prior assumption of reflection symmetry for the higher modes.

At $n=4$, (3) gives $G_4=B+Z(x)$ with
$$
 B=-\frac{91}3 x^2 y+\frac{14}3 y^2-\frac{26}{21}T y .
$$
Using (2) and the chain rule,
$$
 \mathcal L_4 B=
 -910x^2y-\frac{932}{21}Ty-\frac{910}{3}Tx^2-448Ux-\frac{52}{21}T^2.
$$
The $y$ coefficient of $\mathcal L_4 G_4=0$ therefore requires
$$
 Z(x)=\frac{455}{24}x^4+\frac{233}{42}T x^2+c_1x+c_0 .
$$
The $x^2$ coefficient of the same equation is now
$$
 \left(-\frac{910}3+(72-20)\frac{233}{42}\right)T=-\frac{104}{7}T\ne0 .
$$
This excludes three distinct eigenvalues and proves axiality for $t=2$. The infinitesimal rotation annihilates $\Phi$ on the end, so its generator commutes with $B$ and is perpendicular to it. Analyticity propagates these identities. The obstruction is invisible if one retains only the highest weighted terms in $x,y$ and drops the trace invariant $T$.

### A.4. Computational scope

The formulas are elementary polynomial identities. The independent finite expansion used to find the obstruction was checked at $T=14,U=-6$ and at $T=1,U=1$ with rational arithmetic. The second pair is a coefficient specialization only. The proof uses (2)–(5) with symbolic $T,U$ and the positivity of $T$ for a nonzero real quadrupole.

## Appendix B. First correction of degree three or higher

### B.1. A necessary condition on the first spherical harmonic

Now let $t\ge3$ in the normalization of Appendix A. Write
$$
 \Phi=sF,\qquad F=1+\sum_{j\ge t}s^j f_j(\omega),\qquad f=f_t\ne0.
$$
The first correction has degree $t$. Appendix A.1 has already given $D=0$.

Use $E=s\partial_s$, $\Gamma(a,b)=\nabla_S a\cdot\nabla_S b$, $H=h/s^4$ and $P=(B\cdot\nabla h)/s^7$. Then
$$
 H=((1+E)F)^2+\Gamma(F,F),\qquad
 P=((1+E)F)((4+E)H)+\Gamma(F,H).
$$
For $V=(F,H,P)^T$ the angular determinant in any angular chart $(x,y)$ reads
$$
 \mathcal D=\det\left((\operatorname{diag}(1,4,7)+E)V,\ \partial_x V,\ \partial_y V\right)=0. \tag{1}
$$
Indeed $D=0$ means $d\Phi\wedge dh\wedge d(B\cdot\nabla h)=0$. The coefficient at $s^{t+j}$, for $j>t$, contains the new unknown $f_j$ only through
$$
 \mu_j\,df\wedge df_j,\qquad \mu_j=4(t-1)(j-1)(j-t),
$$
where angular two-forms are read in the chart. This follows by taking the determinant of $(1,4,28)^T,b_t,b_j$ with $b_k=(1,2(k+1),(k+1)(12+2k))^T$. If $f$ is axial, taking the first later nonaxial $f_j$ gives $df\wedge df_j=0$ since all earlier contributions are axial. On a regular patch this implies the same rotation symmetry for $f_j$, and analyticity propagates it. Hence it suffices to exclude nonaxial $f$.

For nonaxial $f$, no nonzero spherical harmonic of another positive degree $j$ has differential parallel to $df$ everywhere. Otherwise on a regular patch it is $Z(f)$, and its Laplace equation gives
$$
 Z''(f)\Gamma(f,f)-t(t+1)f Z'(f)+j(j+1)Z(f)=0.
$$
An affine $Z$ is impossible for these eigenvalues. Thus $\Gamma(f,f)$ is locally a function of $f$ on a smaller patch. Reparametrizing the levels by distance as in §4 of the main text gives arcs of parallel circles and hence an axis. Explicitly, the distance parameter $\sigma$ satisfies $|\nabla_S\sigma|=1$ and $\Delta_S\sigma=\kappa(\sigma)$. Along a level arc the vector $\nabla_S\sigma-\kappa\omega$ is constant, and the normals are geodesics. Nearby arcs are consequently circles with the same axis.

By induction every $f_j$ with $t\nmid j$ vanishes. Indeed earlier indices are multiples of $t$ and so contribute nothing to the order $t+j$. Write $f=U|_{S^2}$ where $U$ is a real homogeneous harmonic polynomial of degree $t$, and put
$$
 Q=a^2+b^2+c^2,\qquad M_1=\nabla U\cdot\nabla U,\qquad
 M_2=\sum_{i,j} U_{ij}^2 .
$$
Coordinates in the ambient space here are $(a,b,c)$. On the sphere write $Y=M_1|_{S^2}$. At $j=2t$ the quadratic contributions in $V$ are multiples of $f^2$ and $(0,1,6+4t)^T\Gamma(f,f)$. The former give zero wedge, and $\Gamma(f,f)=Y-t^2 f^2$. Taking the determinant gives
$$
 df\wedge d(f_{2t}+\beta Y)=0,\qquad
 \beta=\frac{3t-2}{2t(2t-1)} . \tag{2}
$$

### B.2. Twice dividing on the complex null cone

For homogeneous polynomials $U,V_0$ whose restrictions to the sphere have parallel differentials, the polynomial
$$
 (a,b,c)\cdot(\nabla U\times\nabla V_0)
$$
vanishes identically by homogeneity. Parametrize the complex cone $Q=0$ projectively by
$$
 n(z)=((1-z^2)/2,\ i(1+z^2)/2,\ z).
$$
For $u(z)=U(n(z)), v(z)=V_0(n(z))$, and $d=\deg V_0$, the vanishing gives
$$
 t u v'-d u'v=0 . \tag{3}
$$
In fact $n\times n'$ is a nonzero multiple of $n$, and the left side equals $(n\times n')\cdot(\nabla U\times\nabla V_0)$ by Euler's formula. Thus either $v=0$ or $v^t$ is a nonzero constant times $u^d$. One reads $u,v$ as homogeneous binary forms of degrees $2t,2d$, including zeros at infinity. A polynomial zero on this cone is divisible by $Q$, by irreducibility or direct division. Indeed divide in $c$ by $Q$ and evaluate the linear remainder at the two generic roots. A nonzero homogeneous harmonic cannot be divisible by $Q$ by the Laplacian product rule. Hence $u\ne0$ and determines $U$.

The roots of $u$ are paired with equal multiplicities under $z\mapsto-1/\bar z$, by reality of $U$. Each multiplicity $r$ is at most $t$. If one equals $t$, rotate the corresponding conjugate null lines to $z=0,\infty$ using a real rotation. This is possible since the real and imaginary parts of a null vector are orthogonal with equal norm. Then $u$ is proportional to $z^t$, the restriction of $c^t$. Every rotation about the $c$ axis preserves this restriction. Uniqueness of the harmonic with a given restriction gives an axis for $U$. From now on assume all multiplicities are less than $t$.

Let $U_2$ be the homogeneous harmonic of degree $2t$ restricting to $f_{2t}$. By (2)–(3) there is a constant $\alpha$ such that
$$
 U_2+\beta Q M_1-\alpha U^2=Q S .
$$
The restriction of $S$ still has differential parallel to $df$. Use $\Delta M_1=2M_2$ and $\Delta U^2=2M_1$. Taking the Laplacian and reducing modulo $Q$ gives
$$
 (8t-2)S\equiv ((8t-2)\beta-2\alpha) M_1\pmod Q . \tag{4}
$$
On the cone,
$$
 M_1(n)=(u')^2-\frac{2t}{2t-1}uu'' .
$$
At a root of multiplicity $r$ this has order $2r-2$, with nonzero multiplier $r(2t-r)/(2t-1)$ on the squared leading coefficient. A real rotation can move any root to a finite point. If the scalar on the right of (4) were nonzero, (3) for $S$ would require $2r-2=(2-2/t)r$, impossible for $r<t$. Thus $2\alpha=(8t-2)\beta$ and $S=Q W$. The restriction of $W$ again has differential parallel to $df$. Taking the Laplacian of $Q^2 W$ and dividing by $Q$ now gives
$$
 4(4t-3)W\equiv 2\beta M_2\pmod Q . \tag{5}
$$

To evaluate $M_2$, use the basis $n,n',n''$ whose only nonzero dot products are $n\cdot n''=-1$ and $n'\cdot n'=1$. Write $U_{vw}$ for the Hessian at $n$ applied to $v,w$, and $U_v$ for the gradient paired with $v$. Harmonicity gives $U_{n'n'}=2U_{nn''}$, and Euler's identity gives $U_{nv}=(t-1)U_v$. Consequently $U_{n''}=u''/(2t-1)$, proving the formula for $M_1$. Differentiation gives $U_{n'n''}=u'''/(2t-1)$ and $U_{n''n''}=u''''/((2t-1)(2t-3))$. In the latter step use $U_{n'n'n''}=2U_{nn''n''}=2(t-2)U_{n''n''}$. Contracting the two Hessians therefore gives
$$
 M_2(n)=\frac{2t(t-1)}{(2t-1)(2t-3)}u u''''
 -\frac{4(t-1)}{2t-1}u'u'''
 +\frac{6(t-1)^2}{(2t-1)^2}(u'')^2. \tag{6}
$$
For $r\ge2$ the order here is $2r-4$, with multiplier
$$
 \frac{6r(r-1)(2t-r)(2t-r-1)(t-1)}
 {(2t-3)(2t-1)^2}
$$
on the squared leading coefficient. By (3) and (5) this would require $2r-4=(2-4/t)r$, again impossible. Hence the roots are all simple. Applying (3) and (5) to any one of them now shows that $M_2(n)$ is identically zero unless $2-4/t$ is an integer. For $t\ge3$ the only exception is $t=4$, in which case it is a constant multiple of $u$.

### B.3. Classification by the expansion at a simple root

The zero case of (6) is the classical vanishing fourth transvectant condition for binary forms, up to normalization. See [BD] for the Klein forms and classification. We give the short computation needed here, including the distinct proportionality case at $t=4$. The contribution here is the reduction from the exterior magnetic field and exclusion of the remaining shapes by higher corrections.

Move a simple root to zero. Normalize $u$ by a scalar to have $u'(0)=1$. The substitution
$$
 u(z)\longmapsto(1+\gamma z)^{2t} u(z/(1+\gamma z))
$$
changes the quadratic coefficient by $(2t-1)\gamma$, so it can be set to zero. This substitution comes from a complex orthogonal transformation on ambient space. In fact $(1+\gamma z)^2 n(z/(1+\gamma z))$ is a quadratic vector polynomial obtained by a linear map on the three independent coefficients of $n$, and its two-point dot products agree with $n(z)\cdot n(w)=-(z-w)^2/2$. Likewise $n(\delta z)/\delta$ is obtained by a complex orthogonal transformation for any $\delta\ne0$. We can thus also replace $u$ by $u(\delta z)/\delta$ using an overall scalar. Equations $M_2(n)=0$ or $M_2(n)=\kappa u$ for $t=4$ are preserved, allowing $\kappa$ to change.

For $u=z+\sum_{p\ge3}u_p z^p$, the multiplier of $u_p$ at order $z^{p-3}$ in (6) is
$$
 \frac{2(t-1)p(p-1)(p-2)}{2t-1}
 \left(\frac{t(p-3)}{2t-3}-2\right).
$$
All other terms use earlier coefficients. If $M_2(n)=0$, the first nonlinear term therefore requires $p=7-6/t$. There must be such a term since the binary form $z$ would have a multiple root at infinity. Thus $t=3$ or $6$. In each case there is only one exceptional index. Normalize its nonzero coefficient to one by choosing $\delta$. Every later coefficient is forced. If $t=4$ there is no exceptional index. Here $\kappa$ must be nonzero, the first nonlinear term occurs at $p=4$, and normalizing that coefficient to one also fixes $\kappa$. Again the rest is forced.

For each of $t=3,4,6$ there is consequently at most one possible nonaxial leading harmonic up to a scalar and a complex orthogonal transformation. The next section gives concrete representatives, verifies their defining identities and excludes the later corrections required by (1).

### B.4. Three representatives and their angular calculus

Put $\eta=(3+\sqrt5)/2$. Use the following real homogeneous harmonics.
$$
\begin{aligned}
 X_3&=abc,\\
 X_4&=\tfrac14\left(5(a^4+b^4+c^4)-3Q^2\right),\\
 X_6&=\tfrac{21}4(\sqrt5-2)(b^2-\eta c^2)(c^2-\eta a^2)(a^2-\eta b^2)-\tfrac14 Q^3 .
\end{aligned}
$$
Here $X_t$ is a scalar polynomial, distinct from the vector field $X$ in $XD=0$. Put $q=2t-2$, $Y_t=\nabla X_t\cdot\nabla X_t$ and temporarily set $x=X_t|_{S^2}$, $y=Y_t|_{S^2}$. The following table gives $A=\Delta Y_t$, $B_1=\nabla X_t\cdot\nabla Y_t$ and $C_1=\nabla Y_t\cdot\nabla Y_t$ on the unit sphere.
$$
\begin{array}{c|l|l}
 t&A&B_1\\ \hline
 3&4&4x\\
 4&72+72x&8-2y+72x+48x^2\\
 6&960+960x&192-12y+960x+660x^2
\end{array}
$$
$$
\begin{array}{c|l}
 t&C_1\\ \hline
 3&4y+12x^2\\
 4&72y+192x+24xy+576x^2\\
 6&960y+11520x+240xy+23040x^2+5040x^3
\end{array}
$$
These finite polynomial identities can be checked by differentiation. To compare ambient polynomials of degree $d$, replace $x^i y^j$ on the right by $X_t^i Y_t^j Q^{(d-it-jq)/2}$. The same direct checks give $\Delta X_t=0$ and a nonzero Jacobian polynomial for $(Q,X_t,Y_t)$. Explicit verification is included in the accompanying script.

This also verifies that the representatives belong to the classes in §B.3. Indeed $2M_2=\Delta Y_t$ for $U=X_t$. Homogenizing the $A$ column gives zero on the cone for $t=3,6$ and $72X_4$ there for $t=4$. A root of multiplicity $2\le r<t$ would contradict (6), since its order $2r-4$ is finite and, for $t=4$, strictly less than $r$. A multiplicity $t$ would imply axiality and a vanishing Jacobian. Reality excludes larger multiplicities. Thus the roots are simple, and the uniqueness argument in §B.3 applies to each representative.

It follows that the candidate $U$ must have the form $U(\omega)=\xi X_t(O\omega)$ where $\xi\ne0$ and $O$ is complex orthogonal. We need no assumption that $O$ is real. Use
$$
 x=U(\omega)/\xi,\qquad y=M_1(\omega)/\xi^2 .
$$
They are constant complex multiples of real local coordinates on some patch of the real sphere. Indeed the homogeneous Jacobian polynomial stays nonzero under the invertible transformation, and cannot vanish on the entire real sphere by homogeneity. Differentiation in $x,y$ means ordinary real-coordinate differentiation divided by the respective nonzero constants. Polynomial identities in these variables are genuine coefficient identities, since the two underlying real variables range over an open set. The tables continue to apply by complex orthogonality, using bilinear dot products throughout. Euler's identity then gives the angular rules
$$
\begin{aligned}
 \Gamma(x,x)&=y-t^2 x^2,&\Gamma(x,y)&=B_1-tqxy,&
 \Gamma(y,y)&=C_1-q^2 y^2,\\
 \Delta_S x&=-t(t+1)x,& \Delta_S y&=A-q(q+1)y .
\end{aligned} \tag{7}
$$

### B.5. Finite obstructions to the three shapes

Set $\lambda=\xi s^t$, $G_0=1$, $G_1=x$, $G_n=\xi^{-n} f_{nt}$. Thus $F=\sum_{n\ge0}\lambda^n G_n$. At step $n$ use the already determined coefficients and set $G_i=0$ for $i\ge n$ just to compute $R_n=[\lambda^{n+1}]\mathcal D$ from (1). Restoring the unknown $G_n$, the two equations to solve are
$$
 \partial_y G_n=-R_n/\mu_{nt},\qquad
 \mathcal L_n G_n=0,\quad \mathcal L_n=\Delta_S+nt(nt+1). \tag{8}
$$
The recurrence below spells out the calculation. Indices in each sum are nonnegative.
$$
\begin{aligned}
 H_i&=\sum_{a+b=i}\big[(1+ta)(1+tb)G_aG_b+\Gamma(G_a,G_b)\big],\\
 P_i&=\sum_{a+b=i}\big[(1+ta)(4+tb)G_aH_b+\Gamma(G_a,H_b)\big],\\
 V_i&=(G_i,H_i,P_i)^T,\qquad A_i=\operatorname{diag}(1+ti,4+ti,7+ti),\\
 R_n&=\sum_{a+b+c=n+1}\det(A_aV_a,\partial_x V_b,\partial_y V_c).
\end{aligned} \tag{9}
$$
In the last sum $b,c\ge1$ suffice. The bilinear chain rule and (7) evaluate $\Gamma$. For any polynomial $g$,
$$
 \Delta_S g=\Gamma(x,g_x)+\Gamma(y,g_y)-t(t+1)xg_x+(A-q(q+1)y)g_y.
$$

Here is how the $x$-only freedom in (8) is exhausted. Let $B_0$ be the integral of $-R_n/\mu_{nt}$ in $y$ with zero integration constant. Any candidate has the form $B_0+Z(x)$, where $Z$ was not assumed polynomial. Since
$$
 \mathcal L_n Z=(y-t^2 x^2)Z''-t(t+1)xZ'+nt(nt+1)Z ,
$$
the coefficient of $y$ forces $Z''=-[y]\mathcal L_n B_0$. Integrate twice with zero constants. The two remaining affine coefficients are uniquely forced by the constant and linear terms in the residual, since their multipliers are $nt(nt+1)$ and $nt(nt+1)-t(t+1)$ respectively. This procedure gives a unique polynomial candidate. Any nonzero residual after these operations rules it out.

For transparency, the complete input remainders for this short recurrence are
$$
\begin{array}{c|l|l}
 t&R_2&R_3\\ \hline
 3&28&2624x/5\\
 4&60&8118x/7+12678/91\\
 6&160&35020x/11+311560/209
\end{array}
$$
and for $t=3$ only,
$$
 R_4=\frac{129514}{25}x^2-\frac{18502}{75}y+\frac{21832}{975}.
$$
For example, at $t=3$ the two successive solutions are
$$
 G_2=\frac{77}{30}x^2-\frac7{30}y+\frac1{45},\qquad
 G_3=\frac{697}{90}x^3-\frac{41}{30}xy+\frac{41}{195}x .
$$
The residuals $\mathcal L_n G_n$ for the forced candidates are
$$
\begin{array}{c|c|c|c}
 t&n=2&n=3&n=4\\ \hline
 3&0&0&-64288 x^2/1287\\
 4&0&150255 x^2/572&\text{already excluded}\\
 6&0&1409100 x^2/323&\text{already excluded}
\end{array}
$$
Equivalently, if a candidate leaves a residual $c x^2$, any correction still satisfying the determinant must be $Z(x)$. The coefficient of $y$ in $\mathcal L_n Z=-c x^2$ forces $Z''=0$, and then its left side is affine. This also proves uniqueness in each zero-residual step.

No nonzero multiple of $x^2$ vanishes on the coordinate patch. Thus the three possible nonaxial shapes all fail. By §B.1 every term of the convergent series is consequently axial about the same line. The resulting infinitesimal rotation $K$ satisfies $K\Phi=0$ on the end. Hence $K\cdot B=0$ and $[K,B]=0$ there and, by analyticity, on the connected vacuum domain. This finishes the higher-degree case.

### B.6. Verification

The second part of `check.py` uses Python 3 and [SymPy 1.13.1](https://pypi.org/project/sympy/1.13.1/). Run `python3 check.py` with assertions enabled. It checks the multiplicity coefficient in (6), the homogeneous model identities and the recurrence (9), including the separate quadrupole case with symbolic trace and determinant. Its output lists each remainder, the forced candidate and the final residual. The finite computations certify the stated polynomial arithmetic. The reduction of all degrees to these cases is an analytic argument.

## References

- **[ZC]** Xinglang Zhang and Zhiqing Cui, [Can vacuum quasisymmetry be purely local and asymmetric?](https://github.com/DelicateNorman/vacuum-germ/blob/478dc8a5f2b61ed8ffee850824663f641cbfcc12/proof.md), 26 December 2026, fixed manuscript linked from [proposal #8551](https://github.com/OpenRSI-Foundation/physics-commons/issues/8551). Sections 2 and 5–12 supply the identities, the positive-degree classification and the variation method used and extended above.
- **[GP]** Siddhartha Gadgil and Vamsi Pritham Pingali, [Exterior vacuum magnetic fields cannot be exactly quasisymmetric and twisted](https://hexagonmath.org/pdf/2612.04185v1), Hexagon 2612.04185v1, 19 December 2026. See the exterior decay convention in §1.1, Theorems 1.1 and 2.2 and Proposition 2.1.
- **[ABR]** Sheldon Axler, Paul Bourdon and Wade Ramey, [Harmonic Function Theory](https://www.axler.net/HFT.pdf), second edition, Chapter 10, Laurent expansion and Proposition 10.7.
- **[C1]** Fumito Chiba, [Rigidity of strong quasisymmetry near axisymmetric magnetic fields on toroidal shells](https://doi.org/10.5281/zenodo.25502019), §12, as cited in the proposal.
- **[C2]** Fumito Chiba, [Axisymmetry of exactly quasisymmetric magnetic fields without a magnetic axis](https://doi.org/10.5281/zenodo.25574479), Theorem A and p. 130, as cited in the proposal.
- **[C3]** Fumito Chiba, [follow-up on toroidal shells](https://doi.org/10.5281/zenodo.25586361), Remark 2.4 and p. 31.
- **[BD]** Michael A. Bennett and Sander R. Dahmen, [Klein forms and the generalized superelliptic equation](https://personal.math.ubc.ca/~bennett/BeDa.pdf#page=6), pp. 6–7.
- **[GZ]** Guangjian Zhang, [Exactly quasisymmetric magnetohydrostatic equilibria are axisymmetric](https://arxiv.org/abs/2612.23286v1), 2026. The abstract specifies a solid torus and nested surfaces.

**Acknowledgment.** OpenAI Codex assisted with the derivations, literature search, checks and writing.

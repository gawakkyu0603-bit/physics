# A uniform force derivative excludes stable orbits of like-charged conducting spheres

Yohtaro Soga · Independent researcher

## Result and relation to earlier work

In the fixed-charge, instantaneous electrostatic model of [PC-91565, proposal #15720](https://github.com/OpenRSI-Foundation/physics-commons/issues/15720) by Xinglang Zhang and Zhiqing Cui, take radii $a,b>0$, distance $d>a+b$, charges $Q_1,Q_2>0$, and Coulomb constant one. Write $U$ for the energy minus the isolated self energies and $F=-U'$ at fixed charges. Then

$$
 (d^3 F)' \ \ge\ \frac{11}{12}Q_1 Q_2>0. \tag{1}
$$

Thus there is **no radially stable circular orbit**. At any circular orbit the second derivative of $U+\ell^2/(2\mu d^2)$ is $-(d^3F)'/d^3<0$. Attraction is allowed. No optimality of the factor in (1) is claimed.

The proposers' [fixed note, Sections 1–5](https://github.com/DelicateNorman/like-charge-orbit-stability/blob/162b2435ae70218814ec9331c5e3ba5ceb6a11ea/proof.md) proves exclusion for equal radii, nonnegative interaction energy or $d\ge 8(a+b)/7$. We use their response identity. The new step is to control the cost on **either one** of the two multipole blocks after minimizing over the other. A return from one sphere to itself at contact has the discrete Laguerre heat kernel. This gives a uniform weighted estimate even where the norm of the two-sphere coupling approaches one.

## 1. Reduction to a one-block inequality

Here are the normalizations and the argument of the fixed note for reference. Set $r=a/d$, $s=b/d$ and define, on indices $n,m\ge1$,

$$
 K_{nm}=\binom{n+m}{n}r^{n+1/2}s^{m+1/2},\quad
 L=\begin{pmatrix}0&K\\K^*&0\end{pmatrix},\quad H=I+L,\quad
 D_{nn}=2n+1,\quad f(r)_n=r^{n+1/2}.
$$

Use $D$ on either block or both. All vectors may be taken real. With the polar axes pointing toward the other center, the external potential of sphere $i$ has multipoles $q_{i,n}(a_i/R)^{n+1}P_n(\cos\theta)/\sqrt{a_i}$ in its own coordinates, $q_{i,0}=Q_i/\sqrt{a_i}$. Translating along the axis by the binomial series gives the displayed $K$ with the indices extended to zero for the monopoles. In the weighted energy $W=dU$ the positive degrees $p=(X,Y)=\sqrt d\,(q_{1,+},q_{2,+})$ minimize
$$
 Q_1Q_2+\tfrac12\langle p,Hp\rangle+
 \langle p,(Q_2 f(r),Q_1 f(s))\rangle.
$$
Indeed the stationarity equations set all nonconstant boundary modes to zero, and the value follows from half the charge-potential pairing. At contact the extended kernel has row sum $\sqrt{s/r}$ and column sum $\sqrt{r/s}$ when $r+s=1$. Rescaling from contact gives $\|K\|\le(r+s)^3<1$ on positive degrees. Hence the solution is unique, has exponentially decreasing coefficients, and depends smoothly on $\log d$ locally away from contact.

At the minimum $Hp=-(Q_2 f(r),Q_1 f(s))$ and $W=Q_1Q_2-\langle p,Hp\rangle/2$. Denote differentiation in $\log d$ by a dot. Differentiating $H$ gives $\dot H=-(DL+LD)/2$ and the source derivative is $-D/2$ times the source. Thus $\dot p=Dp/2-H^{-1}Dp$ and the stationary energy derivative is $\dot W=\langle p,Dp\rangle/2$. Consequently
$$
 2(d^3F)'=2(W-\ddot W)=2Q_1Q_2-\langle p,Hp\rangle+E,
 \qquad E=\langle Dp,(I-L)(I+L)^{-1}Dp\rangle. \tag{2}
$$

Put $B=KK^*$. The upper left block of the inverse of $(I-L)(I+L)^{-1}$ is $(I+B)(I-B)^{-1}$. Minimizing the quadratic form over the second component with first component $DX$ fixed therefore gives
$$
 E\ge \langle DX,(I-B)(I+B)^{-1}DX\rangle
 \ge \tfrac12\langle DX,(I-B)DX\rangle .
$$
We prove below that for **both** orientations
$$
 \langle DX,(I-B)DX\rangle\ \ge\ 2\langle X,(I-B)X\rangle. \tag{3}
$$
On completing the square,
$$
 \langle p,Hp\rangle=\langle X,(I-B)X\rangle+\|Y+K^*X\|^2
 \le E+Q_1^2\|f(s)\|^2 .
$$
Interchanging spheres gives the same bound with $Q_2^2\|f(r)\|^2$. The smaller remainder is at most their geometric mean. Since $(1-r^2)(1-s^2)=(1+rs)^2-(r+s)^2\ge rs(2+rs)$,
$$
 \|f(r)\|\|f(s)\|=\frac{(rs)^{3/2}}{\sqrt{(1-r^2)(1-s^2)}}
 \le\frac{rs}{\sqrt{2+rs}}\le\frac16 .
$$
Substitution in (2) proves (1) subject to (3).

## 2. Contact majorant

It suffices to prove (3) on finite vectors, by truncation in the graph norm of $D$. In the matrix of the difference in (3) the coupling enters as $-(D_nD_m-2)B_{nm}$ with $D_n=2n+1$. These coefficients of $B_{nm}$ are negative for every pair. We may take absolute values of the input, enlarge $r,s$ to $\alpha=a/(a+b),\ \beta=b/(a+b)$, and include degree zero in the intermediate sum forming $KK^*$. This only lowers the form. Denote the enlarged return kernel, with also the outside indices allowed to be zero, by $P$. Inputs to the form still vanish at zero.

Set $t=1/\beta$. Summing first over the final degree and then over the intermediate degree gives
$$
 \sum_{m\ge0} P_{nm} z^m=
 \frac{\alpha^{n+1}\beta(1-\alpha z)^n}
 {(1-\alpha z-\beta^2)^{n+1}}
 =\frac{[1+(t-1)(1-z)]^n}{[1+t(1-z)]^{n+1}}. \tag{4}
$$
This is symmetric as a matrix and has row sums one. Equivalently
$$
 P_{nm}=\int_0^\infty e^{-(1+t)u}L_n(u)L_m(u)\,du, \tag{5}
$$
where $L_n$ are ordinary Laguerre polynomials. Indeed integrate the two generating functions $(1-z)^{-1}\exp(-uz/(1-z))$ and compare coefficients near zero. At $t=0$ this integral gives orthonormality with weight $e^{-u}$. This representation is the order-zero Laguerre heat kernel (see [Kostenko, 2021](https://doi.org/10.1007/s11005-021-01372-7)). We prove the required inequality for its compression to positive indices. No inverse of an operator at contact is used.

## 3. Large return time, $t\ge3$

For a finite vector $v$ supported on positive degrees, let $V=\sum v_n L_n$. For another finite vector $g$ of norm one supported there, let
$Z=\sum_{n\ge1}(g_n/D_n)(L_n-1)$.
By orthogonality, $\langle D^{-1}v,g\rangle=\int VZ e^{-u}\,du$. Cauchy–Schwarz with weight $1-e^{-tu}$ bounds its square by
$$
 \langle v,(I-P)v\rangle\int_0^\infty
 Z^2 e^{-u}\left(1+\frac1{tu}\right)du,
$$
since $(1-e^{-tu})^{-1}\le1+1/(tu)$. Subtracting the constant polynomial is permitted precisely because $v_0=0$.

Write $H_n=\sum_{j=1}^n 1/j$. The norm squared of $L_n-1$ for weight $e^{-u}/u$ is $H_n$. To see this, the generating function of $L_j-L_{j-1}$, including $L_0$ at index zero, is $\exp(-uz/(1-z))$. For two such series with their constant terms removed, integrating their product against $e^{-u}/u$ gives $-\log(1-zw)$ by the elementary exponential difference integral. Thus the differences at positive indices are orthogonal with squared norms $1/j$.

By orthogonality for the first weight and Cauchy–Schwarz for the second, the integral in the bound is at most
$$
 \frac19+\sum_{n\ge1}\frac1{(2n+1)^2}
 +\frac1t\sum_{n\ge1}\frac{H_n}{(2n+1)^2}
 \le \frac19+\frac{\pi^2}8-1+\frac{\pi^2}{24t}<\frac12 .
$$
For the last sum interchange the order and use
$\sum_{n\ge j}(2n+1)^{-2}\le1/(4j)$ by integration over centered unit intervals of the convex function $1/(4x^2)$. The strict inequality uses $\pi^2<10$. Take the supremum over $g$ and set $v=DX$. This gives $\langle DX,(I-P)DX\rangle\ge2\|X\|^2$, enough by (5).

## 4. Smaller return time, $0<t\le3$

Write $y=t/(1+t)\le3/4$, $x=1-y$, $c=3/20$. On positive indices use
$$
 h_n=\frac1{n+1}+cy^2{\bf1}_{n=1}.
$$
It suffices to show for every $n\ge1$
$$
 R_n=(D_n^2-2)h_n-\sum_{m\ge1}(D_nD_m-2)P_{nm}h_m\ge0. \tag{6}
$$
Indeed apply $2X_n X_m\le X_n^2 h_m/h_n+X_m^2 h_n/h_m$ to the nonnegative symmetric interaction coefficients. The sums converge by (4).

By (4), $P_{n0}=xy^n$, $P_{n1}=xy^{n-1}(y^2+nx^2)$, and integration of (4) from zero to one with $u=(1-z)/(1+t(1-z))$ gives
$$
 I_n=\sum_{m\ge0}\frac{P_{nm}}{m+1}
 =\int_0^x\frac{(1-u)^n}{1-tu}\,du .
$$
Using $D_m/(m+1)=2-1/(m+1)$ yields
$$
 R_n=(2n+3)(I_n-1/(n+1))+(2n-1)xy^n+
 cy^2[7{\bf1}_{n=1}-(6n+1)P_{n1}]. \tag{7}
$$

For $n\ge44$, retain the terms $1+tu$ in the integrand multiplier. Substituting $u=xv$ and using $1-xv\ge1-v$ gives
$$
 I_n-\frac1{n+1}\ge-\frac{y^{n+1}}{n+1}+
 \frac{xy}{(n+1)(n+2)}.
$$
Hence $R_n/(xy)\ge1/n-(12+2n^2)(3/4)^n>0$. Here $x\ge1/4$, $c(6n+1)(1+n)\le2n^2$ in this range, and $n(12+2n^2)(3/4)^n$ is below one at 44 and decreases by a factor at most $(45/44)^3(3/4)<1$.

The remaining **finite rational certificate** is specified here in full. In (7) replace $I_n-1/(n+1)$ by the following lower bound, obtained by retaining powers of $tu$ through degree four and expanding $(1-v+yv)^n$ after $u=xv$:
$$
 -\frac{y^{n+1}}{n+1}
 +\sum_{k=1}^4 x y^k\sum_{j=0}^n
 \frac{\binom{n}{j}y^j}{(n+k+1)\binom{n+k}{j+k}} .
$$
Divide the resulting right hand side of (7) by $y$ to obtain $\sum_{i=0}^N a_i y^i$ with $N=n+5$ (zero padding allowed). For $1\le n\le44$ all 1,254 rational numbers
$$
 b_j=\sum_{i=0}^j a_i(3/4)^i\binom ji/\binom Ni,\qquad 0\le j\le N
$$
are positive. Their minimum is $1177/30720$ at $(n,j)=(1,6)$. The accompanying check_spheres.py computes exactly these numbers using integer fractions. These are the Bernstein coefficients on $[0,3/4]$, so the polynomial lies above zero there. This proves (6), then (3) and (1).

## Scope

The proof concerns only the conservative model stated in the question. It does not preclude a zero of the total radial force, nor does it treat unlike charges, finite permittivity, charge transfer or radiation. The earlier opposite-charge orbital work of [Banerjee, Taylor and Banerjee](https://arxiv.org/abs/0808.3993) and the close-range attraction discussed by [Lekner (abstract)](https://doi.org/10.1098/rspa.2012.0133) address different sign or derivative conditions. [PC-91453](https://github.com/OpenRSI-Foundation/physics-commons/issues/14231) varies permittivity at fixed geometry.

The multipole framework also appears in [the PC-91453 note](https://github.com/DelicateNorman/dielectric-force-sign/blob/381bde8cd679f5794ff4c2c6ded83a6b6cfa9d29/proof.md). Its monotonicity result for the scaled force concerns $d^2 F$. The sign implications in [#15464](https://github.com/OpenRSI-Foundation/physics-commons/issues/15464) and the claim in [#15620](https://github.com/OpenRSI-Foundation/physics-commons/issues/15620) concern varying permittivity at fixed geometry. Our estimate is for the derivative of $d^3 F$ in the conductor problem.

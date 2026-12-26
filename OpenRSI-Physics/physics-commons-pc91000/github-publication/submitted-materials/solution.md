# A sharp global bound for the two-harmonic thermal Josephson diode

Yohtaro Soga · Independent researcher · [Physics Commons PC-91000](https://github.com/OpenRSI-Foundation/physics-commons/issues/8970#issuecomment-8102035879)

## 1. Result and inputs

**Theorem.** In the stationary overdamped model of [PC-91000](https://github.com/OpenRSI-Foundation/physics-commons/issues/8970), for every $a,b>0$ and every relative phase,

$$
|\eta|\leq \eta_* .
$$

Thus the proposed quarter-period design is globally optimal. This is a computer-assisted proof. Its finite inequalities are checked by [check.cpp](check.cpp), with [run output](check-output.txt) and [reproduction instructions](README.md).

The question and the candidate are due to Xinglang Zhang and Zhiqing Cui. Write $x_*=(a_*,b_*,p_*,n_*)$ for the exact stationary point in the box specified by the question. We use its defining stationarity and box, and use their [fixed note, Sections 11–12](https://github.com/DelicateNorman/thermal-diode/blob/578b13d2a2f5a9f92cadc3ec89aaf0c6361307b0/proof.md) for existence, uniqueness in that box and attainment of the two peak heights at this design. The stationary integral and forward phase comparison in Sections 2–3 of their note are also prior results. The new task here is to compare with every competing design. In particular the original local optimality statement alone gives no convenient numerical neighborhood for joining a global certificate.

Use their units with diffusion coefficient one, force $f(\phi)=a\sin\phi+b\sin(2\phi+\theta)$ and $\delta=\theta+\pi/2$. Let $q>0$ denote the magnitude of the signed bias. For $d=\pm1$ write $F_d(q,\delta)=d\,\mathbb E_{dq}f(\phi)$ and $C_d(\delta)=\max_{q>0}F_d(q,\delta)$, suppressing amplitude arguments when clear. Put

$$
D=\frac{F_+(p_*,0)}{F_-(n_*,0)}\bigg|_{(a_*,b_*)}
=\frac{1+\eta_*}{1-\eta_*}.
$$

We prove $C_+(\delta)\le D C_-(\delta)$ for all phases. A shift $\delta\mapsto\delta+\pi$ swaps the polarities, so the opposite comparison follows too. The proof uses the exact $D$ at contact. Only auxiliary inequalities use the enclosure $2.0942137164<D<2.0942137165$, checked below.

The main simplification is convexity of the **peak height** as a function of amplitudes. One can majorize the forward peak throughout a polygon by tests at its vertices. A single affine minorant of the reverse peak on the same polygon works for every phase. Near equality we compare against a moving reverse trial bias, with a Hessian estimate on a box of specified size.

## 2. Transport, tails and phase

Write $R=a+b$, $w(q)=1-e^{-2\pi q}$ and use uniform angular averages. Integrating the stationary flux equation $(q-f)\rho-\rho'=j$ with the periodic boundary condition and unit mass gives the speed $v=2\pi j$. Reflection reduces negative bias to positive bias. In the notation of the proposal,

$$
\begin{aligned}
H_d(q,\delta)&=\int_0^{2\pi} e^{-qz}
\left\langle
 \exp\big[2a\sin(z/2)\cos\psi+d b\sin z\cos(2\psi+\delta)\big]
\right\rangle dz,\\
J_d(q,\delta)&=H_d(q,\delta)/w(q)=1/v_d(q,\delta),\\
F_d(q,\delta)&=q-1/J_d(q,\delta).
\end{aligned}
$$

Equivalently $J_d$ integrates the same averaged expression over $0<z<\infty$. The angular average is periodic in $z$ since a shift of $\psi$ by $\pi$ absorbs the sign change of the first harmonic. Hence $J_d$ decreases in $q$. Strict Jensen gives $qJ_d>1$ when $R>0$. Also $F_d\le R$.

For $q>R$, let $g$ be the force in the selected direction. Jensen on each interval of length $z$ bounds the exponential of its integrated force by the interval average of $e^{zg}$. Averaging in the starting phase and integrating in $z$ gives

$$
J_d\le \left\langle(q-g)^{-1}\right\rangle
=\frac1q+\left\langle\frac{g^2}{q^2(q-g)}\right\rangle.
$$

Thus $F_d\le q^2(J_d-1/q)\le R^2/[2(q-R)]$ using $\langle g^2\rangle=(a^2+b^2)/2$. Together with $F_d<q$ this proves existence of interior peaks.

**Small amplitudes.** If $R\le 1/2$, draw $z$ exponentially at rate $q$ and $\psi$ uniformly. Let $U$ denote the exponent inside the angular average for $d=+1$. Then $K_\pm=qJ_\pm=\mathbb E e^{\pm U}$ by shifting $\psi$ by $\pi$ in the negative case. We have $\mathbb E U=0$ and $|U|\le2R\le1$. The power series give $|\sinh U-U|\le(\cosh U-1)/3$ term by term. Consequently

$$
|(K_+-1)-(K_--1)|\le ((K_+-1)+(K_--1))/3 .
$$

The ratio between the two positive excesses in either order is at most two. Passing to $F_d=q(K_d-1)/K_d$ only reduces the larger-to-smaller ratio. Maximizing separately preserves both comparisons, sufficient since $D>2$.

**Phase bounds.** For $0<z<\pi$ put $A=2a\sin(z/2)$, $B=b\sin z$, $\lambda=e^{-2q(\pi-z)}$ and $h(u)=\cosh(A\cos(u/2))$. Fold $u=2\psi$ modulo $2\pi$ and pair $z$ with $2\pi-z$. The paired average, up to the positive factor $e^{-qz}$, is

$$
\big\langle h(u)\,[e^{dB\cos(u+\delta)}+\lambda e^{-dB\cos(u+\delta)}]\big\rangle_u .
$$

For the forward sign each Fourier coefficient of $h$ and of the bracket before shifting is nonnegative. This follows by expanding the exponentials, with only even powers in $h$ and factor $1+\lambda(-1)^j$ at power $j$ in the bracket. Therefore $F_+(q,\delta)\le F_+(q,0)$.

For the reverse sign the bracket is $k(c)=e^{-Bc}+\lambda e^{Bc}$ at $c=\cos(u+\delta)$. **If $q\ge b$**, then $\lambda e^{2B}\le1$ since $\sin z\le\pi-z$. Thus $k$ is decreasing in $c$ and $h$ is increasing in $\cos u$. The average is minimal for $\delta=0$. Indeed, for two oppositely ordered functions of the same variable, superlevel sets are nested from opposite ends of its distribution. Their overlap is the smallest allowed by the two measures. Integrating this overlap over both levels proves the assertion for any shift. This proves

$$
F_-(q,\delta)\ge F_-(q,0)\qquad(q\ge b).
$$

For every $q>0$ one can instead retain just $0<z<\pi$. The same argument with $\lambda=0$ applies unconditionally. Write $H^{(h)}$ for $H_-(q,0)$ restricted to this half and $H^{(f)}$ for the full $H_-(q,0)$. We obtain

$$
J_-(q,\delta)\ge H^{(h)}(q)\quad(q>0),\qquad
J_-(q,\delta)\ge H^{(f)}(q)\quad(q\ge b),
$$

where we have also used $w\le1$. We keep the exact $w$ in the local comparison.

## 3. Convex peak heights and reverse supporting planes

For fixed phase, $\log J_d$ is jointly convex in $(a,b,q)$ on $q>0$ by Hölder applied to the infinite-length integral. For a nonnegative level $c$,

$$
C_d\le c\quad\Longleftrightarrow\quad
\log s+\log J_d(a,b,c+s,\delta)\le0\quad\text{for every }s>0 .
\tag{1}
$$

Indeed $q\le c$ is automatic and the remaining biases are precisely $q=c+s$. Thus the epigraph is convex. More specifically, for an affine level $T(a,b)>0$ and **any common subset** of $s>0$, (1) on that subset follows throughout a polygon from its vertices, separately for each fixed $s$. This last version permits an interval around contact to be treated independently.

To construct $T$, choose one of the reverse integrals $H=H^{(h)},H^{(f)}$, a reference amplitude vector $v$, and one positive trial bias $n$. With $X=2\sin(z/2)\cos\psi$, $Y=-\sin z\cos(2\psi)$, let $H_0$ be $H(v,n)$ and let $H_X,H_Y,H_z$ be the same integrals with the indicated multipliers. Put

$$
\begin{aligned}
m(a,b)&=n+\frac{H_X}{H_z}(a-v_1)+\frac{H_Y}{H_z}(b-v_2),\\
T(a,b)&=D\left(m(a,b)-1/H_0\right).
\end{aligned}
\tag{2}
$$

Here $H_z>0$. The first variation of $H$ along this affine graph vanishes, and convexity of the exponential gives $H(a,b,m(a,b))\ge H_0$ globally. Therefore $D C_-(\delta)\ge T$ wherever $m>0$ for the half integral, or $m\ge b$ and $m>0$ for the full one. These are affine tests. The same $m$ need not maximize the reverse current. The numerical search used to select $n$ has no role in the validity of the plane.

## 4. Coverage in amplitude and bias

For $1/2\le R\le256$ split $R$ into nine doubling bands $[r/2,r]$. Bisect rectangles in $(R,t)$ with $0\le t=b/R\le1$. Every image $(a,b)=(R(1-t),Rt)$ lies in the convex hull of the four corner images by bilinear interpolation. For each rectangle, the checker tries (2) at its center, first with the full integral and then with the half integral if the full plane fails its bias test. It accepts only after verifying the restrictions at all vertices and the following forward inequalities, subdividing otherwise.

At a vertex let $c$ be a positive lower bound on $T$. If $c\ge R$ the test is immediate. Otherwise use (1) at $\delta=0$ with $c$ in place of $T$, valid by monotonicity of $J_+$ in bias. For $s$ above the computed cutoff, Section 2 gives $R^2/[2(c+s-R)]<c$ and $c+s>R$. For the remaining intervals $[l,u]$ let $L,U$ be upper bounds on $\log J_+(c+l,0),\log J_+(c+u,0)$ respectively, with amplitude arguments suppressed. The checker uses either $\log u+L<0$ or

$$
\log t_0-1+l/t_0+L<0,\qquad \log t_0-1+u/t_0+U<0
$$

for some $t_0>0$. The latter bounds $\log s$ by its tangent at $t_0$ and $\log J_+$ by its endpoint chord. Failure of a sufficient test can lead to bisection. The left endpoint $l=0$ requires no evaluation of $\log 0$. Only cells certified in Section 5 can omit the common interval $[1.448,1.466]$ of $s$. The endpoints 1.448 and 1.466 refer to the same stored binary64 values on both sides of this comparison.

**Unbounded amplitudes.** At $R=256$ use one half-integral plane with $v=256(1-t,t)$, $t=22818/65536$. The two endpoint tests certify $C_+(0)\le T$ on the whole segment. The checker also verifies that both slopes of $T$ exceed one, so $m$ stays positive as either amplitude increases. For any nonnegative increment $h=(h_1,h_2)$,

$$
C_+(x+h,0)\le C_+(x,0)+h_1+h_2 .
$$

In fact convexity at $x+h$ between $x$ and $x+Lh$ with $L>1$, followed by the static upper bound at the latter and $L\to\infty$, proves this inequality. Every point with $R>256$ is obtained by such an increment from the segment. This proves the bound up to infinity.

## 5. The contact neighborhood

Use local affine coordinates $(x,y,u)$ and two moving biases

$$
\begin{aligned}
a&=a_*+x,\qquad b=b_*+0.53x+y,\\
p&=p_*+1.3972x+0.83934y+u,\\
n&=n_*+0.6796x+0.57565y.
\end{aligned}
$$

In these formulas use the binary64 constants of the checker. The slopes approximate how maximizing biases adjust. Their accuracy as predictors is immaterial. The following box and all comparisons use the same constants throughout,

$$
|x|\le0.01,\qquad |y|\le0.02,\qquad |u|\le0.02.
$$

Here $n>b$, so the reverse comparison of Section 2 applies. Consider the smooth function

$$
G(x,y,u)=F_+(a,b,p,0)-D F_-(a,b,n,0).
$$

It and its gradient vanish at the origin. For the gradient, differentiate the defining log ratio at the exact stationary point and multiply by its forward height. The Hessian of $G$ is strictly negative definite everywhere in the box. In detail, for $S=(1,0.1,0.1)$, the checker bounds

$$
G_{ii}S_i+\sum_{j\ne i}|G_{ij}|S_j
$$

above by $-0.0012,-0.022,-0.027$ respectively. Thus the symmetric matrix with entries $S_i G_{ij}S_j$ has negative diagonal and is strictly diagonally dominant. Integrating the second derivative along segments from the origin gives $G\le0$.

For a rectangle marked local the checker verifies at every corner that $p=T(a,b)+s$ and $s\in[1.448,1.466]$ map into this box. The map is affine, so all interior points satisfy the same bounds. On this omitted interval,

$$
F_+(p,\delta)\le F_+(p,0)\le D F_-(n,0)\le D C_-(\delta).
$$

Elsewhere $p\le T$ is immediate, and $p=T+s$ for the other positive $s$ is covered by Section 4. This argument skips no bias even if the maximizing bias jumps. Together with the other amplitude ranges this proves the theorem, subject to the finite checks detailed below.

## 6. How the finite checks are certified

### Integral derivatives

Use $X=2\sin(z/2)\cos\psi$ and $Y=d\sin z\cos(2\psi)$ at $\delta=0$. With $q=p$ or $q=n$ write $f_i=\partial_i(aX+bY-qz)$ in the three local coordinates. These are fixed multipliers because the map is affine. The first two derivatives of $H$ insert $f_i$ and $f_i f_j$ into the integral. For $F=q-w/H$ the checker uses

$$
F_{ij}=-\frac{w''q_i q_j}{H}
+\frac{w'(q_iH_j+q_jH_i)+w H_{ij}}{H^2}
-\frac{2w H_iH_j}{H^3}.
$$

Here $w'=2\pi e^{-2\pi q}$ and $w''=-2\pi w'$. The exponent is evaluated as a center value plus $\sum_i f_i \Delta_i$ to retain cancellations. For the ratio enclosure alone we use binary64 approximations to the four stated center coordinates of PC-91000, each within $2\cdot10^{-15}$ of its exact value, enlarged on each side by $10^{-13}$, containing the entire defining box. The two heights evaluated there give the enclosure of $D$ in Section 1. Thus the finite checker needs no high-precision approximation of a zero beyond its defining box.

### Discretization

The scheme adapts the proposers' Section 10 contour bounds to both half periods and larger amplitudes. For a band with upper endpoint $r$ we have $R\le r$ and $0<q\le Q=4r+16$. The local check uses $r=32$ and the unbounded extension evaluates integrals only at $r=256$. The angular rule averages at $P=128+2\lceil2.3r\rceil$ equally spaced points. Reflection combines equal terms. The length rule uses $N=72+4r$ Gauss–Legendre nodes on each required half period. In the second half substitute $2\pi-z$. This leaves $X$ unchanged, flips $Y$ and uses actual length $2\pi-z$ in the tilt and multipliers.

At real length and $|\operatorname{Im}\psi|\le1/2$ the exponential modulus is bounded by $\exp(2.26r)$ since $2\cosh(1/2)<2.26$ and $\cosh(1)<2.26$. At real angle use on each length interval the ellipse with midpoint $c$,

$$
z=c+\tfrac\pi2\cos(v+i/2),\qquad v\in\mathbb R .
$$

Then $|\operatorname{Im}z|<0.82$, $\operatorname{Re}z>-0.21$ and $|z|<7$. Hence the exponential modulus is at most $\exp(2.2r+0.21Q)$, using $2\cosh(0.41)<2.2$ and $\cosh(0.82)<2.2$. In either contour calculation all multipliers are bounded by $1000$. Indeed $|X|<2.3$, $|Y|<1.6$, and $|f_i|<14$, including the largest bias slope. The complex variables are shifted one at a time.

For the angular rule shift Fourier contours to bound mode $j$ by $1000 e^{2.26r-|j|/2}$. Only nonzero multiples of $P$ contribute error. Positive length weights sum to at most $2\pi$. For the exact angular average on the length ellipse, the same argument bounds the Chebyshev coefficient of degree $j$ by $2000e^{2.2r+0.21Q-j/2}$. Truncate at $2N-1$. Gauss integrates the polynomial exactly, and both the integral and quadrature of the remainder are bounded by the interval length times its supremum. Thus the total absolute error, even with both half periods, is at most

$$
\frac{4\pi\cdot1000 e^{2.26r}}{e^{P/2}-1}
+
\frac{8\pi\cdot1000 e^{2.2r+0.21Q-N}}{1-e^{-1/2}}
<10^{-20}.
$$

The checker adds an interval of radius $10^{-18}$ to each computed integral before division. The displayed bound is uniform in the local box and covers derivatives as well as values.

### Arithmetic and exhaustive coverage

The program uses IEEE binary64, with round-to-nearest arithmetic, gradual underflow, no fast math and no fused contraction. Each elementary interval operation expands the rounded endpoints outward by one representable step. FLINT/Arb encloses all Gauss nodes, weights and trigonometric factors. MPFR with directed rounding handles scalar logarithms and exponentials. To accelerate the inner sums, the program tabulates $\exp(j/128)$ with directed MPFR bounds. For residual $y$ with verified $|y|<0.01$, the degree-five Taylor remainder is bounded by $e^{0.01}0.01^6/720<2\cdot10^{-15}$. For arguments below $-700$, $[0,10^{-304}]$ suffices. Every integral sum uses interval arithmetic. The ordinary floating-point exponential used to propose a reverse trial bias is absent from all acceptance tests.

All finite amplitude rectangles start with dyadic endpoints. At depth $d$ the total number of bisections in the two dimensions is $d$, so the products defining a corner or midpoint have at most $d+4$ significant bits. The depth limit 38 leaves these operations exact. Bias subdivisions share the same stored endpoint between children. The real interval comparisons for the tail are rechecked after rounding. Unresolved amplitude cells cause an abort.

The saved run has 319 terminal amplitude cells, nine of them using the local comparison, with maximum depth 27. Both slopes for the unbounded extension exceed $1.013$. The reported numerical endpoints are for diagnosis. The comparisons in the code are made before output rounding. No uniqueness assertion for arbitrary bias peaks is required.

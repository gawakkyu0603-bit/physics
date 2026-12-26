# A uniform finite-shear threshold on expanding windows

Yohtaro Soga (Independent researcher)

## 1. Result

Consider Physics Commons [PC-91010, issue 9025](https://github.com/OpenRSI-Foundation/physics-commons/issues/9025). Let $U(x)=x^2/2$ and write $V(X+c(X))=X^2/2$ with $c$ real, even, Schwartz and $\|c'\|_\infty<1$. Put $H_P=-\partial_x^2/2+P$, and let
$$
\Delta=-\beta^{-1}\operatorname{Tr}\big[\log(1+ze^{-\beta H_V})-\log(1+ze^{-\beta H_U})\big].
$$
Write $z_*$ for the first positive zero of
$$
S(z)=\frac1{\sqrt\pi}\int_0^\infty\frac{ze^{-s}(1-ze^{-s})}{(1+ze^{-s})^3}\frac{ds}{\sqrt s},
\qquad a_*=\sqrt{5/8},\qquad \dot S=zS'(z).
$$

**Result in brief.** We prove the first correction to the threshold uniformly over all admissible finite shears supported in a growing window of radius $R\le C\beta^{-1/2+\epsilon}$, for every fixed $C>0$ and $0<\epsilon<1/2$. We first prove a simpler version and then obtain this larger range in the appendix.

**Theorem (initial range).** Let $R=R(\beta)\to\infty$ with $\beta R^4\to0$. Restrict the infimum defining $z_G$ to shears supported in $[-R,R]$, and call it $z_{G,R}$. Then
$$
z_{G,R}(\beta)=z_*\big(1+a_*\beta+o(\beta)\big).
$$
In particular, for each fixed $a<a_*$ and sufficiently small $\beta$, $\Delta\ge0$ simultaneously for all such shears and $0<z\le z_* e^{a\beta}$. There is no common bound on higher derivatives, no uniform margin in the slope condition, and no lower bound on amplitude or width.

This is a partial answer. The original problem allows arbitrary Schwartz tails and there is no restriction on how far the shear extends. The estimate below does not yet cover the thermal radius of order $\beta^{-1/2}$. The exponent $1/4$ in the window condition is a sufficient bound.

Zhang and Cui [1, Sections 2–10] give the simple zero, the infinitesimal threshold and the fixed-shear expansion, including its sharp inequality. Their proof of the latter comparison uses a profile-dependent remainder. Here a different expansion in the bounded potential **difference** $W=V-U$ retains the entire second-order Fourier multiplier. This yields compactness from the sign of the grand potential even for profiles with very large derivatives. The last step extends the fixed-shear inequality to possible limits. Related ideas on Sobolev regularity from heat traces occur in Smith [2] and the smooth perturbed-oscillator setting in Pushnitski and Sorrell [3].

## 2. The uniform expansion

Use unitary Fourier normalization. Since the coordinate change fixes $\pm R$, both $W$ and $c$ vanish off $[-R,R]$, $|W|\le R^2$ and $0\le V\le R^2$ on that interval. For all smooth $f$,
$$
\int(f(V)-f(U))=0,
\qquad
\left|\int W f'(U)\right|\le \tfrac12\|f''\|_{L^\infty([0,R^2])}\|W\|_2^2 .
\tag{1}
$$
These follow from parity after change of variables and Taylor's formula. In particular $\int W=0$ and $\int x^2W=-\int W^2$. Define
$$
m(k)=\min(k^2,\beta^{-1}),\quad
D=\int(1+m^2)|\widehat W|^2,\quad
\widehat F=\mathbf 1_{\{|k|\le\beta^{-1/2}\}}\widehat W,\quad
B(x)=\min(U(x),2R^2).
$$
The cap on $U$ keeps $B$ bounded even when the sharp Fourier projection produces tails. Put
$$
M_{\beta,z}(k)=\frac{12}{z\beta^2}\int_0^1\int_0^{\beta k^2 u(1-u)/2} S(ze^{-s})\,ds\,du.
$$
We claim that uniformly for $0<z\le4$,
$$
\frac{24\sqrt{2\pi}}{z\beta^{5/2}}\Delta
=\int M_{\beta,z}|\widehat W|^2
-\frac{\dot S(z)}{z}
\left(\|W\|_2^2+\int (B+W)|F'|^2\right)+o(D).
\tag{2}
$$
Here $B+W\ge0$, and on $[-2R,2R]$ this coefficient is exactly $V$. The error divided by $D$ tends to zero uniformly over nonzero shears in the window.


### Heat trace and subtraction of the classical part

Set $t=\beta\xi$ with $1/2\le\Re\xi\le3/2$ and $p_t=(2\pi t)^{-1/2}$ using principal powers. By (1) we can subtract the local expression for free particles in a constant potential and write
$$
E(t)=-\frac{\operatorname{Tr}(e^{-tH_V}-e^{-tH_U})-p_t\int(e^{-tV}-e^{-tU})}{t p_t},
\qquad
\Delta=\mathcal M[z^\xi p_t E(t)],
$$
where $\mathcal M[g]=(2\pi i)^{-1}\int_{\Re\xi=1/2}\pi g(\xi)\,d\xi/\sin(\pi\xi)$. The trace formula follows by Mellin inversion of $\log(1+w)$ with factor $1/\xi$. All traces converge absolutely on the line, using real heat traces at $\Re t$. As in [1, Section 2],
$$
\mathcal M[z^\xi\xi^{3/2}]=S(z).
$$
Every polynomial in $1+|\xi|$ occurring in estimates below is denoted by $P_\xi$, which may change from line to line. Bounds below need only hold for $|\Im\xi|\le\log^2(1/\beta)$ if outside this range we have polynomial bounds also in $\beta^{-1}$ with the factor $D$. The omitted tails after integration are then smaller than any power of $\beta$ times $zD$. For $0<z<1$ shift to $\Re\xi=3/2$, including the pole at one, to obtain this factor $z$. For $1\le z\le4$ keep the initial contour.

Write $K_t$ for the oscillator kernel of $H_U$, and
$$
L_t(x)=K_t(x,x)/p_t-e^{-tU(x)}.
$$
Iterate Duhamel in $W$ through degree five, and Taylor expand the subtracted expression to the same degree. For the degree $n$ term the coefficient is $(-1)^{n+1}t^{n-1}/n!$. It multiplies
$$
\int W^n L_t+
\left\langle\prod_{j=1}^n W(x_j)-\frac1n\sum_{j=1}^n W(x_j)^n\right\rangle_{t,n}.
\tag{3}
$$
Here the brackets integrate in all positions against $p_t^{-1}\prod_j K_{t u_j}(x_j,x_{j+1})$ with $x_{n+1}=x_1$, then average over the simplex $u_j\ge0$, $\sum u_j=1$ with uniform probability. Indeed, cyclicity of the trace joins the outer two time gaps. The length of that joined gap appears as a factor in simplex integration, which by cyclic symmetry can be replaced by $1/n$. The semigroup identity gives the displayed diagonal subtraction.

The total remainder in $E$ is bounded by $C P_\xi\beta^5R^8D=o(\beta^3)P_\xi D$. For the trace term, the order-six simplex has six factors $W$ and propagators of $H_U$ or $H_V$. Use the Hilbert–Schmidt estimate
$$
\|W e^{-utH_P}\|_{\rm HS}\le C(u\beta)^{-1/4}\|W\|_2\quad(P=U,V)
$$
for two interior factors, by real-time free kernel domination for nonnegative potentials, and operator norms for the rest. The powers of the two gaps are integrable. The local Taylor remainder uses nonnegativity along the segment from $U$ to $V$. The same trace bound applies to the individual terms with $n\ge2$ at large imaginary time, taking two adjacent gaps in the cyclic representation. For $n=1$ use (1) on $L_t$ as a function of $U$, whose derivative is polynomially bounded in $\beta^{-1},|\xi|$ by the diagonal Mehler formula. These estimates justify the tail convention without a lower bound on $\|W\|_2$.

The diagonal kernel divided by $p_t$ is $(t/\sinh t)^{1/2}\exp[-2U\tanh(t/2)]$. Here the square root of the ratio is the analytic branch continued from positive real time to the right half-plane. A pointwise principal square root of the ratio need not have the correct sign. Thus in the central contour range and on the support,
$$
L_t=-t^2/12+t^3 U/6+O(P_\xi\beta^4(1+U^2)).
$$
The derivative in $U$ of the error is $O(P_\xi\beta^4(1+U))$ by the same Taylor expansion, since $|t|R^2=o(1)$. Using (1) on the error for $n=1$, the diagonal parts of (3), summed with their coefficients, give
$$
-t^3\|W\|_2^2/12+t^3\|W\|_2^2/24+O(P_\xi\beta^4(1+R^2)D).
\tag{4}
$$

### Estimates for the cyclic integrals

A superscript $0$ on the brackets replaces $K_{tu}$ by the free kernel $k_{tu}(h)=p_{tu}e^{-h^2/(2tu)}$. At a fixed base point the free product has mass one. In absolute value it equals a factor bounded by $C P_\xi$ times a real Gaussian bridge with total time $\beta|\xi|^2/\Re\xi$. In particular, moments of order $j$ of the maximum displacement $d$ from the base point are bounded by $C_j P_\xi\beta^{j/2}$ uniformly in the simplex. This follows by taking absolute values and applying convolution of real Gaussians.

In the central range the Mehler ratio for $b=tu$ is
$$
\frac{K_b(x,y)}{k_b(x-y)}
=\left(\frac{b}{\sinh b}\right)^{1/2}
\exp\left(-\frac{(x+y)^2}{4}\tanh(b/2)
-\frac{(x-y)^2}{4}[\coth(b/2)-2/b]\right).
$$
Both coefficients in the exponent after the minus signs have nonnegative real parts for small $|b|$ in the right half-plane. Their linear Taylor terms are $b/2$ and $b/6$, and the real parts of the odd higher terms are $O(|b|^2\Re b)$. Thus the ratio is bounded absolutely. Whenever a product or difference in (3) is nonzero, one site lies in $[-R,R]$ and all positions have modulus at most $R+2d$. The product of ratios then differs from one by at most $C P_\xi\beta(1+R^2+d^2)$. For the two-site case, with base point $x$, the product equals
$$
1-t B(x)+O\left(P_\xi\{\beta(Rd+d^2)+\beta^2(1+R^4+d^4)\}\right).
\tag{5}
$$
Indeed the sum of the leading exponents at coincident sites is $-tU(x)$, and the cap changes $U(x)$ by at most $C d^2$ when $|x|>2R$. The quadratic Taylor remainder of the exponential is bounded by half the squared modulus of its argument for real part nonpositive.

The definition of $D$ gives
$$
\|W-F\|_2\le\beta\sqrt D,\qquad
\|F'\|_2+\|F''\|_2\le 2\sqrt D.
$$
For any displacements $h_i,h_j$ from the base point with moduli $\le d$, the difference $W(x+h_i)-W(x+h_j)$ has $L^2(dx)$ norm $\le C(\beta+d)\sqrt D$ and differs from $(h_i-h_j)F'(x)$ by at most $C(\beta+d^2)\sqrt D$ in this norm. This is Taylor's formula in $L^2$ for $F$. Under the absolute free brackets, replacing a squared difference by $(h_i-h_j)^2 F'(x)^2$ therefore costs $O(P_\xi\beta^{3/2}D)$ in integrated absolute error. A bounded weight at the base point multiplies this estimate by its supremum.


### Evaluation

For $n=2$ the off-diagonal contribution with its coefficient equals $t\langle(W_1-W_2)^2\rangle_{t,2}/4$, where $W_i=W(x_i)$. Use (5) and retain the free part exactly. In the term weighted by $B$, replace the squared difference as above. The free displacement has second moment $t u(1-u)$ with $u$ uniform, hence mean second moment $t/6$. This gives
$$
\frac{t}{2}\int |\widehat W(k)|^2\int_0^1
(1-e^{-t k^2u(1-u)/2})\,du\,dk
-\frac{t^3}{24}\int B|F'|^2+o(\beta^3)P_\xi D.
\tag{6}
$$
The errors divided by $\beta^3D$ are bounded by $C P_\xi(\sqrt\beta R+\beta(1+R^4)+\sqrt\beta R^2)$ from (5), the difference norm and the replacement. The Fourier formula follows by convolution, also for complex time.

For $n=3$ use the exact identity
$$
W_1W_2W_3-\tfrac13\sum W_i^3
=-\tfrac16\Big(\sum W_i\Big)\sum_{i<j}(W_i-W_j)^2 .
$$
Replace the oscillator brackets by free ones at cost $O(P_\xi\beta^4 R^4D)$ including the coefficient. Choose the base point at the argument of each factor $W_i$ in the first sum, and replace the squared differences at additional cost $O(P_\xi\beta^{7/2}R^2D)$. In the free bridge each pair has averaged second moment $t/6$ since one simplex gap has density $2(1-u)$ on $[0,1]$. The result is
$$
-\frac{t^3}{24}\int W |F'|^2+o(\beta^3)P_\xi D .
\tag{7}
$$
For $n=4,5$ the polynomial in brackets in (3) vanishes with its first derivatives on the diagonal, so is bounded in modulus by $C R^{2n-4}\sum_{i<j}(W_i-W_j)^2$ by Taylor's theorem. These terms, with coefficients, are $O(P_\xi\beta^n R^{2n-4}D)=o(\beta^3)P_\xi D$.

Finally insert (4), (6), (7) into the Mellin integral. In (6) use $1-e^{-\xi l}=\int_0^l \xi e^{-\xi s}\,ds$. Absolute convergence follows from $\Re\xi>0$ and the exponential contour weight. The integral of $z^\xi\xi^{5/2}$ is $\dot S(z)$ in the $\mathcal M$ convention. This proves (2).


## 3. Compactness forced by an improvement

Assume a sequence with $\beta\downarrow0$, $0<z\le z_* e^{a\beta}$, $a<a_*$ and $\Delta<0$. All constants below can depend on $a$. Positivity of $S(z)/z$ below $z_*$, its continuous value one at zero and $\dot S(z_*)<0$ follow from [1, Section 2]. Only these properties of the zero are used.

For convenience the following weaker enclosure suffices. As in [1], put $y=z/(1+z)$. Then $S(z)/y=\sum_{d\ge0} b_d y^d$ where
$$
b_d=\sum_{j=0}^d(-1)^j\binom dj(1+j)^{3/2}.
$$
For $d\ge2$ these coefficients are positive and $\le b_2<1$, by integrating $e^{-s}(1-e^{-s})^d s^{-5/2}/\Gamma(-3/2)$ over the positive axis. The representation follows by applying the binomial sum to the integral for $k^{3/2}$ with numerator $e^{-ks}-1+ks$. The series identity follows first near zero by substitution in the Taylor series of $S$ and then by real analyticity. The accompanying checker encloses the first 64 terms by rational arithmetic and bounds the tail by $y^{64}/(1-y)$. It gives $S(3)>0>S(4)$. Strict convexity in $y$ and the sign at 4 show the first zero lies between these values with strictly negative slope.

First, if $z\le z_*-\epsilon$ for any fixed $\epsilon>0$, the multiplier satisfies $M_{\beta,z}\ge c_\epsilon m/\beta$ by integrating $e^{-s}$ in its definition. For a function supported in $[-R,R]$,
$$
\|W\|_2^2\le C R^2\int m|\widehat W|^2.
$$
Indeed $|\widehat W|\le\sqrt{R/\pi}\|W\|_2$ bounds the mass on $|k|\le c/R$ by half its total for small fixed $c$. Also $\int (B+W)|F'|^2\le C R^2\int m|\widehat W|^2$ and $m^2\le m/\beta$. Equation (2) now contradicts negativity. Thus $z\to z_*$.

Put $b=\beta^{-1}\log(z/z_*)$ along the sequence, allowing it to vary. For $z$ close to $z_*$ we have
$$
M_{\beta,z}\ge c_1 m^2+c_1\max(-b,0)m-C_1 m .
\tag{8}
$$
To see this, on $0\le s\le1$ the simple zero and positivity give
$S(ze^{-s})/z\ge c(s+\beta\max(-b,0))-C\beta$, and for $s\ge1$ the integrand is positive. Integrate up to the smaller of one and the given upper limit. The first and second powers of that truncated limit, averaged in $u$, are comparable to $\beta m$ and $(\beta m)^2$ respectively, by restriction to $1/4\le u\le3/4$ for the lower bounds.

Take $N=\sqrt D$ and write $w=W/N$ and $f=F/N$. All may vary with the sequence. Since $-\dot S(z)/z$ is now bounded below by a positive constant, (2) and (8) imply
$$
1+\int(B+W)|f'|^2+\max(-b,0)\int m|\widehat w|^2
\le C\int m|\widehat w|^2 .
\tag{9}
$$
In particular $b$ stays bounded, and by subselection tends to $b_0\le a$. We have $\|f\|_{H^2}\le C$, $\|w-f\|_2\le\beta$ and $\|f'\|_2\ge c>0$ since the part of $\int m|\widehat w|^2$ above the frequency cutoff is at most $\beta$.

Let $h=c(0)$ denote the center of the well. The coordinate map is 2-Lipschitz, so $V(x)\ge(x-h)^2/8$. For $|x|>2R$ we have $B+W=2R^2$. Thus (9) makes $f'$ tight about $h$, since the squared mass outside distance $L$ is $O(L^{-2}+R^{-2})$. In coordinates translated by $h$ we may pass to a weak $H^2$ limit of $f$, with strong local $C^1$ convergence and strong global $L^2$ convergence of its derivative. Denote this limit temporarily by $g$. Its derivative is nonzero. In the same coordinates $w$ converges to $g$ in local $L^2$ and, on a subsequence, almost everywhere.

We need the elementary identity
$$
\int W^2=\int X^2 c(X)^2\,dX.
\tag{10}
$$
Indeed substituting $x=X+c(X)$ gives $(Xc+c^2/2)^2(1+c')$, whose even part is $X^2c^2+(Xc^4/4)'$. In particular $|h|^5\le C N^2$ by the Lipschitz bound on $c$. If $N\to\infty$ along a subsequence, then $U(x+h)/N\to0$ locally uniformly, so $V(x+h)/N\to g(x)\ge0$ almost everywhere. Since $(B+W)/N$ agrees with $V/N$ in each fixed translated interval eventually, (9) and Fatou imply $g|g'|^2=0$ almost everywhere. A nonnegative $C^1$ function has zero derivative at its zeros, a contradiction. Hence $N$ is bounded, and so is $h$.

Pass to $N\to\lambda\ge0$ and a convergent subsequence of centers. Return to the original coordinates and denote the limit there by $f_0$. In particular $f'\to f_0'$ strongly in $L^2$, $w\rightharpoonup f_0$ weakly in $L^2$, $w\to f_0$ almost everywhere, and $f_0'\ne0$. Set $V_0=U+\lambda f_0$, the limiting potential. Here the subscript denotes a limit, not the unsheared oscillator. On bounded frequency intervals we have uniformly
$$
M_{\beta,z}(k)\longrightarrow
\frac{-\dot S(z_*)}{z_*}\left(\frac{k^4}{20}-b_0 k^2\right)
$$
by Taylor expansion in the integral, using $\int_0^1u^2(1-u)^2\,du=1/30$. Add $C m$ to make the multipliers nonnegative by (8), use weak lower semicontinuity first on bounded intervals and exhaust the line. Subtracting the added term is legitimate since $\int m|\widehat w|^2\to\|f_0'\|_2^2$. Apply Fatou to the weighted term of (2) and weak lower semicontinuity to the squared norm. Dividing by the positive limiting coefficient yields
$$
\int\left(f_0^2+V_0 |f_0'|^2+|f_0''|^2/20\right)\le b_0\int |f_0'|^2 .
\tag{11}
$$

## 4. The sharp bound survives the limit

For $\lambda=0$ use $v(k)=k\widehat f_0(k)$. The left side of (11) minus $a_*\int|f_0'|^2$ is exactly
$$
\frac12\int\left|v'+(k/\sqrt{10}-2/k)v\right|^2\ge0.
$$
Indeed $v'\in L^2$ by the weight $U$, while $v/k$ and $kv$ are square integrable. Integrate by parts separately on the two half-lines. The boundary terms vanish because $(k/\sqrt{10}-2/k)|v|^2$ has integrable derivative and vanishing limiting values, the latter forced by square integrability with the stated weights. This contradicts $b_0<a_*$.

Suppose $\lambda>0$. Write $W_0=\lambda f_0$. The $c$ converge after subselection locally uniformly to an even 1-Lipschitz function $c_0$ by the bound on centers. Equation (10) and Fatou give $\int X^2 c_0^2<\infty$, so $c_0\to0$ at infinity by the Lipschitz bound. The limiting potential $V_0$ is $C^1$, and
$$
V_0(X+c_0(X))=X^2/2.
\tag{12}
$$
For detail, for each $r>0$ the sublevel interval endpoints of the sequence converge to $c_0(r)\pm r$. At almost every point in the limiting open interval the limiting potential is $\le r^2/2$, and outside its closure it is $\ge r^2/2$, by almost everywhere convergence. Continuity forces equality at the endpoints. Let $r\downarrow0$ for the center.

The map $X\mapsto X+c_0(X)$ is strictly increasing by (12) and monotonicity, and onto by decay. Off $X=0$, $|V_0'(X+c_0(X))|\ge |X|/2$ by (12) and the 2-Lipschitz bound. The inverse function theorem thus gives a positive continuous derivative $q=1+u$, $u=c_0'$, off zero, with $q\le2$ and $|u|<1$ by pairing opposite arguments. The formula $q=X/V_0'(X+c_0)$ gives local $H^1$ regularity of $q$ there because $V_0'$ is locally $H^1$ and the coordinate change is locally bi-Lipschitz. Thus the following computations on annuli are justified by the one-dimensional chain rule.

Put $Y=u/\sqrt{1-u^2}$, and let $\operatorname{av}$ denote the average at $\pm X$. On symmetric annuli the even parts after substitution into the integrals of $W_0^2$, $W_0'^2$ and $V_0 W_0'^2$ are respectively
$$
X^2 c_0^2+(Xc_0^4/4)',\quad
X^2Y^2+(Xc_0^2)',\quad
X^4Y^2/2-X^2c_0^2+(X^3c_0^2/2)' .
$$
For example $W_0'(X+c_0)=-Xu/q-c_0$. At infinity take endpoints $T\to\infty$ along which $T^3c_0(T)^2\to0$ by weighted integrability. The boundary terms at zero vanish by boundedness. Hence
$$
\int W_0'^2=\int X^2Y^2,\qquad
\int (W_0^2+V_0 W_0'^2)=\tfrac12\int X^4Y^2.
\tag{13}
$$


It remains to control $W_0''$ near a possibly singular inverse at zero. On $\epsilon<|X|<T$ the integral in physical coordinates of $V_0''^2-1$ equals
$$
\int_{\epsilon<|X|<T}\left[\tfrac13\big(\operatorname{av}(q^{-3})-1\big)
+X^2 u'^2\operatorname{av}(q^{-5})\right]dX
+\tfrac43\left[X\big(\operatorname{av}(q^{-3})-1\big)\right]_{\epsilon}^{T}.
\tag{14}
$$
This follows from $V_0''=(q-Xu')/q^3$ by integrating the mixed term $(2/3)X(q^{-3})'$ by parts. Replacing the integrand $V_0''^2-1$ in physical coordinates by $W_0''^2$ changes the integral by boundary differences of $-2W_0'$, tending to zero since $W_0'\in H^1(\mathbb R)$ and the inner endpoints coalesce.

The outer boundary in (14) is nonnegative by convexity. At the inner endpoints take $x=X+c_0(X)$, $p=|V_0'(x)|$, and let $J$ join $x$ to $c_0(0)$. Set $K^2=\int_J |V_0''|^2$. Since the derivative is zero at the minimum, $|J|\ge p^2/K^2$ by Cauchy–Schwarz. On the segment of length $p^2/(4K^2)$ from $x$ toward the minimum its modulus stays at least $p/2$ with unchanged sign. Thus $V_0(x)\ge p^3/(8K^2)$ and $|X|q^{-3}=p^3/X^2\le4K^2\to0$. This proves the required disappearance of the inner boundary, without assuming a slope margin for the limiting shear.

As in [1, Section 10], $\operatorname{av}(q^{-3})\ge1+6Y^2$ and $\operatorname{av}(q^{-5})\ge(1-u^2)^{-3}$ by pairing $1\pm u$. Consequently
$$
\int W_0''^2\ge\int (2Y^2+X^2 Y'^2).
$$
Combining with (13), the left side of (11) minus $a_*\int |f_0'|^2$, multiplied by $\lambda^2$, is at least
$$
\frac1{20}\int \left|XY'+(\sqrt{10}\, X^2-1)Y\right|^2 \ge0.
$$
Expand and integrate by parts on each half-line. The boundary expression $(\sqrt{10}X^3-X)Y^2$ vanishes there since its derivative and its quotient by $X$ are absolutely integrable by the established bounds. Again $b_0<a_*$ is impossible, proving the uniform lower bound.

## 5. Matching upper bound and scope

For each fixed $a>a_*$ choose a smooth compactly supported shear with fixed-profile quotient below $a$. This follows by smoothly cutting off a small multiple of $\exp(-\sqrt{5/2}\,X^2)$ in the fixed-shear formula of [1, Section 10]. Indeed the integrals converge under this cutoff for a fixed small multiple, by Schwartz decay and a strict slope margin, and their quotient tends to $a_*$ as the multiple tends to zero. For that fixed compact profile, $R(\beta)$ eventually contains its support. Formula (2) or [1, Section 8] gives strict improvement at $z_*e^{a\beta}$ for small $\beta$. To check directly with (2), $M_{\beta,z}$ is then bounded by $C(k^2+k^4)$ by the simple zero and the integral formula, and $F'\to W'$ with $L^2$ error decaying faster than any power of $\beta$. The quotient in (11) for $f_0=W$ and $V_0=V$ equals the fixed-profile quotient by (13) and $\int W''^2=\int(V''^2-1)$. This proves the claimed asymptotic by squeezing the infimum.

The argument excludes arbitrarily fine structure inside the window. In the unrestricted problem a potential difference could have substantial contributions at larger radii, or a very small tail could matter for the sign of a nearly zero difference. Approximating an individual Schwartz profile by compactly supported ones supplies no uniform support radius in this comparison.

## Appendix. Every fixed power below the thermal radius

**Extension of the window theorem for [PC-91010](https://github.com/OpenRSI-Foundation/physics-commons/issues/9025).** In the theorem in Section 1 one may replace $\beta R^4\to0$ by
$$
R\to\infty,\qquad R=O(\beta^{-1/2+\epsilon})
\quad\text{for any fixed }0<\epsilon<1/2.
$$
The threshold remains $z_*(1+\sqrt{5/8}\,\beta+o(\beta))$ on this class. The unrestricted question of Zhang and Cui [fixed note](https://github.com/DelicateNorman/fermi-shear-threshold/blob/33d5871d648ae6456a395843476d837d3cf39122/proof.pdf) remains open here. In particular this extension does not reach a fixed multiple of the thermal radius $\beta^{-1/2}$.

We use the notation of Sections 2–4 of the main text. Set
$$
J=\int (B+W)|F'|^2,\qquad \rho=\sqrt\beta R,\qquad R\ge1 .
$$
The key change to (2) is that the error is now $o(D+J)$, uniformly for $0<z\le4$. Keeping this weight makes it possible to combine contributions of both the oscillator potential and the perturbation **before** majorizing their effects. For $z\le z_*-\delta$ the estimate $J\le C R^2\int m|\widehat W|^2$ from Section 3 still excludes negativity, since $\beta R^2\to0$. Near $z_*$ the positive coefficient of $J$ absorbs the error to give (9), so $J=O(D)$ on a hypothetical sequence of improvements. The rest of Sections 3–5 then applies unchanged, including the compactness and the fixed compact upper witnesses. It suffices to prove this version of (2).

### A.1. A finite expansion using free bridges

Use the complex-time convention of the main text. For a list of numbers $P_i=P(x_i)$ define
$$
C_n(P)=\prod_i P_i-\frac1n\sum_i P_i^n,\qquad
T_n=\langle C_n(V)-C_n(U)\rangle^0_{t,n}.
$$
Here the free cyclic brackets include integration over one base position and all differences, and the uniform simplex average. Only the difference is integrated. At least one point lies in the support window whenever the integrand is nonzero.

Choose an integer $L\ge5$ with $2\epsilon(L-1)>2$. In the central contour range,
$$
E(t)=\sum_{n=2}^L\frac{(-1)^{n+1}t^{n-1}}{n!}\,T_n
+O(P_\xi\beta^L R^{2L-2}D).
\tag{15}
$$
Here and below $P_\xi$ is a polynomial bound in $1+|\xi|$ with constants allowed to depend on $L$. The error is $o(\beta^3)P_\xi D$ by the choice of $L$. It is important to retain the factor $D$ even when the perturbation is arbitrarily small.

To verify (15), first expand the bounded difference $W$ about the oscillator to degree $L$ as in (3). The order $L+1$ remainder has the displayed bound by the two Hilbert–Schmidt factors and $L-1$ factors bounded by $R^2$. The local exponential subtraction has the same bound. In each term of degree $j\ge2$ in $W$, expand the intervening oscillator kernels in the coupling to $U$ through total degree $L-j$. Here are details of this further expansion.

Write $K_b^{sU}$ for the heat kernel with potential $sU$, $0\le s\le1$ and $b=t u$, $0<u\le1$. Its ratio to the free kernel is given by the Mehler ratio of Section 2 with prefactor $(b\sqrt s/\sinh(b\sqrt s))^{1/2}$ and the two coefficients inside the exponent replaced by
$$
\sqrt s\,\tanh(b\sqrt s/2),\qquad
\sqrt s\,\big(\coth(b\sqrt s/2)-2/(b\sqrt s)\big).
$$
They extend analytically at zero coupling. The ratio is bounded uniformly for small $|b|$ in the right half-plane by the same real-part estimates as in Section 2. By the power series, the $l$th coupling derivatives of the exponent coefficients are $O_l(|b|^{2l-1})$ for $l\ge1$, and those of the prefactor are $O_l(|b|^{2l})$. Consequently the Taylor remainder for the product of ratios is bounded by
$$
C P_\xi\beta^{L-j+1}(1+R^2+d^2)^{L-j+1},
$$
where $d$ is the maximum displacement from the base point and all points are within $R+2d$ of zero when a product of $W_i$ occurs. Apply the free absolute bridge moment bounds and use $\int|\prod W(x+h_i)|\,dx\le R^{2j-4}\|W\|_2^2$ for fixed displacements. This gives the error in (15) after inclusion of $t^{j-1}$. The local subtraction at degree $j$ is expanded by the ordinary Taylor formula for $e^{-tU}$ with the same bound.

For $j=1$ the expression is $\int W L_t$, with the diagonal formula for $L_t$ in Section 2. Its coupling Taylor remainder after order $L-1$, differentiated once in the scalar argument $U$, is $O(P_\xi\beta^L(1+R^2)^{L-1})$ on $0\le U\le R^2$. Indeed the diagonal exponential has argument $-2\sqrt s\,\tanh(t\sqrt s/2)U$. Differentiating once in $U$ supplies a factor $O(|t|)$, and $l\ge1$ further coupling derivatives on that factor give $O_l(|t|^{2l-1})$. If none of the $L$ coupling derivatives hits this factor, the bound is $O(P_\xi\beta^{L+1}R^{2L})$, which is absorbed since $\beta R^2\le1$. If $l\ge1$ hit it, the time power is at least $L+l-1$ and at most $L-1$ powers of $U$ remain. Distributing the remaining derivatives as above gives the bound, also for $e^{-tsU}$. Apply (1) to integrate this remainder against $W$.

To identify the coefficients, the Taylor terms in a kernel of a given gap are precisely the free kernels with time-ordered insertions of $-U$ in that gap. For positive real time this follows by differentiating the Gaussian bridge expectation of $\exp(-s\int U)$ at zero, justified by finite polynomial moments. It extends to complex time by analyticity of the finite Gaussian integrals and the Mehler coefficients. Joining the gaps produces the cyclic products with $j$ positions carrying $W$ and $n-j$ carrying $U$, summed over all choices. In detail, the prefactor for a cyclic product with $j$ marked $W$ positions before normalization of its gap simplex is $1/j$ apart from sign and time power. The ordered insertions subdivide these gaps with unit Jacobian, giving all words starting at a marked $W$. Cyclic invariance changes $1/j$ times this sum to $1/n$ times the sum of all words with $j$ marks. The new simplex volume is $1/(n-1)!$. The local terms give the corresponding binomial expansion of $V^n-U^n$, so summing $j$ gives (15). No trace involving only an unconfined free kernel is required.

The large-imaginary-time tails of $E$ are controlled by the initial expansion about $U$ exactly as in Section 2, with polynomial bounds in $\beta^{-1}$ and $|\xi|$ times $D$. The explicit leading terms below also have such bounds. We can thus use (15) on the central range and integrate the final leading terms on the full contour.


### A.2. Weighted differences and the first two terms

For fixed displacements $h_i$ put $x_i=x+h_i$, $d=\max_{i,j}|h_i-h_j|$ and write $\Delta_{ij}P=P_i-P_j$. The estimates in Section 2 give
$$
\|\Delta_{ij}W\|_2\le C(\beta+d)\sqrt D,\qquad
\|\Delta_{ij}W-(h_i-h_j)F'(x_l)\|_2\le C(\beta+d^2)\sqrt D
$$
for any of the $n$ sites $l$. On the support of a nonzero difference one has $0\le V_l-(B+W)(x_l)\le C d^2$. Thus, by Cauchy–Schwarz with weight $B+W$,
$$
\left|\int V_l(\Delta_{ij}W)^2\,dx-(h_i-h_j)^2 J\right|
\le C\left[d^2(\beta+d)^2 D+
d R(\beta+d^2)\sqrt{JD}+R^2(\beta+d^2)^2 D\right].
\tag{16}
$$
The integral of this error against the absolute displacement measure of the free bridge and simplex is at most $C P_\xi\beta(\beta+\rho+\rho^2)(D+J)$. Here a displacement moment of order $p$ costs $C P_\xi\beta^{p/2}$, since the number of sites is fixed. The same bound up to constants holds with an extra factor $(1+d)^q$ for any fixed nonnegative integer $q$. In particular the integral of the nonnegative weighted squared difference against that absolute measure is $O(P_\xi\beta(D+J))$.

The term linear in $W$ in $T_n$ is a constant multiple of the integral of $W(x)$ against
$$
\mathbb E\left[\prod_{j\ne1}U(x+h_j)\right]-U(x)^{n-1},
\qquad h_1=0,
$$
where $\mathbb E$ denotes the free displacement and simplex average. This difference is a polynomial in $U(x)$ with terms $c_{nl}t^l U(x)^{n-1-l}$ for $1\le l\le n-1$ by Gaussian moments. Its integral against $W$ vanishes for $n=2$. For $n\ge4$ the absolute value of the linear contribution is $O(P_\xi\beta R^{2n-6}D)$ by (1). For $n=3$ the polynomial is $tU/3$ plus a constant independent of $x$. Indeed the other two positions are sampled at the ordered values of two independent uniform times of a bridge of length one with covariance $t(\min(r,s)-rs)$. Their variances sum to $t/3$ on average and their covariance averages to $t/12$. Thus the total linear part of $T_3$, including three choices of the marked site, is $t\int U W=-t\|W\|_2^2/2$.

It follows that $-tT_2/2$ equals the free Fourier term in (6). For $T_3$ write $\bar W=\sum_i W_i/3$. After removal of the linear part the cubic polarization in Section 2 leaves
$$
-\tfrac16\sum_l V_l\sum_{i<j}(\Delta_{ij}W)^2
-\bar W\sum_{i<j}\Delta_{ij}U\,\Delta_{ij}W .
$$
The first term integrates to $-tJ/4+o(\beta)P_\xi(D+J)$ by (16) and the mean second moment $t/6$ for each of the three pairs. For the second replace $\bar W\Delta_{ij}W$ by $\Delta_{ij}(W^2)/2$. Its error is bounded by $C\sum_{p<q}(\Delta_{pq}W)^2$, multiplied in the full expression by $C(R+d)d$. Thus its integrated error is $O(P_\xi\beta(\rho+\beta)D)$. For each fixed displacement,
$$
\int\Delta_{ij}U\,\Delta_{ij}(W^2)\,dx=-(h_i-h_j)^2\int W^2
$$
by translating the two terms against $W^2$ and using the exact second difference of $U$. Consequently the second term contributes $t\|W\|_2^2/4$ up to this error. Including the linear part gives
$$
\frac{t^2}{6}T_3=-\frac{t^3}{24}(J+\|W\|_2^2)+o(\beta^3)P_\xi(D+J).
\tag{17}
$$


### A.3. Higher orders

We prove for $4\le n\le L$ that
$$
|T_n|\le C P_\xi\beta R^{2n-6}(D+J).
\tag{18}
$$
Then $|t|^{n-1}|T_n|$ is bounded by $C P_\xi\beta^3(\beta R^2)^{n-3}(D+J)$, sufficient since $\rho\to0$. It remains to treat the polynomial after deleting the constant and linear terms in $W$ as above.

Let $A=\bar U$, $w=\bar W$ denote the site averages, and $\delta P_i=P_i-\bar P$. Use $H=(R+d)^2$ and $L_1=(R+d)d$. Whenever some $W_i\ne0$, all the site values of $U,V,|W|$ are $O(H)$ and $|\delta U_i|\le C L_1$. The polynomial $C_n(P)$ is a sum, for $2\le r\le n$, of $\bar P^{n-r}$ times homogeneous polynomials of degree $r$ in the $\delta P_i$. The constant part cancels by construction and the first-order part vanishes by $\sum\delta P_i=0$. The part with $r=2$ is a constant times $\bar P^{n-2}\sum(\delta P_i)^2$ by permutation symmetry.

Substitute $\bar V=A+w$ and $\delta V_i=\delta U_i+\delta W_i$. Group terms according to the numbers $a,b$ of factors $\delta U,\delta W$ so that $a+b=r$. Terms with at least two factors $\delta W$ automatically have degree at least two in $W$, so keep $\bar V^{n-r}$ intact in those terms.

* If $b\ge2$, each term is bounded by
$$
C H^{n-3}\left(\sum_l V_l+L_1\right)\sum_{i<j}(\Delta_{ij}W)^2 .
$$
Indeed after the two factors $\delta W$, at least one more factor is available. It is bounded by $C(\sum_l V_l+L_1)$ since $V_l\ge0$ and $\delta W=\delta V-\delta U$. Each remaining factor costs at most $C H$. Now $H^{n-3}\le R^{2n-6}(1+d)^{2n-6}$, so (16) controls the part with $V_l$. The part with $L_1$ uses $\int(\Delta_{ij}W)^2\le C(\beta+d)^2D$ and the Gaussian moments, costing at most $C P_\xi R^{2n-6}\beta(\rho+\beta)D$. This gives (18) for these terms.
* If $a\ge2$ and $b\le1$, expand $(A+w)^{n-r}$, keeping only total degree at least two in $W$. Two factors of $\delta U$ and two factors from $W$ can thus be isolated, giving the bound $C H^{n-4}L_1^2\sum_i W_i^2$. Since $L_1^2=H d^2$, this too gives (18).
* The remaining case is $a=b=1$. By the $r=2$ form it consists of constant multiples of
$$
A^m w^p\sum_i \delta U_i\delta W_i,\qquad
p\ge1,\quad m=n-2-p\ge0.
$$
Taylor expansion at $w$ gives
$$
w^p\delta W_i=\frac{\delta(W^{p+1})_i}{p+1}
+O\left(H^{p-1}\sum_{j<l}(\Delta_{jl}W)^2\right).
$$
The error after multiplication is bounded by $C H^{n-3}L_1\sum_{j<l}(\Delta_{jl}W)^2$, already estimated in the first case. The mean in $\delta(W^{p+1})_i$ drops out by $\sum_i\delta U_i=0$. The main term therefore reduces to integrating $A^m\delta U_i W_i^{p+1}$.

For the latter integral put the base position $x$ at site $i$ and write $A=U(x)+x\mu+\nu$ with $\mu$ the average displacement from that site and $\nu$ half the mean squared displacement. Thus $\delta U_i=-x\mu-\nu$. The term $-x\mu U(x)^m$ in $A^m\delta U_i$ averages to zero at each fixed base point, since the factor $W_i^{p+1}=W(x)^{p+1}$ is unchanged by reflection of all the displacements, valid also for the complex Gaussian product. The remainder on $|x|\le R$ is bounded by $C d^2(R+d)^{2m}$, by $|\mu|\le d$, $|\nu|\le d^2/2$ and the binomial formula. Since $\int|W_i|^{p+1}\le R^{2p-2}D$, the cost is at most $C P_\xi\beta R^{2m+2p-2}D=C P_\xi\beta R^{2n-6}D$. This cancellation is needed to avoid losing one power of $R$ in the mixed term.

This concludes (18). Inserting (17), (18) and the exact quadratic Fourier term into (15), and integrating as in Section 2, proves (2) with the stated $o(D+J)$ error. This proves the extension.

### Verification scope

The argument uses finite expansions for each fixed $\epsilon$. It does not claim a bound on their constants uniform as $\epsilon\downarrow0$. The accompanying arithmetic checker for the earlier window theorem covers its stated scalar identities and coefficients. It does not verify the estimates in this extension. This addendum was drafted with OpenAI Codex on 26 December 2026 UTC.

## References

1. X. Zhang and Z. Cui, [When does an ideal Fermi gas prefer a sheared trap?](https://github.com/DelicateNorman/fermi-shear-threshold/blob/33d5871d648ae6456a395843476d837d3cf39122/proof.pdf), fixed proposal note, 26 December 2026, [source](https://github.com/DelicateNorman/fermi-shear-threshold/blob/33d5871d648ae6456a395843476d837d3cf39122/proof.tex). The threshold conjecture, local result, fixed-profile result, scalar zero and branch comparison are theirs.
2. H. Smith, [On the trace of Schrödinger heat kernels and regularity of potentials](https://arxiv.org/abs/1809.05614), Theorem 1.1 and heat trace iteration. Background on the regularity information contained in a relative heat trace.
3. A. Pushnitski and I. Sorrell, [High energy asymptotics and trace formulae for the perturbed harmonic oscillator](https://arxiv.org/abs/math/0505131), equations (1.2)–(1.3). Background on relative heat expansions for smooth compact perturbations.

The accompanying check verifies algebra and scalar constants. The analytic estimates and limiting argument are the proof. OpenAI Codex assisted with the research, derivation, verification and writing.

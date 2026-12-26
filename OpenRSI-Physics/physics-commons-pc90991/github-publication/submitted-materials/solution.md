# A limit for the optimal gain of a high-order nulling array

**Yohtaro Soga** (Independent researcher)

## Result

For [Physics Commons PC-90991 (PC-090991)](https://github.com/OpenRSI-Foundation/physics-commons/issues/8909) the answer is **yes**. We obtain a variational formula for the limit. We do not evaluate its optimizer.

For a probability law $\nu$ on the closed unit disk, reject all complex pupil polynomials of total degree below $n$. With $e_\theta=(\cos\theta,\sin\theta)$ let

$$
 F_n=\sup_\nu\frac{1}{2\pi}\int_0^{2\pi}
 \min_{\deg p<n}\int |(2e_\theta\cdot X)^n-p(X)|^2\,d\nu(X)\,d\theta.
$$

This is the leading transmitted power coefficient, taken before increasing $n$. The uniform rim has value 2.

The starting point is the [research note of Xinglang Zhang and Zhiqing Cui](https://github.com/DelicateNorman/high-order-nulling/blob/7eb93db690cdccfc18567b6d0f8081e5b79f5346/proof.pdf). We use their radial reduction, their Jacobi identities and their lower bound $3/\pi$ for the liminf. Their upper bound was $2+O(n^{-1/2})$. The following three effects matter at the finer scale.

* The interior mass, tested away from the rim, must have a specific weak limit. Resolving the gain requires controlling both endpoints even on scales of order $n^{-2}$ in squared radius.
* The weak limit leaves an oscillation at twice the polynomial phase. The important modes for the response to that oscillation have angular frequency of order $\sqrt n$.
* Finite Fourier profiles realize a dense set of oscillations. For these profiles only a bounded number of the highest moments change. This makes the lower bound possible even though the number of competing lower degree polynomials grows with $n$.

Put $s=r^2=\cos^2 u$, $0<u<\pi/2$, $x=\tan u$, $d=1-s$ and $b=\sqrt d$. Let $h$ be any measurable complex function on this interval with $|h|\le1$. For $y\ge0$ put

$$
 B_j(y)=\frac2\pi\int_0^{\pi/2}\Re\{i h(u)e^{-iy^2 x-2iju}\}\,du,\quad j\ge0,
 \qquad
 L(h)=\frac4{\sqrt\pi}\int_0^{\pi/2}x^{-1/2}\Re(e^{i\pi/4}h(u))\,du.
$$

Let $v=(B_j)_{j\ge1}$, $K=(B_{j+k})_{j,k\ge1}$ and use the quadratic form convention

$$
 P(h,y)=\sup_a\{2a^Tv-a^T(I+K)a\},
 \tag{1}
$$

where $a$ ranges over finite real sequences. This is measurable by rational approximation. The Hankel matrix has norm at most $\|h\|_\infty$ by integrating the product of the two Fourier sums and using Cauchy-Schwarz on the full circle, extending $i h$ by conjugate reflection in $2u$. The same estimate applies if index zero is included. In particular $0\le P\le1+B_0$.

**Theorem.** In the normalization of the question,

$$
 \lim_{n\to\infty}n(F_n-2)
 =\sup_{c>0,\ |h|\le1}
 \left\{c L(h)-4c\int_0^\infty P(h,y)\,dy-\frac{\pi^2}3c^2\right\}.
 \tag{2}
$$

A divergent integral means value $-\infty$. The right side is finite since $|L|\le 2\sqrt{2\pi}$, so in particular the limit lies in $[3/\pi,6/\pi]$.

**Corollary (explicit improvement).** The lower endpoint can be raised to
$$
 \frac3\pi\left(1+\frac1{4+2\sqrt2}\right)^2 .
$$
To see this, use $z=e^{2iu}$, $q=z^{-1}$ and $0<a<1$. Choose $h$ of modulus one by
$$
 i h=\frac{1+az}{1+a/z}=\frac aq+\frac{1-a^2}{1+aq}.
$$
In the conjugate reflection convention, $B_j$ picks out the coefficient of $q^{-j}$ in $i h$ times the boundary values of $\exp(-y^2(1-q)/(1+q))$. This last factor is bounded analytic in the unit disk with value $e^{-y^2}$ at zero. Thus $K=0$, $v=(ae^{-y^2},0,\ldots)$ and $4\int_0^\infty P(h,y)\,dy=\sqrt{2\pi}\,a^2$.

For $L(h)/(2\sqrt\pi)$ take the constant coefficient of $i h$ times $W(q)=\sqrt{(1+q)/(1-q)}$ with $W(0)=1$. Indeed on $0<u<\pi/2$, $W(e^{-2iu})=e^{-i\pi/4}x^{-1/2}$, and the opposite half-circle is obtained by conjugation. Radial passage to the boundary is justified by an integrable bound proportional to $|1-q|^{-1/2}$ on the circle. Since $W(q)=1+q+\cdots$, this gives $L(h)=2\sqrt\pi(1+a-a^2)$. Substitute $a=1/(2+\sqrt2)$ and $c=3\pi^{-3/2}(1+1/(4+2\sqrt2))$ in (2). The choice $a=0$ also recovers the earlier lower bound.

## 1. Residuals and elementary estimates

Use a rotationally averaged array with squared radius law $\mu$. This suffices since rotation averaging cannot decrease an infimum of linear functions of the design. Write $\langle\cdot\rangle$ for the angular mean in $\theta$ at a given radius, and $\|\cdot\|$ for the norm after also integrating against $\mu$. Use

$$
 U=\arccos(r\cos\theta),\qquad Q_N=2\cos(NU).
$$

This is a Chebyshev polynomial with the required leading term for $N=n$. Subtracting its projection onto total degrees below $n$ gives the optimal residual. Individual angular Fourier coefficients may be adjusted independently, as in Section 2 of the note. For $j\ge1$ define

$$
 A_j=\langle\cos(2jU)\rangle
 =\tfrac12(P_j(2s-1)-P_{j-1}(2s-1)),
 \qquad \int_0^1 A_j\,\frac{ds}{d}=-1/j,
 \tag{3}
$$

where $P_j$ here denotes Legendre. Indeed summing the geometric series in $z^j$ gives $2\sum_{j\ge1}A_jz^j=(1-z)/\sqrt{(1-z)^2+4dz}-1$. Integration gives $2\log(1-z)$. Thus $\langle Q_n^2\rangle=2+2A_n$ and $\langle Q_nQ_{n-2j}\rangle=2(A_j+A_{n-j})$.

For convenience introduce the weight

$$
 W=\min\{1,\sqrt{b/(nr)},nb^2\}.
$$

At the center set $W=1$. We have $|A_n|\le C W$ with absolute constants denoted by $C$. For $nb\le1$ use (3) and expand $P_j-P_{j-1}$ at one, whose linear term in $d$ is $-2jd$ and whose higher terms in degree $k$ are bounded by $C^k j^{2k-1}d^k/(k!)^2$. Here the difference gives the factor $n$. Otherwise remove angular endpoint intervals of length comparable to $\sqrt{b/(nr)}$ and integrate by parts on each remaining quadrant. Indeed $U'=r\sin\theta/\sin U$ increases on the first quadrant and $1/U'\le C(1+b/(r\theta))$ there. For $nr\le2$ the trivial estimate suffices. On compact interior intervals ordinary stationary phase gives, uniformly,

$$
 A_n=\sqrt{x/(\pi n)}\cos(2nu+\pi/4)+o(n^{-1/2}).
 \tag{4}
$$

The two endpoints have opposite phases modulo $2\pi$, with curvature of magnitude $1/x$ for $U$.

## 2. Removing endpoint errors

We prove the following useful form of an endpoint estimate. There is a real polynomial $D=D_n$ of degree below $n$, vanishing on the rim, such that $R=Q_n+D$ satisfies

$$
 \langle R^2\rangle-2\le -\eta W+C d/\sqrt n,\qquad
 \langle |D|\rangle+\langle D^2\rangle\le C W
 \tag{5}
$$

for some $\eta>0$. On compact interior intervals $\langle D^2\rangle=O((1+\log n)/n)$. Moreover

$$
 \lim_{n\to\infty}\sqrt n(\langle R^2\rangle-2-2A_n)=f(s)
 \quad\text{locally uniformly},\qquad
 \int_0^1 f(s)\frac{ds}{d}=0 .
 \tag{6}
$$

The last cancellation is important. The penalty used to control either endpoint will have zero net first-order effect.

### Construction

Take a fixed smooth cutoff $\chi$ on $[0,\infty)$ equal to one near zero, zero near and beyond one, satisfying $\chi(t)+\chi(1-t)=1$ on $[0,1]$. Put $\epsilon=M/n$, $\rho=1-\epsilon$ with $M$ a sufficiently large fixed number and $n>2M$. Write $z=e^{-2iU}$, $g(w)=\sqrt{\epsilon/(1-\rho w)}$ with the positive branch at zero. For a power series $p$ write $[p]_a$ for the polynomial obtained by multiplying its $j$th coefficient by $a(j/n)$. Use

$$
 D=2d\Re\{e^{inU}(C_n(z)+E_n(z))\},\quad
 C_n=-[g(-z)-g(0)+g'(0)z]_\chi,\qquad
 E_n=\left[\frac{z^2g(z)}{(1-z)^2}\right]_{(1-t)\chi(t)} .
 \tag{7}
$$

All indices satisfy $2\le j\le n-2$ for large $n$, as required because of the extra $d$. The first term acts at the center and the second near the rim.

We give the approximation details for the cutoff. With $l=|1-z|$, the size of $E_n$ is bounded by

$$
 C(l+1/n)^{-2}\sqrt{\epsilon/(\epsilon+l)} .
$$

For $nl\ge1$ it equals $z^2g(z)/(1-z)^2$ up to this bound times $C/(nl)$. For $C_n$ the corresponding bound is $C\sqrt{\epsilon/(\epsilon+|1+z|)}$, and the error from its uncut series is at most that bound times $C/[n(\epsilon+|1+z|)]$. To see these facts, take the original series on the circle of radius $e^{-1/n}$, then convolve its boundary function with the Fourier kernel of the multiplier $a(j/n)e^{j/n}$, smoothly extended with compact support to negative arguments. By repeated finite differences this kernel is bounded by $C_k n(1+n|\theta|)^{-k}$ and has mean one. On distances less than half the regularized distance to the singularity use the derivative bound given by the stated size divided by that distance, directly by differentiation. On the remainder the ratio of the size bounds is at most $C(1+n|\theta|)^3$. This proves the claims including the radial change, with constants independent of $M\ge1$.

These bounds imply the second estimate of (5). For clarity, the center term is bounded pointwise by $C d\min(1,\sqrt{\epsilon/|r\cos\theta|})$, and the rim term by

$$
 C\frac{b^2}{(b+|\sin\theta|+1/n)^2}
 \sqrt{\frac\epsilon{\epsilon+b+|\sin\theta|}} .
$$

Both are bounded, and integration gives the stated mean estimate, allowing constants depending on $M$. On compact interior intervals there can be a spike at $\cos\theta=0$. The estimate used below is $\langle D^2\rangle=O_M((1+\log n)/n)$, obtained by squaring these bounds.

For (6), on the interior divide the uncut series by $1/\sqrt n$ and pass to the limit using the integrable endpoint majorant $C|\cos\theta|^{-1/2}$. In $2\langle Q_nD\rangle$ the term with phase $2nU$ tends to zero by nonstationary phase after removing small intervals around the angular endpoints and the spike. Thus $f$ is $4d$ times the angular mean of the real part of the limiting series. The integral of $f/d$ is zero. Indeed each of its terms is proportional to $A_j$ with $j\ge2$, orthogonal to constants for $ds$ by (3). To justify this argument take Abel limits first. The two absolute majorants for the series after division by $d$ in $f$ are $C|r\cos\theta|^{-1/2}$ and $C|\sin U|^{-5/2}$. The latter is integrable for $ds\,d\theta$ because near the corner the measure is comparable to $b\,db\,d\theta$. This proves (6).

### Sign at the center

We verify a negative bound by a fixed multiple of $W$ along endpoint sequences. It suffices to treat $M\to\infty$, $n/M\to\infty$, with $r\to0$ or $b\to0$. Indeed if no sufficiently large fixed $M$ worked with that endpoint bound in some fixed neighborhoods for all sufficiently large $n$, a diagonal sequence would contradict these tests.

For $r\to0$ put $Y=nr$. The main residual is $2\Re\{e^{inU}(1-g(-z))\}$. Replacing $d$ by one in the center correction costs at most $C r^2\min(1,\sqrt{M/Y})$ in the angular mean, by the pointwise bound above. In total the omitted terms in the mean square cost
$o(\min(1,\sqrt{M/Y}))$ by the bounds above, since the discarded low coefficients and the rim filter are $O(\sqrt\epsilon)$ and the cutoff error has an extra $O(1/M)$. If $Y$ stays bounded the main residual tends uniformly to zero. Otherwise the oscillatory part of its square is $O(1/\sqrt Y)$ by the same integration by parts as for (3). The amplitude has bounded variation uniformly since the derivative of $g(e^{it})$ is bounded by $C\sqrt\epsilon(\epsilon+|t|)^{-3/2}$ on $[-\pi,\pi]$. The nonoscillatory part is at most $2-c_0\min(1,\sqrt{M/Y})$ for an absolute $c_0>0$, because $|g|\le1$, $\Re g\ge|g|/\sqrt2$ and $|g(-z)|\ge c_0\min(1,\sqrt{M/Y})$. This proves the desired bound.

### Sign at the rim

Write $Y=nb$. The center term is negligible here since its mean absolute value is $O(b^2\sqrt\epsilon)$. First suppose $Y\to\infty$. The main residual becomes

$$
 2\Re\{e^{inU}(1-\lambda z g(z))\},\qquad
 \lambda=\frac{b^2}{4\sin^2 U},
$$

with a change in the averaged square of $O(bG/Y+b^2\sqrt\epsilon)=o(bG)$ including the omitted center term with $G=\min(1,\sqrt{M/Y})$, by the cutoff estimate. The nonoscillatory change is bounded above by $-c_0 bG$. Indeed $0\le\lambda\le1/2$ and $\Re(zg(z))\ge |g(z)|/2$ when $\sin U$ is sufficiently small. The region $\theta\le b$ alone gives the claimed size, and the remaining region where $\sin U$ is bounded below costs $O(b^2\sqrt\epsilon)$. The oscillatory part is $O(b/\sqrt Y)$ by integration by parts as above, using bounded variation of $\lambda z g(z)$. Since $G\sqrt Y\to\infty$ this suffices.

Suppose now $Y\to y\in(0,\infty)$. For $\theta=v/n$ put $t=\sqrt{y^2+v^2}$. The rim correction tends to

$$
 2 y^2\int_0^1 a(1-a)\chi(a)\cos((1-2a)t)\,da
 =\frac{y^2}2\frac{\sin t-t\cos t}{t^3}.
$$

Indeed the coefficients of $g$ are nonnegative, of total mass one and first moment $O(n/M)$. Thus in convolution with the coefficients $(j-1)_+$ the difference from $(j-1)_+$ is $O(n/M)$. This proves the Riemann sum limit. The absolute bounds above allow dominated convergence in $v$ at both angular endpoints. By (3), $A_j/b\to-J_1(2ay)$ for $j/n\to a$ uniformly in $a\in[0,1]$, directly by the Legendre series at one. Thus the baseline plus cross term, after subtracting 2 and dividing by $b$, tends to

$$
 -2J_1(2y)-4y^2\int_0^1 a(1-a)J_1(2ay)\,da
 =-\int_0^{2y}J_0(t)\,dt
$$

by integration by parts. The square term divided by $b$ tends to

$$
 S(y)=\frac1{2\pi y}\int_0^\infty
 \frac{y^4}{t^4}(\sin t/t-\cos t)^2\,dv
 \le \tfrac18(1+y^{-2}).
$$

Here Cauchy-Schwarz bounds the trigonometric square by $1+t^{-2}$. For $y\le1$, use also $|\sin t/t-\cos t|\le t/2$ by the integral of $\cos(at)-\cos t$ in $a$, giving $S(y)\le y^2/16$.

For completeness $\int_0^{2y}J_0>S(y)$ strictly. Up to one use $J_0(t)\ge1-t^2/4$. For $y\ge1$ use $\int_0^X J_0\ge1-\sqrt{2/(\pi X)}$, which gives at least $1-1/\sqrt\pi>1/4$ for $X=2y$. To verify it, deform the segment in $\pi J_0(t)=\int_{-1}^1e^{itw}(1-w^2)^{-1/2}dw$ onto the two upward vertical rays from $\pm1$. Integrating from $X$ to infinity gives absolute bound $(2/\pi)\int_0^\infty e^{-Xv}(2v)^{-1/2}dv$ since $|w|\ge1$ on the rays. The total integral is one by the Laplace transform $(1+p^2)^{-1/2}$ at $p\downarrow0$, obtained from the same real angular integral.

Finally for $Y\to0$, $A_n=-nb^2(1+O(Y^2))$. The cross term with the rim filter is $O(nb^2 Y^2)$ by (3) and the coefficient bound $O(j)$, and the square has the same bound by integrating the squared pointwise estimate. These strict bounds, continuous on compact $y$ intervals with a positive gap relative to $\min(y,y^{-1/2})$ at both ends by the displayed inequalities, finish (5).

## 3. Compactness of maximizing laws

Use an optimal radial law $\mu=\mu_n$, which exists by compactness and upper semicontinuity. Let $H=\int W\,d\mu$ and $T=\int d\,d\mu$. By (5) and $F_n\ge2$,

$$
 H+\|\Pi R\|^2\le C T/\sqrt n,
$$

where $\Pi$ projects onto the allowed lower degrees. But
$\langle R Q_{n-2}\rangle=-2d+O(W)$ by (3), (5). Consequently $T^2\le C(T/\sqrt n+H^2)$ and

$$
 T=O(n^{-1/2}),\qquad H=O(n^{-1}),\qquad
 \|\Pi R\|^2=O(n^{-1}).
 \tag{8}
$$

In particular the scaled gain is bounded. Pass to a subsequence realizing its limsup, taking further subsequences as necessary. The measures $\sqrt n\,d\,d\mu$ are bounded, and have no limiting atom at either endpoint since $d/(\sqrt n W)$ tends to zero there along any sequence tending to either endpoint as $n\to\infty$. Denote the weak limit by $\sigma$. Test with $dQ_{n-2j}$ for fixed $j\ge2$. This has squared norm $O(T)$, so (3), (5), (8) imply $\int A_j\,d\sigma=0$. The Legendre moments of positive degree are thus all equal, and tend to zero by bounded convergence using $P_j(t)\to0$ on $(-1,1)$. Polynomial density gives

$$
 \sqrt n\,d\,d\mu\rightharpoonup c\,ds,\qquad
 \sqrt n\,e^{2inu}d\,d\mu\rightharpoonup c\,h(u)\,ds,\quad |h|\le1,
 \tag{9}
$$

for a further subsequence by domination. Here $c>0$ by (5) and the known positive liminf. Using (4), (6) on compact interior intervals and discarding the endpoint neighborhoods by the sign in (5) gives

$$
 \limsup n(\|R\|^2-2)\le c L(h).
 \tag{10}
$$

It is enough to use arbitrarily small fixed neighborhoods where the sign was proved, then let their sizes decrease to zero. For each fixed $j\ge1$,
$\sqrt n(R,Q_{n-2j})\to-2c/j$ by (3), (5), (8), (9). The Gram matrix of finitely many such tests tends to twice the identity since the laws concentrate at the rim and (3) applies to their products. These tests therefore subtract $2c^2\sum j^{-2}$ from the scaled objective in the limit.

## 4. Angular frequencies of size $\sqrt n$

Write $q_{j,m}(s)$ for the coefficient of $e^{im\theta}$ in $Q_{n-2j}$, keeping the dependence on $n$ implicit. It is real, symmetric under $m\mapsto-m$, and only $m\equiv n\bmod 2$ occur. For fixed $j$ and $|m|\le A\sqrt n$, stationary phase on compact interior intervals gives, with $y=|m|/\sqrt n$,

$$
 q_{j,m}=2\sqrt{\frac{2x}{\pi n}}
 \cos\left(nu-2ju+\frac\pi4-\frac{y^2 x}2\right)+o(n^{-1/2}).
 \tag{11}
$$

Indeed for the phase $(n-2j)U-m\theta$ the critical point near zero shifts by $mx/(n-2j)+O_A(n^{-3/2})$ giving the displayed quadratic shift. The point near $\pi$ gives the conjugate by parity. The negative phase gives the same coefficient. All stationary points remain nondegenerate after dividing the phase by $n$ on these intervals.

For finitely many continuous real functions $a_j(y)$, $j\ge1$, supported in $[0,A]$, subtract from $R$ the polynomial with coefficients $\sum_j a_j(y)q_{j,m}$. Denote it by $V$. Impose for the moment

$$
 \sum_{j\ge1}(-1)^j a_j(y)=0 .
 \tag{12}
$$

Each adjustment has degree below $n$. On interior intervals, (11), (9) and Riemann summation give the following rule for products summed over the indicated $m$. For continuous compactly supported $p$ the limit of

$$
 n\int \sum_m p(y) q_{j,m}q_{k,m}\,d\mu
$$

on such an interval is

$$
 \frac{8c}\pi\int_0^\infty p(y)\int
 \left[\cos(2(j-k)u)+\Re\{i h(u)e^{-iy^2 x-2i(j+k)u}\}\right]du\,dy ,
 \tag{13}
$$

with the inner integral over the corresponding $u$ interval. In fact $ds/d$ in reversed orientation is $2\,du/x$, and counting both signs with spacing two contributes $\sqrt n\,dy$. Extending only the right-hand $u$ integral to the full interval gives $4c\int p(y)(\delta_{jk}+B_{j+k}(y))dy$.

On the left we pass to the endpoints only for combinations involving $V$. The following estimates justify this step. Both $\langle V^2\rangle$ and $|\langle Q_{n-2k} V\rangle|$ for fixed $k\ge0$ are $o(W)$ along sequences tending to either endpoint. So is $|\langle DV\rangle|$ by (5). On compact interior intervals the latter is $o(n^{-1/2})$ by (11) and the squared bound after (5).

* At the rim with $nb\ge1$, $|q_{j,m}|\le C_A\sqrt{b/n}$ by the angular proof of (3), removing intervals of length $C_A\sqrt{b/n}$ so that $(n-2j)U'$ dominates $2|m|$ outside. This gives $O_A(b/\sqrt n)=o(W)$ after summing the products. For $nb<1$ compare to the zero coefficient at $r=1$. Differentiation in $r$ gives $|q_{j,m}|\le C n b^2(1+\log n)$ since $|\sin(NU)/\sin U|\le\min(N,1/|\sin\theta|)$. This again suffices.
* At the center with $r\le C_A/\sqrt n$, (12) permits writing the combinations as sums of adjacent pairs $q_{j,m}+q_{j+1,m}$. Their full angular polynomials are $4r\cos\theta\cos((n-2j-1)U)$, so Parseval gives angular norm $O(r)$, enough since $r=o(W)$ there. For larger $r$ tending to zero, choose $C_A$ large enough that $|m|/(nr)$ is small. The individual bounds are $C_A/\sqrt{nr}$ and $C_A r/\sqrt{nr}$ for an adjacent pair. For example split each quadrant at $\pi/4$. In the piece nearest a stationary endpoint $|U''|=r(1-r^2)|\cos\theta|/\sin^3 U$ is comparable to $r$, and on the other piece the first derivative suffices. The product sum is $O_A(n^{-1/2})=o(W)$.

By (8) these estimates allow (13) for the full combinations, including replacement of $Q_n$ by $R$ in the cross term. They also imply that the fixed tests of Section 3, with coefficients of size $O(n^{-1/2})$, have negligible cross term with $V$ after scaling by $n$. Thus optimizing the two families subtracts the two penalties of (2). For detail, (12) does not change the supremum integrated over $y$. Cancel any alternating sum on $J$ extra indices with equal absolute coefficients, at norm cost bounded by the size of the sum divided by $\sqrt J$. Use $\|K\|\le1$ and $\|v\|\le1$. For fixed dimension and bounded interval the supremum of (1) integrates to the supremum over continuous compactly supported tests there, by taking maxima over finite lists of rational vectors, selecting a maximizing vector measurably and approximating in $L^2$. Increase the lists, interval and dimension by monotone convergence. Together with (10) this proves the upper bound in (2).

## 5. Constructing matching laws for finite profiles

We first take profiles for which

$$
 H_1(\phi)=h(\phi/2)\frac{\sin\phi}2,\qquad 0<\phi<\pi,
 \tag{14}
$$

is the restriction of a trigonometric polynomial with $H_1(-\phi)=\overline{H_1(\phi)}$. In this section we require the stronger property that the following oscillating density $w_n$ is positive and bounded away from zero uniformly for large $n$,

$$
 w_n(s)\,ds
 =\left(\frac{\sin\phi}2+
 2\Re\sum_{\ell=1}^p H_\ell(\phi)e^{-i\ell n\phi}\right)d\phi,\qquad
 s=(1+\cos\phi)/2 ,
 \tag{15}
$$

where orientation is reversed, all $H_\ell$ have the same polynomial and reflection property and $w_n$ is bounded above uniformly. We also take $\|h\|_\infty<1$. The next section proves density of such profiles. Their oscillatory part annihilates all polynomials in $s$ of degree below $n-J$ for some fixed $J$, by cosine orthogonality. Also $e^{in\phi}w_n(s)\,ds$ tends weakly to $h(u)\,ds$ by Fourier cancellation.

For fixed $c>0$, $\tau=c/\sqrt n$, prescribe moments through degree $n$ by

$$
 {\cal L}(p)=p(1)+\tau\int_0^1 (p(s)-p(1))\,w_n(s)\,\frac{ds}{d}.
 \tag{16}
$$

This is realized by a probability for all sufficiently large $n$. Take the $n$-point Gaussian rule for $w_n ds$, and put $\tau$ times each weight divided by $1-s_i$ at its node $s_i$, leaving the balance at one. The sum before multiplication by $\tau$ is $O(\log n)$. Use the identity
$\sum_i\lambda_i/(1-s_i)=\sup_{\deg v<n}\int(2v-d v^2) w_n ds$
by exact quadrature and interpolation. On $d\ge n^{-2}$ the integrand is at most $1/d$. For the remaining part use the variational quotient
$\sup (\int v w_n ds)^2/\int d v^2 w_n ds$.
In fact on $d\ge n^{-2}$ use Cauchy-Schwarz with weight $d$, and on the rest use $\|v\|_\infty\le Cn^2\|\sqrt d\,v\|_{L^2(ds)}$, from Markov's inequality on an interval of length comparable to $n^{-2}$ about a maximum. This proves the claim.

For the baseline $Q_n$ the scaled gain in (16) tends to $cL(h)$ by (3), (4) and dominated convergence for the error with majorant $C x^{1/2}ds/d$. We must compute the entire projection cost.

For one frequency take $m\ge0$ by symmetry and $k=(n-m)/2\ge1$. The allowed lower radial coefficients are $s^{m/2}$ times polynomials of degree below $k$. Use the basis

$$
 q_{j,m}\ (1\le j<k),\qquad
 R_m=s^{m/2}P_{k-1}^{(0,m)}(2s-1).
$$

In the notation of Sections 5–7 of the note,

$$
 q_{j,m}=s^{m/2}\frac{N}{k-j}(s-1)P_{k-j-1}^{(1,m)}(2s-1),
 \quad N=n-2j,\qquad
 D_j=\frac1{k-j}+\frac1{k-j+m}.
 \tag{17}
$$

This also holds for $j=0$. For instance expand $2T_N(t)$ in powers $(2t)^{N-2a}$ with coefficients $(-1)^a N\binom{N-a}a/(N-a)$, then take the angular coefficient $\binom{N-2a}{k-j-a}$. The resulting coefficients give (17) by the shifted Jacobi expansion. With $w_n=1$ the $q$ block including index zero is diagonal with entries $\tau D_j$, by Jacobi orthogonality. The cross terms with $R_m$ vanish except for $-\tau D_0$ at zero. The last diagonal is $1-\tau(H_{k-1}^{\rm harm}+H_{k+m-1}^{\rm harm})$ where $H^{\rm harm}$ denotes harmonic numbers. These identities follow immediately by cancelling $d$ in (16) and using the two integrals in Section 5 of the note.

With (15), perturbations of this matrix occur only for bounded indices $j$ (and the last row or column). Indeed the polynomial integrated against $w_n ds$ in a $q_j q_l$ entry has degree $n-j-l-1$ and in a $q_j R_m$ entry degree $n-j-2$. All $q$ blocks remain bounded below by a fixed multiple of their unperturbed diagonals as forms. The last diagonal is uniformly $1+o(1)$ by the same harmonic estimate with bounded weight, since $|R_m|\le1$. To verify the last inequality, $R_m$ is the coefficient of $X^{k-1}Y^{k-1+m}$ in
$(r X+\sqrt d\,Y)^{k-1}(-\sqrt d\,X+rY)^{k-1+m}$, by binomial expansion. It is a diagonal entry of an orthogonal transformation on a symmetric tensor power in the normalized monomial basis.

For fixed $j,l$ and $m/\sqrt n\to y$ the $q$ entries divided by $4\tau/n$ tend to $\delta_{jl}+B_{j+l}(y)$. On interior compact sets this follows from (11) and (15). For endpoint control first use unweighted $ds/d$ on $q_j^2$, where the exact total is $D_j\sim4/n$ and the interior asymptotic already exhausts it by (11) as the compact sets increase. Boundedness of $w_n$ and Cauchy-Schwarz then suffice. The convergence is uniform on compact $y$ intervals by the sequential criterion. In particular the limiting perturbation has finite index support, independent of $y$.

Here is a tail estimate to permit summing over all $m$. For fixed indices, the perturbation of any $q_j q_l$ or $q_j R_m$ entry is bounded by

$$
 C(\tau/n)\exp(-c_1m^2/n),
 \tag{18}
$$

for constants depending only on the finite profile and index bound. To see this, put $w=e^{iu}$ and $\zeta=w^{-2}$. On a small fixed circle $|\zeta|=\delta$ one has

$$
 |w^{-N}q_{j,m}|\le C N^{-1/2}e^{-c_1 m^2/N}.
$$

Indeed the normalized Chebyshev expression inside the angular coefficient is $\lambda_+^N+\lambda_-^N$ with roots of
$\lambda^2-(1+\zeta)\cos\theta\,\lambda+\zeta=0$.
Shift $\theta$ to $\theta-i\alpha$, $0\le\alpha\le\alpha_0$. The root moduli are bounded by $\exp(C\alpha^2-c_2\,\mathrm{dist}(\theta,\pi\mathbb Z)^2)$ uniformly for small $\delta,\alpha_0$. Away from the endpoints this follows by continuity from $\zeta=\alpha=0$. Near zero the large root is $1-(1+\zeta)(\theta-i\alpha)^2/(2(1-\zeta))+O(|\theta-i\alpha|^4)$ and near $\pi$ its negative has the same expansion. Integrating and taking $\alpha$ a sufficiently small multiple of $m/N$ proves the estimate. The same bound holds for $R_m$ with $N=n-2$, since it is the angular coefficient of $\sin((N+1)U)/\sin U$ by expansion. The normalized expression is then $\sum_{a=0}^N\lambda_+^a\lambda_-^{N-a}$, bounded by the same exponential up to constants near the endpoints by root separation, and with an absorbable factor $N+1$ elsewhere. For large $n$ all these $N$ are comparable to $n$. Cauchy's estimate now bounds any fixed number of top Laurent coefficients of the products divided by $d$, since $1/d=-4\zeta/(1-\zeta)^2$. Only those coefficients enter the oscillatory part of (15), proving (18).

First project $q_{0,m}$ onto the lower $q$ block. On bounded $y$ intervals the cost per frequency divided by $4\tau/n$ tends to (1), by convergence of the finite matrices and their uniform positive lower bound. Outside such intervals (18) and $D_j\ge4/n$ bound the cost by $C(\tau/n)e^{-c_1m^2/n}$. Summing over both signs shows that the scaled cost tends to $4c\int P(h,y)\,dy$. Next project onto $R_m$ orthogonalized against the lower $q$ block. Its squared norm remains uniformly $1+o(1)$ by (18), and its cross term with $q_{0,m}$ is $-\tau D_0+O((\tau/n)e^{-c_1m^2/n})$ by the same inverse bound. The errors have squared sum $o(n^{-1})$. The scaled cost of this step tends to $c^2\pi^2/3$ since the sum of $D_0^2$ over signed frequencies is $\sum_{k=1}^{n-1}(1/k+1/(n-k))^2$. Empty blocks require no projection. This proves the matching lower bound for (15).

## 6. Approximating the profile without losing projection cost

We justify passage from (15) to the entire supremum in (2). Skip infinite penalties. First replace $h$ by $\alpha h$ with $\alpha<1$ tending to one. Since $I+\alpha K\ge\alpha(I+K)$, (1) gives $P(\alpha h,y)\le\alpha P(h,y)$, so the objective loses arbitrarily little. For the rest of the argument keep the profiles bounded by a common $q<1$, with a little room for approximation.

In this range $P=v^T(I+K)^{-1}v$. It suffices to approximate $h$ almost everywhere with convergence of $v$ in $L^2(dy;\ell^2)$. Indeed $K$ converges strongly for each $y$ by dominated convergence for multiplication on the circle followed by Fourier projection. The inverses then converge strongly by the resolvent identity with norms at most $1/(1-q)$. First changing $v$ in the integral and then using dominated convergence on the fixed $v$ proves the assertion. The required integrability of $v$ follows from $P\ge\|v\|^2/2$.

To identify the norm, extend $g_0(\phi)=i h(\phi/2)$ by conjugate reflection to $-\pi<\phi<\pi$. Set

$$
 F(x)=\frac{g_0(2\arctan x)}{\sqrt\pi(1+ix)}.
$$

For the unitary Fourier transform with kernel $e^{-ix\xi}/\sqrt{2\pi}$, one has

$$
 \int_0^\infty\|v(y)\|^2dy
 =\int_0^\infty\sqrt{\xi}\,|\widehat F(\xi)|^2\,d\xi.
 \tag{19}
$$

Indeed the map $g_0\mapsto F$ is unitary from normalized circle measure. The modes $e^{ij\phi}$, $j\ge1$, become multiples of $(1+ix)^{j-1}/(1-ix)^j$, with Fourier support on the positive half-line by expansion in inverse powers of $1-ix$ and the elementary Laplace integral. The remaining modes have negative support by the same argument. Completeness gives the projection identity. Multiplication by $e^{-iy^2x}$ shifts the Fourier transform, so the projected squared norm is $\int_{y^2}^\infty|\widehat F|^2$ and (19) follows by Tonelli. This proof also applies to differences.

Approximate first by smooth functions of $x$ compactly supported away from zero. Here are details because the weight in (19) is one-sided. Multiplication by $\psi(x/R)$ for a real even smooth compactly supported cutoff equal to one near zero, $0\le\psi\le1$, converges strongly for the Fourier weight $1+\sqrt{\xi_+}$ as $R\to\infty$. Indeed translations by $a$ in frequency have norm bounded by $C(1+|a|)^{1/4}$ in that space, are strongly continuous by density of compactly supported continuous functions, and the convolution kernels are rescaled Schwartz functions of integral one. Convolve the resulting $F$ in $x$ with an even nonnegative smooth approximate identity supported in $[-\delta,\delta]$. Fourier multiplication gives convergence in the same norm, and the bound on $g_0$ increases by at most a factor $1+\delta$ since $|1+ix|/|1+i(x-t)|\le1+|t|$. Finally for a fixed smooth function remove a neighborhood of zero by multiplying by $1-\psi(x/\delta)$. The removed part has $L^2$ norm $O(\sqrt\delta)$ and derivative norm $O(1/\sqrt\delta)$, so its weighted norm tends to zero by interpolation. Reflection symmetry is preserved throughout. Ordinary $L^2$ convergence allows passage to a subsequence with almost everywhere convergence.

We now have smooth profiles compactly supported in $0<\phi<\pi$. Choose $p$ large enough that $a=h/(1-1/(p+1))$ has modulus bounded strictly below one. Use the positive trigonometric polynomial in a fast angle $\omega$

$$
 1+2\Re\sum_{\ell=1}^p (1-\ell/(p+1))a^\ell e^{-i\ell\omega}.
$$

This is the Fejér mean of the Poisson kernel with complex parameter $a$, hence uniformly bounded above and below by positive constants. Multiply the coefficients by $(\sin\phi)/2$ to get the desired $H_\ell$ on the positive half-circle and extend by conjugate reflection. Approximate $H_\ell/\sin^2\phi$ by its Fourier truncations, then multiply back by $\sin^2\phi$. Smoothness gives convergence with all derivatives, so positivity and boundedness relative to $(\sin\phi)/2$ persist. For $\ell=1$ the reflected function $g_0=2iH_1/\sin\phi$ also converges with all derivatives. Its transform $F$ therefore converges in ordinary $H^1(\mathbb R)$ by the displayed change of variables, sufficient for (19). This constructs (15) to the required accuracy. Taking the supremum proves (2).

## Scope and checks

The argument is for the leading scalar coefficient with all dark outputs retained, as in the question. The sequence of laws can depend on $n$. Finite realizability follows by the same moment and angular discretization as in the source note. The accompanying [checks](check.py) and [output](check-output.txt) test identities and normalizations independently of the limiting argument. They do not enter the proof.

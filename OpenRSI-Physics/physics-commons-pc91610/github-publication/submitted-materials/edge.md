# Edge functions

We use the notation of [the theorem](proof.md), with $Y=z^2$.

## 1. Two representations

For any nonzero real entire function $g$ satisfying $|g(z)|\le C e^{A|\Im z|}$ write in the upper half-plane
$$
 \log|g(x+iy)|=d y+\mathcal P_y\log|g|(x)-\sum_{\Im \xi>0}G(z,\xi),
 \qquad G(z,\xi)=\log\left|\frac{z-\bar\xi}{z-\xi}\right|.      \tag{8}
$$
Here $\xi$ runs over zeros, $\mathcal P_y$ uses the Poisson kernel $y/(\pi(x^2+y^2))$, $d\le A$, and $\sum\Im\xi/(1+|\xi|^2)$ is finite. For a short justification map the bounded analytic function $C^{-1}g(z)e^{iAz}$ to a disk. Jensen's formula at a nonzero value gives the Blaschke condition. Divide by the Blaschke product, preserving the unit bound by division first by finite products. The negative logarithm of the modulus of the quotient is positive harmonic and hence a Poisson integral of a finite measure, obtained by weak compactness on concentric circles. Away from infinity the product extends across compact boundary arcs by local convergence, since zeros cannot accumulate there. The boundary logarithm has only integrable logarithmic singularities, with local $L^1$ convergence even at such zeros by factoring the finite orders. This leaves only a possible atom at infinity, giving (8). In particular the boundary logarithm is integrable with weight $(1+x^2)^{-1}$ and its Poisson integral at $iy$ is $o(y)$ at infinity.

Apply (8) to $f$ and denote $d$ by $\tau$. Then $0<\tau\le1$, since otherwise $f$ would be bounded on both half-planes and odd. The imaginary zeros $i r_j$, $r_j>0$, satisfy $\sum1/r_j<\infty$. On $[R,2R]$ the average of $\sum G(iy,i r_j)$ is $o(R)$. Indeed each term with $R/2<r_j<4R$ has bounded average and their number is $o(R)$. The others are bounded by $C\min(r_j/R,R/r_j)$ and the conclusion follows by summability. Thus $\limsup y^{-1}\log|f(iy)|=\tau$ and $|f(z)|\le\|f\|_{\mathbb R}e^{\tau|\Im z|}$. Also
$$
 \sum_jG(z,i r_j)=o(y)
 \quad (|z|\to\infty,\ y>0,\ |x|\ge \delta y),                  \tag{9}
$$
since $G\le C_\delta y r_j/(|z|^2+r_j^2)$.

The second representation is the genus-zero product for $P$ by Hadamard factorization. Logarithmic differentiation gives
$$
 W(Y)=\log f(\sqrt Y),\qquad
 W'(Y)=\frac{p+1/2}{Y}+\sum_{t\ne0}\frac1{Y-t},                 \tag{10}
$$
where $p$ is the multiplicity of $P$ at zero and $t$ runs over the other roots. On each interval between successive roots, including the endpoint zero, the log modulus has negative second derivative. Call the maximum magnitude the height, taking zero for an empty interval between repeated roots. List the positive-side heights $h_j$ from zero outwards and the negative-side heights $k_j$ similarly. Assign $p$ initial collapsed intervals on the negative side for the zero at the origin, with $r_j=k_j=0$ there. Thus $k_j$ belongs to $r_{j-1}\le y\le r_j$ on the imaginary axis, starting at $r_0=0$. If there are finitely many negative roots, there is no height prescribed beyond the last.

## 2. Far inside the window

For any finite-energy pair all locally uniform limit functions of $f(X+z)$ as $X\to+\infty$ are
$$
                         \sin(\tau z+\phi),\qquad\phi\in\mathbb R.   \tag{11}
$$
Indeed the $\Psi$ integral gives $|g|\le1$ on the real line for each limit $g$, since $\rho(1-U)=f^2(1+1/(az^2))/(1+f^2/(az^2))$ and $dY=2z\,dz$. For almost every $\sigma$ the zero sum gives
$$
 \sum_{\xi=x+iy,\ x,y>0,\ D_\sigma(\xi^2)=0} xy<\infty .
$$
Consequently for nonconstant $g$ the equation $g^2=\sigma$ has only real roots by Hurwitz's theorem. This holds for every $0<\sigma<1$ and also for the endpoints by perturbation. Thus $g$ misses $[-1,1]$ in the upper half-plane. The positive harmonic function $\log|g+\sqrt{g^2-1}|$, with the branch giving modulus above one, is continuously zero on the boundary and bounded by $C+|\Im z|$. Odd reflection and the harmonic growth estimate make it a positive constant times $\Im z$. Thus $g$ is a sinusoid.

To verify the frequency and exclude constant limits, average (8) for $D_\sigma(z^2)$ over a closed subinterval of $(0,1)$ of positive length, with normalized Lebesgue measure there. The linear coefficient is $2\tau$ for every such $\sigma$ by the limsup on the imaginary axis for $f$ and the bound $C e^{2\tau|\Im z|}$ for $D_\sigma(z^2)$. The averaged boundary logarithm is bounded since the coefficient of $-\sigma$ is $1+P^2\ge1$ on the line and the constant term is bounded. The Blaschke sums are bounded in average by (8) at a fixed interior point where the affine polynomial in $\sigma$ is not identically zero. Compact zero counts are uniformly bounded by compactness of the family. The averaged $|x|y$ sum in the upper half-plane is finite by symmetry and the energy.

The averaged Green sum translated by $X$ tends to zero in $L^1$ on compact subsets of the upper half-plane. For the zeros with $|\Re\xi|\le1$ use dominated convergence with the Blaschke sum once $X$ is large. For the others the integral of a translated Green kernel over a fixed compact set is at most $C\Im\xi$ by the logarithmic local integral and the estimate away from the pole. This is summable in average. The averaged logarithms on the left converge locally uniformly to the average of $\log|g^2-\sigma|$ by continuity of the logarithmic potential of a bounded interval and convergence of the linear coefficient to $-1$. Hence that average differs from $2\tau\Im z$ by a bounded function. This proves (11).

All late real roots and extrema are therefore simple with successive gaps tending to $\pi/\tau$ in each list. The heights satisfy
$$
                         \sum_j j(h_j-1)^2<\infty .              \tag{12}
$$
At a late extremum $u_j\asymp j$ use
$$
 H_\sigma(z)=D_\sigma(z^2)+\sigma
             =(1+(1-\sigma)/(az^2)) f(z)^2 .
$$
If $\epsilon=h_j-1>0$, on a real interval of length $\gtrsim\sqrt\epsilon$ about $u_j$ the argument of $\Psi$ exceeds $2+c_1\epsilon$ for fixed $c_1>0$. This costs $\gtrsim j\epsilon^2$ since $\Psi(2+t)\asymp t^{3/2}$ near zero. If $\epsilon=1-h_j>0$, for $1-\sigma\in[\epsilon/4,\epsilon/2]$ the nearby maximum of $H_\sigma$ is below $\sigma$ by $\asymp\epsilon$. The nearby conjugate roots have imaginary parts of size $\asymp\sqrt\epsilon$ in $z$. This costs $\gtrsim j\epsilon^2$ in the expected zero sum. Indeed the extrema of $f^2$ near height one have curvature bounded away from zero and bounded derivatives on common complex neighborhoods by (11). There $H_\sigma-f^2=O((1-\sigma)/j^2)$ with the same bounds on derivatives. Centering at the nearby real maximum, the drop in $H_\sigma$ is the square of an analytic coordinate with uniformly bounded derivative and inverse derivative, real on the line. This also gives upper estimates. On each late lobe the $\Psi$ cost and the cost of the conjugate pair, when present, are at most $Cj(h_j-1)^2$. In fact a conjugate pair requires $1-\sigma\le C(1-h_j)_+$ and has imaginary part at most $C\sqrt{(1-h_j)_+}$.

## 3. The exterior and the comb

The boundary function $\log|f|$ has bounded absolute integrals on all real unit intervals by (11), simple late roots and local factorization. Its Poisson integral is bounded for $y\ge1$. Choose arbitrarily large $R$ with
$$
 N(4R)\log R=o(R),\quad \mathrm{dist}(R,\{r_j\})\ge R^{-2},
 \qquad N(t)=\#\{j:r_j\le t\}.                                  \tag{13}
$$
Indeed $\sum_l 2^{-l}N(2^{l+4})<\infty$ gives a subsequence on which $l\,2^{-l}N(2^{l+4})\to0$, and the distance can be achieved in each corresponding dyadic interval. Write $M=R^2$. Then
$$
 \begin{split}
 &2\pi \sum_{\Im Y>0,\ \Re Y<-M,\ D_\sigma(Y)=0}\Im Y\\
 &\qquad=\int_{-\infty}^{-M}
         \log\left(1+\frac{\sigma}{(\sigma-\rho)P^2}\right)\,dY
                         +O(e^{-c_2\sqrt M}) .                  \tag{14}
 \end{split}
$$
The estimate is uniform, allowing infinite integrals by exhaustion. On $\Re Y=-M$ with $0\le\Im Y\le M$, the count in (13) and separation $|z^2+r_j^2|\ge|R^2-r_j^2|$ give $\sum G=o(|z|)$ using $O(\log R)$ per nearby root and summability for the rest. On the remaining part of that side use (9). The same estimates hold on circular closing arcs $|Y|=R'^2$ in this left sector with $R'$ from (13). Thus $|f(z)|\ge\exp(c_3 |z|)$ there for fixed $c_3>0$. Apply the contour identity ZC (4) to $1-\sigma/[(\rho-\sigma)P^2]$ with real base $Y<-M$ closed by these arcs and let the outer radius increase. This gives (14).

Adding (14) in expectation to the exterior integral of (1) replaces the two logarithms involving $P$ by $J=\log(1+P^{-2})$, to the indicated error. Thus
$$
 \int_{-\infty}^{-M} [J+\log(U/T)+|\rho|T]\,dY<\infty,\qquad
 \sum_{t_j<0} b_j<\infty .                                     \tag{15}
$$
For the last assertion use $\log(Q/P^2)\le J+\log(U/T)$ and integrate the individual nonnegative logarithms to the left of each sufficiently negative root. Each gives $\pi b_j$. The positive moves can be truncated first. Indeed they are dominated on the interior by the original terms, and omitting sufficiently far positive moves changes $T$ on $Y<0$ by a uniformly bounded factor tending to one, by the convergent logarithmic product at a fixed negative test point. Dominated convergence applies by (15).

Choose the sign of $f$ positive just to the right of zero. Then $W$ in (10), real on the first positive interval, maps the upper $Y$ half-plane conformally onto a horizontal comb. The removed leftward rays are
$$
 \begin{array}{ll}
 \Im W=-(j-1)\pi,\quad\Re W\le \log h_j,\\
 \Im W=(j-\tfrac12)\pi,\quad\Re W\le\log k_j .
 \end{array}                                                     \tag{16}
$$
A zero magnitude means the ray is absent. If there are $K$ negative roots including assigned zeros, impose also $\Im W<(K+1/2)\pi$. Indeed $W'$ has negative imaginary part, so the line-segment test gives injectivity. Its boundary values trace exactly these slits, each twice, and the finite ceiling once if present, by (10). Real roots map to the left end. The boundary traces cannot be interior points of the image by local continuity of the inverse. To check surjectivity, continue the inverse along any compact path in the displayed connected domain starting in the image. Escape to infinity is impossible because on a sequence of large semicircles $|Y|=R^2$ from (13), $|W|\to\infty$ uniformly. Near the imaginary $z$ axis this follows from the preceding growth estimate. For $\Re z\ge\delta |z|$, every positive real root $t<|Y|/2$ contributes a negative argument bounded away from zero to (10) integrated as a logarithm, while all negative roots together contribute $o(|z|)$ by the count and summability. There are $\gtrsim |z|$ such positive roots by (11). No other boundary escape is possible. Thus (16) holds. Its data and $\tau$ determine $f$ up to sign. The transition automorphism of the upper half-plane fixes zero since the increasing side of the first positive slit terminates there as the log modulus goes to minus infinity. The ordered positive zeros fix infinity. It is a dilation, fixed by the growth rate.

The comb proof only uses the bounded real log integrals, positive root density bounded above and below in the counting sense, and (8)–(10). It applies also to functions with bounded positive-side gaps and heights bounded above and away from zero except for finitely many collapsed intervals, whenever the indicated log bounds hold.

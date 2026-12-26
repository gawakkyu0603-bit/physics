# Independent technical review of the proposed solution to PC-90991

**Assessment.** I found no blocking mathematical error in the proof of existence of a finite limit. The principal risks are the treatment of the two endpoint layers and the passage from finite profiles to arbitrary measurable ones. The argument survives the tests below. The revision clarifies the combined error at the rim in Section 2 and the endpoint qualification in Section 4. I also checked the added corollary using a separate integral calculation. This is a mathematical review assisted by computation. It carries no formal verification or editorial decision.

## Question and provenance

The [proposal and its discussion](https://github.com/OpenRSI-Foundation/physics-commons/issues/8909) ask for convergence after taking the small-angle coefficient at each fixed order, with arbitrary probability laws on the disk and all eligible outputs retained. A variational characterization of a common finite limit answers this question. Neither its numerical maximization nor a rate of convergence is required.

I checked the [pinned note by Xinglang Zhang and Zhiqing Cui](https://github.com/DelicateNorman/high-order-nulling/blob/7eb93db690cdccfc18567b6d0f8081e5b79f5346/proof.pdf). Pages 2–3 supply the normalization, radial reduction and finite realization. Pages 4–5 give the upper estimate of order $n^{-1/2}$ for the excess. Pages 6–9 contain the Jacobi identities, the special quadrature, its projection cost and the lower bound $3/\pi$ for the scaled liminf. These results belong to the proposers. Page 9 explicitly leaves convergence open. Pages 10–11 describe finite-order certificates. I did not recertify their numerical designs.

The proposed advances relative to that note are the endpoint estimates at the finer scale, identification of the weak interior law and oscillating component, and equality between the upper and lower variational values. I found only the proposal when I searched the Physics Commons repository for the problem numbers and “rim array”. The comments inspected there acknowledge and accept the problem. A limited web search also found no competing resolution. [Guyon et al.](https://arxiv.org/abs/1306.0179) study combiner design for specified aperture geometry. These checks cannot establish global priority.

## Endpoint audit

The two filters in (7) start at index two and stop by $n-2$. Their factors $d$ therefore still leave admissible degrees. For the convolution estimate the multiplier has mean one in the kernel normalization. Outside half the regularized distance to the singular point, polynomial growth of the size ratio is absorbed by the rapid kernel decay. In the interior the square of the center spike costs $O_M((1+\log n)/n)$. The two majorants for the Abel limit in (6) are integrable. In particular the potentially worse corner contributes an integral bounded by a constant times

$$
\int_0^\delta b\,db\int_0^\delta(b+\theta)^{-5/2}\,d\theta
=O(\sqrt\delta).
$$

This permits termwise cancellation after Abel regularization. A nonzero integral of $f/d$ would have shifted the answer.

The diagonal argument works with a **fixed positive target gap** relative to $W$. If no large fixed $M$ worked, one could choose successively $M\to\infty$, $n/M\to\infty$ and violating radii tending to an endpoint. The estimates exclude such a sequence. Subsequently $M$ must stay fixed for the interior limit.

* At the center, for bounded $Y=nr$ the main residual vanishes in the diagonal limit. For $Y\to\infty$ the ratio of oscillatory error to the available deficit is $O(1/\sqrt{\min(M,Y)})$. The discarded $d-1$ factor costs $O(r^2\min(1,\sqrt{M/Y}))$ in angular mean.
* At the rim, for $Y=nb\to\infty$ use $G=\min(1,\sqrt{M/Y})$. The rim truncation costs $O(bG/Y)$. The separate center correction costs $O(b^2\sqrt\epsilon)$. The combined error is $o(bG)$ since $b\sqrt\epsilon/G$ equals $b^{3/2}$ when $G<1$ and tends to zero also when $G=1$. The smaller truncation estimate alone need not cover both terms. On $0\le\theta\le b$, $\lambda\ge1/8$ and $|g|\gtrsim G$, so this region supplies a deficit proportional to $bG$.
* At $nb\to y\in(0,\infty)$ the symmetry of $\chi$ halves the uncut cosine integral. The two angular endpoints give the factor $2/\pi$ for the square on the half-line, leading to $1/(2\pi y)$ in $S(y)$. I verified the cross term by differentiating $J_0(2ay)$ in $a$. The bound from $1+t^{-2}$ actually gives $1/8+3/(32y^2)$. The small-$y$ estimate gives $y^2/16$, whereas $\int_0^{2y}J_0\ge2y-2y^3/3$ for $y\le1$. For the contour tail one may first integrate from $X$ to finite $T$ on the displaced rays, then let $T$ grow. Each remaining integral has an integrable majorant proportional to $e^{-Xv}/\sqrt v$. This justifies the strict gap used in the proof.
* At $nb\to0$ the linear and square errors from the rim correction are $O(n^3 b^4)$, smaller than $nb^2$. At the exact rim the filters vanish.

## Compactness and moving frequencies

The fixed test $Q_{n-2}$ gives $2T\le C(H+\|\Pi R\|)$, yielding (8). For $b>0$ the identity

$$
\frac{d}{\sqrt n W}
=\max\{b^2/\sqrt n,\ b^{3/2}\sqrt r,\ n^{-3/2}\}
$$

excludes either endpoint atom in the weighted weak limit. The atom at $b=0$ already has zero weight. The $dQ_{n-2j}$ tests have projected pairings $O(n^{-3/4})$ for fixed $j\ge2$. This forces the positive Legendre moments to agree, and then to vanish. The complex weak limit is dominated by the nonnegative one. Fixed degree shifts subtract $2c^2\sum_{j\ge1}j^{-2}$ because their limiting Gram matrix is $2I$ and the scaled pairings are $-2c/j$.

The phase shift in (11) is negative for the positive phase shifted near zero. The parity factor at $\pi$ is $(-1)^{n-m}=1$ on the allowed lattice. The product has leading prefactor $4x/(\pi n)$ after the cosine product identity. The signed frequency lattice has density $\sqrt n$ in $y$, and $|ds|/d=2\,du/x$. Together these reproduce the coefficient $8c/\pi$ in (13).

**Endpoint qualification for (13).** Extending the right-hand integral to the full interval is straightforward. On the left the extension is justified for combinations involving $V$. A raw entry could see an atom of size $1/n$ at the center for even $n$, where the zero-frequency coefficients equal $2(-1)^{n/2-j}$. Weak convergence in (9) alone misses that contribution. Condition (12) cancels it and gives an $O(r)$ norm by the adjacent-pair identity even when the coefficients vary with frequency. At $r\le C_A/\sqrt n$ one has $r/W=O_A(n^{-1/4})$. In the other center regime the second derivative estimate applies near the stationary points and the first derivative is bounded away from zero after normalization elsewhere. At $nb<1$ the ratio of the summed product estimate to $W$ is $O(n^{-1/2}(1+\log n)^2)$. These bounds suffice in view of $nH=O(1)$.

The fixed and moving tests can be used simultaneously. The mixed product with any unscaled fixed test is $O(n^{-1})$, and its coefficient in the fixed family is $O(n^{-1/2})$. The alternating constraint is removable **after** the fixed finite test limit, at an additional sequence norm bounded by the alternating sum in absolute value divided by $\sqrt J$. This order avoids a requirement of stationary phase uniform in arbitrarily large degree shifts.

## Realization, tails and the variational supremum

Gaussian exactness applies to both $v$ and $d v^2$ for $\deg v<n$. Interpolation therefore gives the claimed variational representation of the sum of reweighted masses. Splitting at $d=n^{-2}$ gives a bound $C(1+\sqrt{\log n})\|\sqrt d\,v\|_{L^2(w_n ds)}$ for the absolute linear functional. Near the rim, Markov's inequality supplies an interval of length comparable to $n^{-2}$ on which $|v|$ is at least half its maximum. The minimum integral of $d$ over such an interval is of order $n^{-4}$. Thus the total assigned mass is $O_c(n^{-1/2}\log n)$ and the rim balance is positive eventually.

The reflection property in (15) ensures a cosine expansion with no low perturbation frequencies. After division by $d$, the degrees for the two relevant matrix entries are $n-j-l-1$ and $n-j-2$. This gives a fixed number of affected indices even as the matrix size grows. Positivity relative to the unweighted measure gives a uniform lower form bound on the $q$ block. Its unweighted total $D_j\sim4/n$ agrees with the interior stationary phase integral as the interval exhausts the interior. This supplies tightness of the individual squared modes for these constructed laws.

For the Laurent coefficient bound the displaced contour contributes $e^{-m\alpha}$. Choosing $\alpha$ a small multiple of $m/N$ absorbs the root estimate's $e^{CN\alpha^2}$. Near the two angular endpoints the roots stay separated. Away from them a factor $N+1$ for the second-kind Chebyshev polynomial is absorbed by exponential decay. This provides a summable Gaussian tail after scaling the per-mode loss by $n$. The $R_m$ projection error has squared sum $O((\tau/n)^2\sqrt n)$, negligible after multiplication by $n$. Counting both signs once yields $\sum_{k=1}^{n-1}(1/k+1/(n-k))^2\to\pi^2/3$, including a single midpoint for even order.

In Section 6 the strictly positive circle modes matter. The factor $(1+ix)^{-1}$ places the constant circle mode on the negative half-line and the first positive mode on the positive half-line. The phase multiplier shifts the Fourier argument to $\xi+y^2$, giving exactly the weight $\sqrt{\xi}$ in (19). Frequency translations are bounded by $C(1+|a|)^{1/4}$ for the stated weighted norm. The discarded smooth piece near zero has $H^{1/4}$ norm $O(\delta^{1/4})$ by interpolation. These steps justify the one-sided approximation without assuming finite regularity on the other half-line. The Fejér construction and the two sine factors preserve positivity relative to the background density under sufficiently accurate truncation. The uniform inverse bound is used only after shrinking the profile. Boundary profiles of modulus one are handled by the variational inequality before that step.

## Independent normalization test

The following check of (2) also gives a stronger lower bound conditional on the formula. Set $z=e^{2iu}$ and $ih=(1+az)/(1+az^{-1})$ for $0\le a<1$. The profile has modulus one. The multiplier $\exp(-iy^2\tan u)$ is the boundary value of $\exp[-y^2(1-w)/(1+w)]$ in $w=z^{-1}$, a bounded analytic function of $w$ with constant coefficient $e^{-y^2}$. The only strictly positive Fourier mode of $ih$ is the first with coefficient $a$. Consequently $K=0$, $v=(a e^{-y^2},0,\ldots)$ and $4\int P\,dy=\sqrt{2\pi}a^2$.

With $x=\tan u$, $t=ix$, $A=1+a$ and $B=1-a$, the rational factor in the integral for $L$ is

$$
\frac{A-Bt}{(1-t)^2(A+Bt)}
=\frac{1-a^2}{2(1-t)}+\frac{a}{(1-t)^2}
 +\frac{B^2}{2(1+(B/A)t)} .
$$

Integrating against $x^{-1/2}dx$ and taking the real part after multiplication by $e^{-i\pi/4}$ gives $L=2\sqrt\pi(1+a-a^2)$. The last term has zero real part after that rotation. Optimizing the scalar quadratic in $c$ recovers $3/\pi$ at $a=0$. At $a=1/(2+\sqrt2)$ it gives

$$
\frac3\pi\left(1+\frac1{4+2\sqrt2}\right)^2
\simeq 1.25510208338.
$$

This tests the signs, the half-line convention and the two projection penalties. It gives no claim of optimality.

## Numerical checks and limitations

I reran the accompanying checker. Its output agreed with the recorded text. The largest reported errors for angular coefficients and means, the Bessel identity, and the full versus reduced projection were respectively $1.776\times10^{-14}$, $7.105\times10^{-15}$ and $2.301\times10^{-14}$. The finite-profile matrix discrepancy decreased from about $0.289$ at $n=64$ to $0.01454$ at $n=1024$. The signed quadrature used to compare projection bases evaluates a moment functional. Positivity of the physical realization follows separately from the Gaussian construction.

I also checked the microscopic rim formula by convolving the filter coefficients and evaluating the angular products via (3). I used $\chi(t)=1$ up to $1/4$, zero from $3/4$ onwards, and $\chi(t)=(1+\exp(1/(3-4t)-1/(4t-1)))^{-1}$ in between. Writing $\gamma_j=\mathbf1_{j=0}+d[z^j](C_n+E_n)$ and $A_0=1$, the finite sum for the mean square is

$$
2\sum_{j,l}\gamma_j\gamma_l(A_{|j-l|}+A_{|n-j-l|}).
$$

With $M=\sqrt n$ and $b=1/n$ the computed values of $(\langle R^2\rangle-2)/b$ at $n=256,4096,65536$ were approximately $-1.37031,-1.39154,-1.39708$, compared with $-1.39895$ from the Bessel integral including the square term. At $b=37/n$ the same scaled difference gave $0.00776,-0.40763,-0.70983$. The positive value at modest order illustrates why the sign assertion needs its asymptotic quantifiers. Equation (5) also allows the positive term $Cd/\sqrt n$. The uniform endpoint assertion rests on the analytic estimates. None of these floating-point comparisons proves convergence.


# Independent mathematical review of PC-90991

**Verdict — favorable.** I found no gap that invalidates the existence proof or the explicit lower bound. The proof treats the common radial law, the full space of lower degrees and both parities of the null order. The formula leaves the optimal value unevaluated. This is an analytic review with supplementary finite checks. It does not constitute formal verification or an assessment of research priority.

I read the [problem statement](https://github.com/OpenRSI-Foundation/physics-commons/issues/8909) as supplied in the local issue record and the complete manuscript *A limit for the optimal gain of a high-order nulling array*, including its corollary. Equation numbers below refer to the manuscript. The reviewed Markdown had SHA-256 digest `0f60f6ab9839948ec6e11805ef0a45ffa363d12f68e01df7bb34b28cf22872b0`. I rederived the main estimates and the unweighted Gram entries independently.

## 1. Upper bound and endpoint concentration

Rotational averaging preserves the collection constraint and cannot decrease the azimuthal average of the infima. For each angular frequency the polynomial span follows directly from the monomials in the two complex coordinates $X_1\pm iX_2$. Choosing a separate best approximation for each input direction computes the squared norm of the projection onto the same fixed dark subspace. This is the observable in the question.

I checked (5) with attention to shrinking neighborhoods. The Fourier cutoff in (7) removes both extreme degrees. Each retained cosine has degree at most $n-4$ before multiplication by $d$. On the circle of radius $e^{-1/n}$ the regularized distances for the two filters are comparable to $\epsilon+|1+z|$ and $n^{-1}+|1-z|$, respectively. A kernel with tails $C_k n(1+n|\theta|)^{-k}$ gives the stated relative errors by its first absolute moment on the near arc and polynomial decay elsewhere. The constants can be independent of $M$ since $\epsilon\ge n^{-1}$. This uniformity is needed before fixing the filter.

* At the center, write $Y=nr$ and $G=\min(1,\sqrt{M/Y})$. For bounded $Y$ and $M\to\infty$ the leading residual vanishes uniformly. For $Y\to\infty$ the oscillating part is $O(Y^{-1/2})=o(G)$, using bounded variation of the amplitude. The nonoscillating square decreases by at least a constant times $G$. The omitted low coefficients cost $O(\sqrt\epsilon)=o(G)$ since $\sqrt\epsilon/G\le\sqrt\epsilon+\sqrt r$.
* At the rim, now with $Y=nb$ and the corresponding $G$, the large-$Y$ error relative to $bG$ is $O(1/Y+b\sqrt\epsilon/G+1/(\sqrt Y G))$. This tends to zero in the joint limit. For $Y\to0$ the principal change is $-2nb^2$, with a relative rim-filter error $O(Y^2)$. The center filter costs $O(b^2\sqrt\epsilon)$.
* For $Y\to y\in(0,\infty)$ the convolution error in a rim coefficient is $O(n/M)$ because the coefficient sequence $(j-1)_+$ is Lipschitz. After rescaling this gives $O_y(1/M)$. The symmetry of $\chi$ joins the two terms $A_j,A_{n-j}$. Setting $X=2y$, the identity

$$
2J_1(X)+\int_0^X t(1-t/X)J_1(t)\,dt=\int_0^X J_0(t)\,dt
$$

follows from $J_0'=-J_1$ and $(tJ_1)'=tJ_0$. The square contributes $S(y)$ with the factor $1/(2\pi y)$ in the manuscript, counting both angular endpoints. For $y\le1$ the gap is at least $2y-2y^3/3-y^2/16$. For $y\ge1$ it is at least $1-1/\sqrt\pi-1/4$. The contour argument for the Bessel tail works by first integrating over $[X,T]$ and then using the integrable bound $2e^{-Xv}/\sqrt{2v}$ on each ray before letting $T$ increase.

These bounds rule out a sequence of endpoint failures with $M\to\infty$ and $n/M\to\infty$. One can therefore fix a single sufficiently large $M$ and fixed endpoint neighborhoods. The exact rim has $W=0$ and zero change. On compact interior intervals the spike at $\cos\theta=0$ contributes $O_M((1+\log n)/n)$ to the mean square of $D$. The Abel majorant at the other singularity is locally $(b^2+\theta^2)^{-5/4}$ against $b\,db\,d\theta$, which is integrable. This justifies the cancellation in (6) by the missing indices $0,1$.

For $d>0$ the ratio used after (8) is exactly

$$
\frac{d}{\sqrt n W}
=\max\{d/\sqrt n,\ b^{3/2}\sqrt r,\ n^{-3/2}\}.
$$

Thus neither endpoint can carry mass of the limiting weighted measure. Testing against $dQ_{n-2j}$ gives an error $O(\sqrt T)$ after multiplication by $\sqrt n$, enough to force all positive Legendre moments to vanish. The complex weak limit is dominated by the positive one. Even without a prior positive lower bound, the case $c=0$ gives scaled limsup at most zero by (5), and the right side of (2) is nonnegative by taking $h=0$ and $c\downarrow0$.

## 2. Projection penalties in the upper bound

On a compact interior interval the critical points of the perturbed phase remain nondegenerate uniformly for $|m|\le A\sqrt n$. The phase shift is $-m^2x/(2n)+o(1)$. The product in (11) has prefactor $4x/(\pi n)$ after resolving the two cosines. The signed lattice of allowed frequencies has effective density $\sqrt n\,dy$, also for even $n$ with a single zero mode. These factors give (13).

The extension to the endpoints applies to the combinations satisfying (12). At $nb<1$ the squared product estimate summed over the band and divided by $W$ is $O(n^{-1/2}(1+\log n)^2)$. At $nb\ge1$ near the rim it is $O(\sqrt b)$. Near the center, adjacent pairs produce a factor $r$, giving $O(r/W)$ in the small-radius region and $O(\sqrt r)$ farther out. The test restriction costs arbitrarily little by distributing the alternating sum over finitely many additional indices before taking $n$ large. The mixed terms with a fixed test scaled by $n^{-1/2}$ vanish since the unscaled band pairing is $O(n^{-1})$. Thus the fixed and varying tests can be used together.

The full Hankel form including index zero is a contraction by circle multiplication and Fourier projection. Testing its identity shift on $(1,-a)$ proves $P\le1+B_0$ even in the singular case. Increasing finite collections of rational tests that include zero gives monotone convergence. On each bounded interval the selected simple tests can be approximated in $L^2$ because the linear and quadratic coefficients are bounded. These facts justify the integrated supremum without an invertibility assumption at $|h|=1$.

## 3. One positive law and the entire lower-degree projection

For a fixed finite profile write $0<\gamma\le w_n\le C$. Exact quadrature of $2v-dv^2$ and interpolation at all $n$ nodes give the variational quotient in Section 5. The integral of $v w_n$ over $d\ge n^{-2}$ has modulus at most $C\sqrt{\log n}\|\sqrt d\,v\|_{L^2(w_n ds)}$. To control the complement, apply Markov's inequality on $[0,1]$. Near a global maximum of $|v|$ there is an interval of length comparable to $n^{-2}$ where $|v|\ge\|v\|_\infty/2$. Its $d\,ds$ mass is at least a constant times $n^{-4}$ even if it touches the rim. Thus $n^{-2}\|v\|_\infty\le C\|\sqrt d\,v\|_{L^2(w_n ds)}$, which bounds the remaining integral up to a constant. The mass away from the rim is $O_c(n^{-1/2}\log n)$. Formula (16) follows because $(p-p(1))/d$ has degree at most $n-1$. The same probability realizes every required inner product.

I checked the unweighted Jacobi identities directly. Put $p=k-1$, $T=P_p^{(0,m)}(2s-1)$. In the $q$ block orthogonality for $s^m d\,ds$ gives the diagonal $D_j$ before scaling by $\tau$. For the pairing with $R_m$, orthogonality for $s^m ds$ leaves only $j=0$. The leading-coefficient ratio of $P_p^{(1,m)}$ to $P_p^{(0,m)}$ is $(n-1)/(k+m)$, giving $-D_0$ after the factor $-n/k$ and the norm $1/(n-1)$. For the last diagonal,

$$
\int_0^1\frac{1-s^mT^2}{d}\,ds
=\int_0^1\frac{1-s^mT}{d}\,ds
=H_p+H_{m+p}.
$$

Indeed $(1-T)/d$ has degree below $p$ or is zero. Rodrigues' formula gives $\int s^m d^{t-1}T\,ds=(1-t)_p\,\mathrm B(m+p+1,t)/p!$ for $t>0$. Subtracting from $1/t$ and taking $t\downarrow0$ yields the harmonic numbers.

The oscillatory perturbation is supported on a fixed number of indices by the cosine degree bound. The $q$ block is bounded below by $\gamma\tau\,\mathrm{diag}(D_j)$ as a form. For bounded $m/\sqrt n$, (11) exhausts the full diagonal mass $D_j\sim4/n$ as compact intervals increase. Cauchy–Schwarz controls the missing weighted products uniformly. There is no need to assume uniform stationary phase at either endpoint.

For the tail in (18), the shifted Fourier contour contributes $e^{-m\alpha}$. The quadratic term of the large root has strictly negative real curvature uniformly on a sufficiently small $\zeta$ circle. Its mixed term is bounded by a small multiple of the squared angular distance plus $C\alpha^2$. Away from $0,\pi$ both roots are uniformly inside the disk, so the factor $N+1$ for the second-kind polynomial is harmless. Taking $\alpha=\kappa m/N$ with $\kappa$ small gives the Gaussian factor. Cauchy's inequality costs at most a fixed profile-dependent factor for the finitely many coefficients in question. The inverse of the lower $q$ block has norm at most $n/(4\gamma\tau)$. Thus orthogonalizing $R_m$ changes its squared norm by $O(\tau/n)$ and its pairing with $q_{0,m}$ by $O((\tau/n)e^{-c_1m^2/n})$, allowing a smaller $c_1$. The squared errors sum to $O(n^{-5/2})$. The signed main sum is $2\sum_{k<n}k^{-2}+4H_{n-1}/n\to\pi^2/3$. These checks cover frequencies near the degree boundary and empty lower blocks.

## 4. Density and the explicit lower bound

Scaling by $0<\alpha<1$ gives $P(\alpha h,y)\le\alpha P(h,y)$. The estimate $P\ge\|v\|^2/2$ follows by testing finite truncations of $v/2$. Under the Cayley map in (19), positive circle frequencies correspond to positive Fourier support with the specified transform sign. The shift by $y^2$ then gives exactly the weight $\sqrt{\xi_+}$. Cutoff at large $x$ is bounded and strongly convergent in the one-sided weighted norm by translation continuity. For fixed smooth data the cutoff removed near zero has $H^{1/4}$ norm $O(\delta^{1/4})$ by interpolation. Conjugate reflection and a strict uniform bound below one survive these approximations. Truncating the smooth quotients $H_\ell/\sin^2\phi$ controls the error relative to $\sin\phi$ at both ends. This preserves the strict positivity of the Fejér construction. The profile is fixed before the limit in $n$, so no common lower bound on $w_n$ across successive profiles is needed.

For the corollary set $q=e^{-2iu}$ and $G=i h=a/q+(1-a^2)/(1+aq)$. The analytic factor $\exp[-y^2(1-q)/(1+q)]$ is bounded by one and has constant term $e^{-y^2}$. Only the coefficient of $q^{-1}$ survives among the negative powers of the product. Consequently $K=0$ and $P=a^2e^{-2y^2}$. The constant term of $G\sqrt{(1+q)/(1-q)}$ is $1+a-a^2$. The linear coefficient in $c$ becomes $2\sqrt\pi[1+a-(1+1/\sqrt2)a^2]$. Maximizing first over this family and then over $c$ gives the claimed lower bound

$$
\frac3\pi\left(1+\frac1{4+2\sqrt2}\right)^2
\simeq 1.2551020834 .
$$

**Supplementary checks.** I used Python 3.14.11 with exact rational arithmetic for $2\le n\le24$. I expanded the first- and second-kind Chebyshev coefficients directly in powers of $s$ after removing $s^{m/2}$. The bilinear correction on the monomial pair $s^i,s^j$ is $-H_{i+j+m}$. All 3,160 grouped assertions on boundary values and Gram entries passed. A midpoint integration of $L$ with $u=\pi t^2/2$ and 160,000 subintervals agreed with its corollary value to within $9\times10^{-9}$. These checks address signs and normalizations. The asymptotic conclusions rely on the analytic estimates above.


## Revision record

The text now separates the discarded center term in the rim estimate, specifies which integral extends to the endpoints, and includes the explicit lower bound derived in review. Both reviews considered the updated proof.

# A dual formula and certified upper bound for PC-90991

Assume the variational formula (2) in [the solution of PC-90991](https://github.com/OpenRSI-Foundation/physics-commons/issues/9739). For its limiting scaled gain $G=\lim_{n\to\infty}n(F_n-2)$, the attached finite certificate gives
$$
 \boxed{G<1.535433104.}
$$
The exact dual formula below also gives a procedure for narrowing the bracket to any prescribed positive width when combined with the finite-profile approximation in §6 of the solution. The proof of the displayed upper bound uses only the upper direction of (2). It needs neither a computed maximizing profile nor the dual equality.

## 1. Upper tests

Write $q=e^{-2iu}$, $x=\tan u$, $T=(1-q)/(1+q)=ix$ and $W=T^{-1/2}$ on $0<u<\pi/2$. Use the square root with positive real part. Extend $g=ih$ and the other circle data by conjugate reflection. Write $E$ for normalized circle average so that $E f=(2/\pi)\int_0^{\pi/2}\Re f\,du$ for reflected data. Let
$$
 d_*=\sup_g\left\{ E(gW)-\frac2{\sqrt\pi}\int_0^\infty P(h,y)\,dy\right\},
 \qquad |g|\le 1 .
$$
Here $E(gW)=L(h)/(2\sqrt\pi)$ and $B_j(y)=E(g e^{-Ty^2}q^j)$. Optimizing the scalar $c$ in the solution gives $G=3d_*^2/\pi$. Taking $g=1$ already gives $d_*\ge1$.

For $A(y,q)=\sum_{j\ge1}a_j(y)q^j$ with real coefficients, the test expression in (1) of the solution is
$$
 E\big(g e^{-Ty^2}(2A-A^2)\big)-\sum_{j\ge1}a_j(y)^2 .
$$
Finite sums suffice initially. The inequality with $P$ holds for square-summable tests at each $y$ by Parseval and $L^2$ approximation, since the squares converge in $L^1$. For positive numbers $s_l,t_k$ and a finite real matrix $C=(C_{kl})$ take
$$
 \phi_t(q)=\frac{\sqrt t(1-T)}{t+T}
 =\frac{2\sqrt t\,q}{1+t+(t-1)q},\qquad
 b_l(q)=\sum_k C_{kl}\phi_{t_k}(q),\qquad
 A(y,q)=\sum_l b_l(q)e^{-s_l y^2}.
$$
The series of $\phi_t$ starts at $q$ and has geometrically decreasing coefficients in absolute value. Thus all integrations and changes of order here follow by absolute convergence. Its circle Gram matrix is
$$
 M_{kj}=\frac{2\sqrt{t_k t_j}}{t_k+t_j}.
$$
Use $(2/\sqrt\pi)\int_0^\infty e^{-(s+T)y^2}dy=(s+T)^{-1/2}$ for $s>0$. The resulting upper test for a fixed $g$ is $\mathcal C+E(gD)$, where
$$
 \mathcal C=\sum_{l,m}\frac{(C^T M C)_{lm}}{\sqrt{s_l+s_m}},
 \qquad
 D=W-2\sum_l\frac{b_l}{\sqrt{s_l+T}}
       +\sum_{l,m}\frac{b_l b_m}{\sqrt{s_l+s_m+T}} .
$$
The supremum over reflected $g$ is obtained by using $\overline D/|D|$ where $D\ne0$, giving
$$
 \boxed{\quad d_*\le \mathcal C+E|D| .\quad} \tag{U}
$$

## 2. A finite certificate

Take $s_j=t_j=2^{j+j^3/3200}$, $-40\le j\le40$, in increasing order. Divide the integer matrix in coeffs.txt by $2^{68}$ to obtain $C$. The checker verifies
$$
 S=\sum_{k,l}|C_{kl}|\max(\sqrt{t_k},1/\sqrt{t_k})<512 .
$$
For $r=\log x$ put
$$
 Z(r)=e^{r/2}D,\qquad w(r)=\frac{e^{r/2}}{1+e^{2r}},\qquad
 E|D|=\frac2\pi\int_{\mathbb R} w(r)|Z(r)|\,dr.
$$
In $Z$, the contribution of $W$ is the constant $(1-i)/\sqrt2$. On the real line $|\phi_t|\le\max(\sqrt t,1/\sqrt t)$, and $|e^{r/2}/\sqrt{s+ie^r}|\le1$. Thus $|Z|\le(1+S)^2$. Before multiplication by $2/\pi$, the tails outside $[-80,30]$ cost at most
$$
 513^2\left(2e^{-40}+\tfrac23e^{-45}\right).
$$

For a rigorous quadrature rule, first remove the possible cusp in the modulus by majorizing it on each unit panel. If $h_0$ is any positive real polynomial there, write $Z^\#(z)=\overline{Z(\bar z)}$. On the panel one has
$$
 w|Z|\le F,\qquad
 F=\tfrac12 w(h_0+ZZ^\#/h_0).
$$
We choose $h_0$ so that $1/10<|h_0|<10^6$ holds on the **complex** closed disk of radius one about the panel midpoint $m$. Here is the exact construction used in the checker. Let $x_i,w_i$ be the nodes and weights of 48-point Gauss–Legendre on $[-1,1]$, and $P_j$ the usual Legendre polynomials with $P_j(1)=1$. Starting with $j=0$, form
$$
 c_j=\frac{2j+1}{2}\sum_i w_i P_j(x_i)|Z(m+x_i/2)|,
 \qquad h_0(z)=\sum_{j=0}^J c_j P_j(2(z-m)).
$$
Keep a prefix through degree at most seven satisfying
$$
 c_0-\sum_{j=1}^J 5^j|c_j|>1/10,\qquad
 c_0+\sum_{j=1}^J 5^j|c_j|<10^6 .
$$
On the disk $|P_j(2(z-m))|\le5^j$ by the three-term recurrence. This proves both magnitude bounds and real positivity. All coefficients are enclosed directly, and a degree is accepted only after the two inequalities pass. The approximation quality of this polynomial need not be certified separately because the majorization is pointwise.

For $|\operatorname{Im}z|\le1$ and $X=e^{\operatorname{Re}z}$,
$$
 |s+ie^z|\ge \cos(\pi/4+1/2)(s+X)>(s+X)/4,\qquad
 |1+e^{2z}|\ge\cos(1)(1+X^2)>(1+X^2)/2 .
$$
These follow by projecting the two summands onto their angular bisector. The square roots in $Z$ have arguments in the open upper half-plane, so the indicated branches are holomorphic there. We have $|w|\le2$, $\sum_l |b_l|\le4S$, and each scaled inverse root has modulus at most two. Hence on the disk
$$
 |Z|,\ |Z^\#|\le 1+4(4S)+2(4S)^2<9\cdot10^6,\qquad
 |F|<10^{15}.
$$
The Taylor series of $F$ about $m$ truncated through degree 95 has uniform error at most $2\cdot10^{15}2^{-96}$ on the real panel. The 48-point Gauss rule integrates this polynomial exactly. By positivity of the weights and their sum one after rescaling, the error per panel is at most $4\cdot10^{15}2^{-96}$. The choice of $h_0$ from the very same nodes is valid because this bound holds for every polynomial satisfying the two tests.

Run `python check.py` with Python 3 and python-flint 0.9.0, from any directory if the script path is supplied. The checker uses 112-bit ball arithmetic, including enclosures of all Gauss nodes and weights. The observed degree counts for degrees zero through seven were $(1,1,5,11,11,9,8,64)$. The following rounded quantities identify the computation.

| Quantity | Value |
|---|---:|
| $\mathcal C$ | 0.09051363369265288 |
| Sum of majorant quadratures | 1.84963943929240592 |
| Total quadrature error allowance | $5.554\cdot10^{-12}$ |
| Tail allowance | $2.242\cdot10^{-12}$ |
| Upper certificate for $d_*$ | 1.26803067250204738 |
| Upper certificate for $G$ | 1.53543310387681746 |

The final comparison with $1535433104/10^9$ uses the ball result. Only the fixed matrix and the checker are needed to reproduce this bound.

## 3. Exactness of the dual formula

We now justify that the infimum of the right side of (U) over all finite parameter sets and matrices is $d_*$. This statement does not assert convergence at any fixed spacing of the geometric grids used for the numerical example.

For a fixed $g$, the supremum of the integrated test expressions is $\int P(h,y)\,dy$, including when this diverges. To see this, enumerate the finite rational sequences starting with zero. On $[0,n]$ take at each point the best of the first $n$ sequences with a measurable tie rule, and use zero beyond this interval. Monotone convergence gives the claim for these bounded simple tests. They can in turn be approximated in both $L^1(dy;\ell^2)$ and $L^2(dy;\ell^2)$ by the displayed trial family. Indeed for each of the finitely many coordinates first approximate by a continuous function $f$ with compact support on $[0,\infty)$. Approximate $e^{y^2} f(y)$ uniformly by polynomials in $e^{-y^2}$ on its compactified interval. Multiplication by $e^{-y^2}$ gives joint $L^1,L^2$ approximation by Gaussians with positive integer exponents. For the angular variables the span of $\phi_t$, $t>0$, is dense in the real coefficient space of square-summable series with zero constant. Orthogonality to all these kernels would make the power series of the coefficients, with indices shifted down one, vanish at every $(1-t)/(1+t)$ in $(-1,1)$. This forces all coefficients to vanish. The linear and quadratic test terms converge in these norms by $\|v\|\le1$ and $\|K\|\le1$.

Let $\mathcal F(g,A)$ denote the affine upper expression $\mathcal C+E(gD)$ before maximizing over $g$. It is convex in $A$ because $I+K\ge0$. The class of trials is closed under finite convex combinations by taking unions of the two parameter lists. The reflected unit ball of $g$ is compact in the weak-star topology, and $\mathcal F(\cdot,A)$ is continuous since $D$ is integrable. For any $\rho>d_*$, the preceding approximation and compactness give finitely many $A_i$ such that for every $g$ some $\mathcal F(g,A_i)<\rho$. The compact convex set of vectors $(\mathcal F(g,A_i))_i$ is disjoint from the closed orthant $[\rho,\infty)^k$. Strict separation gives nonnegative coefficients summing to one for which the convex combination of these values is uniformly below $\rho$. Nonnegativity follows because the orthant is unbounded in each positive direction. By convexity the same holds for the single trial given by that convex combination of the $A_i$. Taking the supremum over $g$ and then letting $\rho$ decrease proves equality.

This also yields a two-sided procedure.

* **Upper tests.** Enumerate finite positive rational scales and rational matrices. These are dense by continuity in both test norms, uniformly for the unit ball of $g$. For any such test, (U) can be enclosed to any positive error by integrating the continuous modulus on a compact interval with interval subdivision and using the same explicit tail bound with its own $S$. No nonvanishing hypothesis on $D$ is necessary.
* **Lower tests.** By the finite-profile approximation in §6 of the solution it suffices to take real-coefficient Laurent polynomials $g$ with $\|g\|_\infty<1$. Indeed the final approximants there have $g=2iH_1/\sin\phi$ with $H_1$ a finite Fourier sum divisible by $\sin^2\phi$. Rational approximation of the finitely many real Fourier coefficients is then harmless. The strict norm test with a rational margin can be verified by interval subdivision. If the lowest power in $g$ is $-m$, then $B_j=0$ for $j>m$, and for $1\le j\le m$ each $B_j$ is $e^{-y^2}$ times a polynomial in $y^2$ with computable coefficients. This follows by expanding $e^{-Ty^2}$ at $q=0$. The circle data are boundary values of a bounded analytic factor multiplying $g$, so coefficient extraction is valid by radial limits. Thus $P=v^T(I+K)^{-1}v$ uses only an $m$-dimensional matrix, with inverse norm bounded by $1/(1-\|g\|_\infty)$. The integrand is continuous and has an explicit polynomial times Gaussian tail bound, also giving continuity under small coefficient changes. The linear functional is the constant coefficient of $gW$ as in the solution. Taking the positive part before squaring gives a lower bound for $G$.

Dovetail these finite tests, refining their enclosures, and stop on achieving the requested gap. The two density arguments prove termination under the variational result and the cited finite-profile approximation. This is an existence and computability statement without a practical complexity estimate.

## 4. Search diagnostics

Run `python search.py` with NumPy and SciPy to reproduce the separate floating-point search. It uses the two Gram matrices to change coordinates so the cost is a Euclidean squared norm, then minimizes (U) by L-BFGS with analytic gradient. The transform $r=\log x$ permits trapezoidal quadrature on the full line. Search used spacing $0.2$ through $|r|=85$ and the diagnostic used $0.125$ through $|r|=88$. For $s_j=t_j=2^{1.5j}$ both meshes gave the following estimates to nine decimal places.

| Matrix side | Numerical estimate of the upper test for $G$ |
|---:|---:|
| 9 | 1.560957957 |
| 17 | 1.538681097 |
| 25 | 1.535840198 |
| 33 | 1.535484154 |
| 41 | 1.535439633 |
| 49 | 1.535434068 |
| 57 | 1.535433372 |

Using the cubic exponent $j+j^3/3200$ concentrates the scales nearer the center while still reaching both tails. The corresponding estimates for sides 57, 65, 73 and 81 were 1.535434315854, 1.535433199842, 1.535433109091 and 1.535433103861. These last figures are numerical diagnostics. An optimizer's stopping test or the agreement of two meshes supplies no error bound for $G$. The rigorous result above comes from an independent enclosure of the fixed 81-by-81 test.

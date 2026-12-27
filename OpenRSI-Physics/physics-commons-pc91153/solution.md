# A spectral gap at the reactor trough

**Yohtaro Soga**  
Independent researcher

## 1. Limit and normalization

For [PC-91153, proposal #10057](https://github.com/OpenRSI-Foundation/physics-commons/issues/10057) use $a=7/10$, $b=3/10$, $R=65/2$, $\eta=h^3$ and
$$
 p_s(x)=|(1-\eta)(a+b e^{i(\pi+x)})+
                 \eta e^{i(b+sR)(\pi+x)}|^2,\qquad s=\pm1.
$$
For each sign choose a separate real map on $[-1,1]$ with $g_s(0)=0$, $g_s'(0)=1$, $\operatorname{Lip}g_s'\le1/20$. Write
$F=p_-\circ g_- - p_+\circ g_+$ on that interval and zero outside. Denote by $D_\sigma$ the minimum of $\|G_\sigma*F\|_2$ for a centered Gaussian density of fixed standard deviation $\sigma>0$. This uses unit nominal density with no extra factor or normalization. Compactness in $C^1$, injectivity of Gaussian convolution and the nonzero difference at zero ensure a positive minimum.

Set
$$
 A=4(a-b)\sin(\pi b),\qquad \lambda=2ab,\qquad B=1/10 .
$$
Use angular frequency, $\widehat f(\xi)=\int e^{-it\xi} f(t)\,dt$. Define $K_*$ as the supremum of $K\ge0$ for which some real function $w$ on the line satisfies
$$
 w(0)=w'(0)=0,\quad \operatorname{Lip} w'\le B,\qquad
 U(t)=A+\lambda t w(t),\qquad
 \widehat U=0\ \text{on }(-K,K).
 \tag{1}
$$
The gap is distributional. Equivalently $U$ pairs to zero with all inverse transforms of smooth tests supported compactly inside the gap. Reflection and averaging allow $U$ even, $w$ odd.

**Theorem.** The answer, in particular for $\sigma=1/10$, is
$$
 \lim_{\eta\downarrow0}\frac{\eta^{1/3}\log(1/D_\sigma(\eta))}
                            {\log(1/\eta)}=\frac{K_*}{6}.
 \tag{2}
$$
The constant is positive and finite. Section 6 gives a convergent enclosure method using only (1).

Zhang and Cui's [fixed note for #10057](https://github.com/DelicateNorman/reactor-trough/blob/08d6e07fe07ec20c9575fc8bacca2da9a89b829c/proof.md) already gives the order, width independence of the two limiting bounds, a moment obstruction, an oscillatory construction and two-node interpolation through the trough. We use their Gaussian identity and the idea of matching value and slope at two sites. The new steps here are a necessary line gap, approximation of every subcritical gap by regular profiles with strict curvature slack, and a converse realizing them on the full interval using both fits. The second matching site is a stationary point of the *average* spectrum.

## 2. Necessity of the line gap

Write $q=e^{-x^2/(4\sigma^2)}$. The identity in §5 of the fixed note follows by integrating the product of two translated Gaussians and expanding the cross exponential on a compact square:
$$
 \|G_\sigma*F\|_2^2=\frac{1}{2\sqrt\pi\,\sigma}
 \sum_{j\ge0}\frac{|\int q x^j F\,dx|^2}{j!(2\sigma^2)^j}.
 \tag{3}
$$
Thus integration of $qF$ against a polynomial of degree at most $N$ and coefficient sum in absolute value $\le e^{O(N)}$ costs at most the norm times $\exp(\tfrac12 N\log N+O(N))$. Conversely, if the first $N$ weighted moments vanish, the tail of (3) for uniformly bounded spectra gives a norm $\le\exp(-\tfrac12 N\log N+O(N))$. At $N=\lfloor K/h\rfloor$, the leading exponent in absolute value, times $h/\log(1/\eta)$, tends to $K/6$.

Suppose the limsup in (2) exceeds $K/6$, $K>0$. Choose minimizers along a sequence with a fixed positive excess. On $|t|\le1/h$ put
$$
 w_h(t)=\frac{g_-(ht)-g_+(ht)}{h^2}.
$$
These functions obey the anchor and curvature bounds in (1). Along a subsequence they converge in $C^1$ on compact sets to $w$. At $\eta=0$, $p_0=a^2+b^2-\lambda\cos x$. The difference $\Delta_h=p_--p_+$ is $O(h^3)$ with all fixed derivatives and $\Delta_h(0)=A h^3(1-h^3)$. The mean value formula and $|g_s(x)-x|\le x^2/40$ give
$$
 h^{-3}F(ht)\longrightarrow A+\lambda t w(t),\qquad
 h^{-3}|F(ht)|\le C(1+|t|^3)
$$
locally uniformly for the limit and globally for the bound.

For a Schwartz function $V$ put
$$
 S_h V(y)=\sum_{j\in\mathbb Z}
 \left[V((y+2\pi j)/h)+V((\pi-y+2\pi j)/h)\right].
 \tag{4}
$$
It is invariant under $y\mapsto\pi-y$. Its Fourier coefficients are $h/(2\pi)$ times $\widehat V(mh)+(-1)^m\widehat V(-mh)$, at integers $m$. For $\widehat V$ supported compactly in $(-K,K)$ this is a trigonometric polynomial of degree $\le N$. The surviving basis functions $\cos(2j y)$ and $\sin((2j+1)y)$ are signed Chebyshev polynomials in $x=\sin y$ and have coefficient sums at most $3^{|m|}$ by the Chebyshev recurrence. Hence
$$
 h^{-4}\int_{-1}^1 q(x) F(x) S_h V(\arcsin x)\,dx\longrightarrow 0
$$
by (3) and the fixed excess. On $|y|\le\pi/2$ all images except $V(y/h)$ are uniformly $O_M(h^M)$ for every $M$. After $x=ht$, the main term is dominated by $C_M(1+|t|^3)(1+|t|)^{-M}$ because $|\arcsin x|\ge|x|$. It tends in integral to $\int U V$. This gives (1), proving the required upper inequality.

For finiteness, take a nonnegative Schwartz test of integral one with spectrum compactly inside $(-1,1)$, for instance the normalized square of a real inverse transform of a smooth bump of bandwidth $1/3$. Testing against $K V(Kt)$ gives
$A\le(\lambda B/2)K^{-3}\int |t|^3 V(t)\,dt$.
For positivity take an even real Schwartz function with spectrum in two pairs of bands away from zero, value $A$ and second derivative zero at zero. Two different positive carrier frequencies with the same even narrow envelope suffice by linear interpolation in the squared frequency. Its quotient $(U-A)/(\lambda t)$ has bounded second derivative, zero value and zero slope at zero. Dilation $U(t)\mapsto U(\alpha t)$ multiplies curvature by $\alpha^3$ and the gap by $\alpha$, so a small positive gap is feasible.

## 3. A strict regular approximation

For each $0<K<K_*$ we claim there is a real even Schwartz profile $U$ with gap **strictly larger** than $K$, $U(0)=A$, $U''(0)=0$, and
$$
 w=(U-A)/(\lambda t),\qquad \|w''\|_\infty<B.
 \tag{5}
$$
Start with an even feasible profile of larger gap, then dilate by $\alpha<1$ close to one for strict slack. Average $U(st)$ with a smooth probability density compactly supported sufficiently close to $s=1$, $s>0$. Each gap still contains a common larger interval and the quotient becomes an average of $s w(st)$, retaining strict slack. The result is smooth off zero. Indeed after taking logs of $|t|$ this is convolution with a smooth compact kernel. For every fixed $j$ the derivatives of $U-A$ are $O_j(|t|^{3-j})$ off zero by the growth bound and differentiation on the kernel.

First replace $w$ by $\chi(t) w(t)$ near zero, where $\chi$ is even, zero in a neighborhood of zero, one beyond $|t|=\epsilon$, between zero and one, and
$|t\chi'|+|t^2\chi''|\le\delta$. Such cutoffs follow by spreading the transition over a long interval of $\log |t|$. The extra curvature is $O(B\delta)$ since $|w'|\le B|t|$, $|w|\le Bt^2/2$. The change to $U$ is $O(\epsilon^4)$ in $L^1$. Next multiply the edited profile by $\rho(t/M)$, with $\rho$ smooth even compactly supported, one on $[-1,1]$, and with the same slow derivative bounds and range. For $M>1>\epsilon$ the quotient on the outer transition is
$\rho(t/M)w(t)+(\rho(t/M)-1)A/(\lambda t)$.
Its extra curvature is at most $O(B\delta)+O(M^{-3})$. Fix $\delta$ first so slack remains.

Restore the gap by subtracting the Fourier projection with smooth real even multiplier equal to one on a neighborhood of $[-K,K]$ and supported compactly inside the last common gap. This costs arbitrarily little in the uniform $C^3$ norm. For the inner edit use its $L^1$ bound. For the outer truncation, write the transform of the product with the unedited profile as the convolution of $\widehat U$ with $M\widehat\rho(M\cdot)/(2\pi)$. For frequencies in the multiplier support, the translated kernel can be cut off smoothly to zero at a fixed positive distance from the support of $\widehat U$, leaving it unchanged near that support. All Schwartz seminorms of this modified kernel are $O_L(M^{-L})$ for every $L$, uniformly there, by spectral separation. Temperedness proves the assertion by Fourier inversion on the compact multiplier support.

Restore value and second derivative by two fixed even Schwartz profiles supported in frequency away from the desired gap, using the same two-carrier construction as above. Coefficients tend to zero with the projection cost. The combined correction $E$ vanishes at zero, so
$(E(t)/t)''=\int_0^1 s^2 E'''(st)\,ds$.
Consequently slack survives, and the jets and parity give the desired anchor. This proves (5).

## 4. Exact vanishing moments and two moving contacts

Use the profile (5) and choose a spare interval of gap above $K$. On $|t|\le1/h$, put $x=ht=\sin y$, $|y|\le\pi/2$. For a Schwartz function $V$ with the same spare gap define
$$
 T_h V(t)=q(x)^{-1}\cos^{15}(y) S_h V(y).
 \tag{6}
$$
Against any polynomial $P$ of degree $<N=\lfloor K/h\rfloor$, integration of $q(x)T_h V(x/h)P(x)$ on $[-1,1]$ gives zero for small $h$. Indeed reflection doubles the integral to a period integral against $\cos^{16}y\,P(\sin y)$, of degree at most $N+15$, below every nonzero frequency of $S_h V$. Here and below "spare gap" means vanishing on $(-K-\gamma,K+\gamma)$ for some fixed $\gamma>0$.

On compact sets $T_hV\to V$ in $C^4$, and for $0\le j\le4$,
$$
 |\partial_t^j T_h V(t)|\le C_{j,M}(1+|t|)^{-M}
 \quad (|t|\le 1/h)
$$
for every $M$. Each differentiation of the angular factors by $h(\cos y)^{-1}\partial_y$ costs at most two cosine powers, and a differentiated image costs at most one $h^{-1}$ per derivative, compensated by the outside $h$. The main and other image bounds follow as in §2, also for derivatives. The remaining positive powers give continuous extensions at both ends. The constants for the smooth Gaussian weight may depend on the fixed width.

To use both curvature budgets write
$$
 \Phi_h(x,d)=p_-(x+d/2)-p_+(x-d/2),\quad
 L_h^0(x)=\partial_d\Phi_h(x,0)=\tfrac12(p_-'+p_+')(x).
$$
Here $L_h^0=\lambda\sin x+O(h^3)$ in each fixed smooth norm. It is strictly increasing on $[-1,1]$ for small $h$, with unique zero $x_*=O(h^3)$, different from zero since
$$
 L_h^0(0)=-2h^3(1-h^3)R(a-b)\cos(\pi b).
$$
Write $\tau=x_*/h$. We will take
$$
 H_h=T_h U+\sum_{j=1}^4 c_{h,j} T_h V_j,\qquad
 N_h(t)=H_h(t)-\Delta_h(ht)/h^3,
 \tag{7}
$$
so that $N_h$ has double zeros at $0,\tau$. The four fixed real Schwartz functions $V_j$ have spare gaps and span the jets of orders zero to three at zero. For example take two distinct positive frequencies above the gap and multiply their sines and cosines by a common real even Schwartz envelope of value one and sufficiently narrow compact spectrum. The two parity blocks are invertible by distinct squares and nonzero frequencies.

Use as rows the divided differences at the successive prefixes of $(0,0,\tau,\tau)$ including the length-one prefix. Vanishing of all four is equivalent to double contact by Hermite interpolation. They converge on these columns to the four jets divided by the corresponding factorials, by the integral formula for divided differences and local $C^4$ convergence. The uncorrected differences tend to zero since $\Delta_h(ht)/h^3$ tends locally in $C^4$ to $A$ and $U-A$ has zero jets through order three by parity and (5). Therefore $c_{h,j}=o(1)$. This explains the use of even profiles. The correction itself need not be even.

## 5. Realizing the residual by actual calibrations

Taylor expansion, exact with smooth coefficients, gives
$$
 \Phi_h(x,d)=\Delta_h(x)+d L_h^0(x)
      +h^3 d^2 P_h(x)+d^3 Q_h(x,d).
$$
Indeed the quadratic coefficient is $\Delta_h''(x)/8$. All fixed derivatives of $P_h,Q_h$ are uniformly bounded on $|x|,|d|\le1$. Put
$$
 L_h(t)=\frac{L_h^0(ht)}{h(t-\tau)},\quad
 J_h(t)=\frac{N_h(t)}{(t-\tau)^2}.
$$
The quotients have removable singularities. The first is a mean of $(L_h^0)'$ so is bounded below by a fixed positive constant and has bounded derivatives through order two. The second tends locally in $C^2$ to $(U-A)/t^2$ by
$$
 J_h(t)=\int_0^1(1-s)N_h''(\tau+s(t-\tau))\,ds.
$$
In addition $|\partial_t^j J_h|\le C(1+|t|)^{-2}$ for $j\le2$, since away from the origin one can differentiate the quotient directly and $N_h$ and its derivatives through order four are uniformly bounded.

Seek $d=h^2(t-\tau)v$. Dividing $\Phi_h(ht,d)=h^3 H_h(t)$ after subtraction of the baseline by $h^3(t-\tau)^2$ gives
$$
 J_h(t)=L_h(t)v+h^4 v^2 P_h(ht)
       +h^3(t-\tau)v^3 Q_h(ht,h^2(t-\tau)v).
 \tag{8}
$$
On each fixed bounded $v$ interval the last two terms are $O(h^2)$ with all mixed derivatives through order two, uniformly up to $|t|=1/h$. Choose a fixed symmetric interval with radius greater than $1+2\sup|J_h|/\inf L_h$. For small $h$ the right side brackets $J_h$ and has derivative in $v$ bounded below by $\inf L_h/2$, so gives a unique solution there, $C^2$ up to the ends. Its value and first two derivatives are $O((1+|t|)^{-2})$. For the value compare at $v=0$. For each successive derivative differentiate (8); pure $t$ derivatives of the right side at fixed $v$ carry a factor $v$ and all other inhomogeneous terms contain at least one lower derivative of $v$.

Since $L_h\to\lambda$ in local $C^2$, equation (8) and its first two derivatives imply
$$
 z_h=(t-\tau)v(t)\longrightarrow (U-A)/(\lambda t)=w
$$
in local $C^2$. Moreover $|z_h''|\le C/(1+|t|)$ uniformly. Thus (5) gives $\sup|z_h''|<B$ on the whole interval for small $h$. As $\tau\ne0$, double contact of $N_h$ at zero gives $J_h(0)=J_h'(0)=0$, hence $v(0)=v'(0)=0$. Consequently
$$
 g_\pm(x)=x\mp\tfrac12 h^2 z_h(x/h)
$$
are admissible, with the required anchor and half the curvature bound each. The equation extends through $t=\tau$ by continuity. Their residual is exactly $h^3 H_h(x/h)$ on the interval. Equations (6) and (3) now give a liminf at least $K/6$. Letting $K$ increase to $K_*$ proves (2).

## 6. Enclosing the constant without resolving small mixing angles

Here are two one-sided searches at any positive rational $K$. They need only guaranteed termination on their respective strict sides.

* **Lower certificate.** Enumerate real even spectra made from finite rational linear combinations of symmetrized rational translates and positive rational dilates of a fixed smooth bump supported on $[-1,1]$, all bands at a positive distance from $[-K,K]$. Use for example the bump $\exp(-1/(1-x^2))$ inside, zero outside. Correct the value and second derivative at zero of the inverse transform with two additional bands of equal width and distinct positive centers as in §2, using exact real coefficients defined by the two-by-two system. Its determinant is nonzero by normalization and the difference of squared centers. Check strict (5) by increasing precision and interval subdivision. At zero and on a compact interval one can integrate $s^2 U'''(st)/\lambda$ in $s\in[0,1]$. At infinity use
$$
 |\lambda w''(t)|\le
 \|U''\|_\infty/|t|+2\|U'\|_\infty/t^2+
 2(\|U\|_\infty+A)/|t|^3
$$
with spectral absolute integrals bounding the norms. For $K<K_*$ a certificate exists. Truncate the spectrum from §3 at large frequency and approximate it in $L^1((1+|\xi|^3)d\xi)$ by such sums, first by a narrow mollifier and then Riemann sums. The two correcting coefficients can be arbitrarily small and the inverse transforms converge uniformly through three derivatives, enough by the divided quotient formula in §3.

* **Upper certificate.** By evenness it suffices to use real even tests $V$ with smooth spectra supported compactly in the gap. For $s\ge0$ put
$$
 J_V(s)=\int_s^\infty t(t-s)V(t)\,dt .
$$
There is a profile (1) if and only if every such test satisfies
$$
 A\left|\int_{\mathbb R} V(t)\,dt\right|
             \le 2\lambda B\int_0^\infty |J_V(s)|\,ds .
 \tag{9}
$$
Indeed on the positive half-line write $w(t)=\int_0^t(t-s)f(s)\,ds$, with $|f|\le B$ almost everywhere, extending $w$ oddly. This gives exactly the odd anchored class. Pairing $U$ against $V$ now gives $A\int V+2\lambda\int_0^\infty fJ_V$ by absolute convergence. For any finite list of tests, the possible vectors of the second terms constitute a compact convex symmetric set: the $L^\infty$ ball is weak-star compact and $J_V$ is integrable. If the required vector is absent, finite-dimensional separation gives a real linear combination of the tests violating (9), since the maximum over $f$ is attained by a signed multiple of $\operatorname{sgn}J_V$. Conversely, if every finite list is feasible, weak-star compactness gives simultaneous feasibility. This proves (9).

For $K>K_*$ enumerate symmetrized rational bump sums in frequency strictly inside the gap as above. A strict violation survives approximation by such tests. Indeed one can approximate each compactly supported smooth spectrum within a common compact subinterval through eight derivatives by mollification and Riemann sums. The resulting tests converge with weight $1+|t|^8$, which suffices since $\int_0^\infty |J_V|\le\frac12\int_0^\infty t^3 |V|$. The same estimate applied to the deleted tail of $V$ controls truncation of the nested integral. Thus a violation can be certified by compact interval quadrature and explicit tails.

All tail bounds here can use integration by parts eight times in frequency for the test and its derivative, together with the direct absolute integral on $[-1,1]$ in time. The bump and its fixed derivatives have effective uniform bounds and quadrature: differentiating gives polynomials in $x$ and $r=1/(1-x^2)$ times $e^{-r}$; bound $r^j e^{-r}$ by $j!$, or by $2^j j! e^{-r/2}$ near the ends. Hence rational outward bounds with vanishing errors for the finite integrals are available. Interleave all searches and rational $K$, retaining the largest certified lower and smallest upper endpoints. Their difference tends to zero even if a test at exact equality runs forever. Divide by six. This is an existence and termination result for an enclosure algorithm, with no efficiency assertion.

## 7. Concrete size and a second algorithm

The [companion enclosure](proof.md) proves
$$
             0.086973699 < K_*/6 < 0.087058923 .
$$
It uses a periodic spline and a dual test sharing the same grid. The [second algorithm](convergence.md) gives explicit finite norm problems with relative enclosure width of order $1/n$. The two numerical appendices have their own notation and equation numbers. The identification (2) and the algorithm in §6 are independent of the numerical data.

For physical context, see [Qian et al.](https://arxiv.org/abs/1208.1551) and [Capozzi, Lisi and Marrone](https://arxiv.org/abs/1508.01392). For related moment techniques see [Wu and Yang](https://arxiv.org/abs/1807.07237). As in the proposal, the statement concerns the stipulated nominal density and calibrations. It does not give an experimental sensitivity forecast.

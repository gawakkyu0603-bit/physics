# Spatial fluctuations and critical energy for first-contact charging

## 1. The two fields

[Zhang and Cui's PC-91137](https://github.com/OpenRSI-Foundation/physics-commons/issues/10034) asks about the *total* surviving charge and finitely many orientation modes. [Qian's earlier submission 10628](https://github.com/OpenRSI-Foundation/physics-commons/issues/10628) already claims the full proposed joint limit. We credit that result to the earlier submission. This supplement studies the spatial fluctuations, including the effect of the smallest caps on the limiting energy. It uses the notation and estimates of [the accompanying one-cap martingale proof](solution.md), §§1–5. Section 6 of that proof can also be recovered as the constant test of our argument.

The first spatial fluctuation is larger than the total-charge fluctuation. It records the excess of observations in different directions. After removing this imbalance locally, one can see the next term. The new quadratic contribution includes products of different orientation modes, and the independent noise has a spatial covariance.

Use probability area $\sigma$ on $S^2$. Take stationary contacts $X_i$ with transition $P=\exp(\kappa h\Delta)$ and let $A_i(x)$ indicate that $x$ is still uncovered after $i$ caps of chordal radius $2h$. Write $m=h^2$, $t_i=im$ and, at the grid points, set
$$
 D_h(t_i)=h^{3/2}\sum_{a=1}^i(\delta_{X_a}-\sigma),\qquad
 U_h(t_i)=h^{-1/2}e^{t_i}(A_i-\mathbb EA_i),\qquad
 V_h^{(2)}(t_i)=\frac{U_h(t_i)+D_h(t_i)}{\sqrt h}.                  \tag{20}
$$
Identify a function with its density against $\sigma$. Another version $\widetilde V_h^{(2)}$ replaces $D_h$ by $\mathcal C D_h$ where $\mathcal C$ averages over a cap. Thus the added term in $\widetilde V_h^{(2)}$ is the centered **number of hits** at each surface element divided by $h$. Interpolate the fields linearly on $[0,T]$. Here $\kappa,T>0$ are fixed.

For the nonconstant orthonormal harmonics $\phi_j$ with eigenvalues $\lambda_j$ put
$$
 G_t=\sum_{j\ge1}\gamma_j B_j(t)\phi_j,\qquad
 \gamma_j=\sqrt{2/(\kappa\lambda_j)} .
$$
This is Brownian motion with mean-zero free-field covariance $(2/\kappa)(-\Delta)^{-1}$. Independently let $\mathcal W$ be spatial white noise evolving as Brownian motion, with independent standard Brownian coefficients on the whole harmonic basis including $\phi_0=1$. Write
$$
 L(x)=\big(2\arccos(x/2)-x\sqrt{1-x^2/4}\big)/\pi,\quad
 H(t)=2\int_0^2 x(e^{tL(x)}-1-tL(x))\,dx .
$$
Define $:G_t^2:$ by squaring $G_t$ truncated at degree $b$, subtracting its pointwise expectation and passing to the limit as $b\to\infty$. The convergence used here is proved below.

**Spatial limit.** Jointly in the uniform path topology,
$$
 \big(D_h,U_h,V_h^{(2)},\widetilde V_h^{(2)}\big)
 \Longrightarrow
 \big(G,-G,\mathcal V,\mathcal V\big),\qquad
 \mathcal V(t)=\mathcal W(H(t))+\tfrac12:G_t^2:.                    \tag{21}
$$
Use $H^{-s}$ with $s>1$ for the first, third and fourth coordinates and $H^{-s}$ with $s>1/2$ for the second. All four exponents are sharp. The norm convention is
$$
 \|f\|_{-s}^2=\sum_{\ell\ge0}(1+\ell(\ell+1))^{-s}
           \|\Pi_\ell f\|_2^2,
$$
where $\Pi_\ell$ extracts degree $\ell$. At the endpoint for $U_h$ there is an additional joint limit in $C([0,T]^2)$,
$$
 \boxed{\ \langle U_h(v),U_h(t)\rangle_{-1/2}
 \Longrightarrow \langle G_v,G_t\rangle_{-1/2}
       +2\int_0^2\big(e^{(v\wedge t)L(x)}-1\big)\,dx.\ }             \tag{22}
$$
The extra deterministic term comes from caps at vanishing spatial distances. It rules out tightness in $H^{-1/2}$, even at one positive time, although the limiting $G_t$ itself belongs to that space.

There is an exact weighted version. In a harmonic Hilbert norm with positive weights $w_\ell$ in place of $(1+\ell(\ell+1))^{-s}$ the conditions are

* $\sum_\ell (2\ell+1)w_\ell<\infty$ for $D_h$ or either second-order field,
* $\ell w_\ell\to0$ for $U_h$ if the weights are nonincreasing,
* $\sum_{\ell\ge1}(2\ell+1)\ell(\ell+1)w_\ell<\infty$ for the full raw orientation process $\sqrt{\kappa/2}(-\Delta)^{1/2}D_h$, whose limit has coefficients $B_j$ for $j\ge1$.

These conditions characterize convergence in the corresponding path spaces. The last threshold is $s>2$ because the data at the first step already include a differentiated point mass. The first contact and the limiting fields impose distinct restrictions.

Testing (20) against $1$ gives exactly the original $Y_h$ in both second-order coordinates. Orthogonality reduces the quadratic term to $\sum_j(B_j(t)^2-t)/(\kappa\lambda_j)$ there. Testing against a nonconstant $g$ introduces coefficients $\langle g,\phi_j\phi_k\rangle$ with $j\ne k$.

## 2. A compensated martingale

We use the accompanying proof's $F_i=\rho^{-i}A_i$, $p_j=e^{-\kappa h\lambda_j}$, $R=R_{1-\rho}$, $R_0$, $K$, $\mathcal D_i$ and $S_{i,j}$. In particular $R$ vanishes on constants and has multiplier $r_j=p_j/(\rho-p_j)$ in positive degrees, and $K$ is the weighted cap average with multiplier $\tau_j$. The logarithmic factor in that proof is denoted here by $d_h=1+|\log h|$. Equation (3) and its projection estimate give
$$
 e^{t_i}\rho^i=1+O(hd_h),\qquad \mathbb EF_i=1+O(h^2)
$$
uniformly in the time interval. All maximal estimates on a grid include its final interpolation node. We also use
$$
 |\tau_j-1|\le C\big(hd_h+\min(1,h^2\lambda_j)\big).
$$
Indeed the kernel correction to the ordinary cap average costs $O(hd_h)$ in operator norm by its row and column bounds. For that ordinary average use the addition formula and $1-P_\ell(\cos\theta)\le\lambda_j\theta^2/2$ for the Legendre polynomial $P_\ell$. The latter follows by summing squared harmonic differences along a geodesic using the gradient addition formula.

It suffices first to treat
$$
 B_i(g)=h^{-1}\langle F_i-1,g\rangle
          +h\sum_{a=1}^i(g(X_a)-\bar g),\qquad
 \bar g=\int g\,d\sigma.                                             \tag{23}
$$
We use finite harmonic polynomials $g$. In uniform estimates we also take $g$ to be the vector of all harmonics of one degree $\ell$, divided by $\sqrt{d_\ell}$ where $d_\ell=2\ell+1$. Then $|g(x)|=1$. A bound in maximal $L^2$ for such a vector means a bound for the expectation of the maximum of its squared Euclidean norm.

For $f_a=g(F_{a-1}-1)$ define martingales
$$
 N_i(g)=-\frac h\rho\sum_{a=1}^i\mathcal D_a K f_a,\qquad
 Q_i(g)=-\frac h\rho\sum_{a=1}^i\mathcal D_a RK f_a.
$$
Apply (7)–(8) of the accompanying proof, using the exact Poisson sum
$$
 \sum_{a=1}^i(g(X_a)-\bar g)
 =\sum_{a=1}^i\mathcal D_a(I+R_0)g-R_0g(X_i)+R_0g(X_0).
$$
This gives
$$
\begin{aligned}
 B_i(g)&=N_i(g)+Q_i(g)+h\sum_{a=1}^i\mathcal D_a Jg\\
 &\quad+h(RK-R_0)g(X_i)-h(RK-R_0)g(X_0)
          +hRK(g(F_i-1))(X_i),\\
 J&=(I+R_0)-\rho^{-1}(I+R)K .                                       \tag{24}
\end{aligned}
$$
In particular the differential of the linear occupation term and the extra boundary terms come from the same identity.

Each term in (24) after $Q_i$ vanishes in maximal $L^2$ for fixed $g$ and is uniformly bounded there for normalized harmonic blocks. To check the first two corrections, the nonconstant multipliers satisfy
$$
 J_j=(1-p_j)^{-1}-\tau_j/(\rho-p_j),\qquad
 |J_j|\le C(1+d_h/\lambda_j),\qquad
 (RK-R_0)_j=-p_jJ_j.
$$
Indeed $\rho-p_j\ge (1-p_j)/2$ and $1-p_j\asymp\min(h\lambda_j,1)$. The eigenvalue shift in $J_j$ costs at most $Ch^2/(1-p_j)^2$. The martingale square bound is $C(1-p_j^2)J_j^2$ by stationarity and Doob's inequality. This is bounded, and tends to zero at fixed degree since $h d_h^2\to0$. The boundary cost at this degree is at most $2h|J_j|$. Constants give zero in both cases.

For the final term, the squared row norm of the kernel of $hRK$ at degrees above $b$ is at most $C\sum_{\ell(j)>b}\lambda_j^{-2}$ by addition, as in the endpoint estimate of the accompanying proof. The vector $g(F_i-1)$ has bounded spatial $L^2$ norm. Each fixed coefficient tends to zero in maximal $L^2$ for fixed $g$ by (15), since the product of two harmonics is a finite harmonic polynomial. For its constant component use
$$
 \mathbb E\max_i|\langle F_i-1,1\rangle|^2=o(h).                       \tag{25}
$$
For a direct verification of (25), equation (4) and the small intersection set first give $\sup_i\mathbb E\| \langle F_i-1,1\rangle\|^2=O(hd_h)$. A stronger maximal estimate follows from (7)–(8) with $g=1$. Its endpoint is deterministically $O(hd_h)$ by the return kernel bound. The local martingale costs $O(h^2)$ in squared maximal norm. The return martingale has squared maximal norm bounded by $Ch^2$ by the estimate in §3 below, which uses only single-time bounds. This proves (25) without using the conclusion of the spatial limit.

## 3. A bound uniform in the spatial degree

The essential estimate is
$$
 \mathbb E\max_i\|\Pi_\ell B_i\|_2^2\le C d_\ell,                      \tag{26}
$$
where $B_i$ is the distribution defined by (23). The local martingale $N_i(g)$ is bounded in maximal $L^2$ for any vector $g$ with $|g|\le1$, by boundedness of $K$ on bounded functions and orthogonality in time. We prove the same for $Q_i(g)$ and a limit for its tail when $g$ is fixed.

First the proof of (5) gives, for every real $f\in L^2$,
$$
 \mathbb E|\langle F_i-1,f\rangle|^2
 \le C h\sum_{k\ge1}\frac{|\langle f,\phi_k\rangle|^2}{\lambda_k}
       +C h^2d_h^2\|f\|_2^2.                                        \tag{27}
$$
Indeed for disjoint caps the kernel is $2im^2\mathcal C R_0\mathcal C$ up to a uniformly $O(h^2d_h^2)$ error, including the $O(h^2)$ mean correction. The remaining bounded kernel on intersecting caps costs $O(h^2)$ in operator norm. This gives (27) also for tests with nonzero mean.

Remove the most recent contacts in the return term by replacing $F_{a-1}$ by $F_{l(a)}$, with $l(a)=(a-1-\lceil h^{-1}\rceil)_+$. The innovation before multiplication by $-h/\rho$ changes by $o(1)$ in $L^2$, uniformly at each step and uniformly for $|g|\le1$. Indeed in (9) one can take vector norms under the integrals. The same scalar majorant applies to the short sum and the same gradient bound to the long sum. The Hilbert-valued conditional mean minimizes mean squared distance. For any fixed finite truncation of $R$, the same replacement is permissible because the discarded field has spatial $L^1$ norm $O(h)$, each fixed $r_j$ is $O(1/h)$ and the variance of $\mathcal D_a\phi_j$ is $O_j(h)$. Thus both the full and the tail martingales change by $o(1)$ in maximal $L^2$ for a fixed cutoff.

For the retained field apply (11), (17) and (27) to $g_c\phi_j$, summing over the components $g_c$. The expected squared return innovation, restricted to $\ell(j)>b$ and before the factor $-h/\rho$, is bounded by
$$
 C\sum_{\ell(j)>b,\ k\ge1,c}
   \frac{|a^c_{jk}|^2}{\lambda_j\lambda_k}+Ch d_h^3,\qquad
 a^c_{jk}=\int g_c\phi_j\phi_k\,d\sigma .                             \tag{28}
$$
The error uses $\sum_c\|g_c\phi_j\|_2^2\le1$ and $\sum_{j\ge1}p_j/\lambda_j=O(d_h)$. The full double sum is at most one. In fact, use $2/(\lambda_j\lambda_k)\le\lambda_j^{-2}+\lambda_k^{-2}$ and symmetry, followed by Bessel's inequality in $k$, then $\sum_j\lambda_j^{-2}=1$. Hence the series tail tends to zero for each fixed $g$. The full bound works uniformly for every normalized degree block. Summing scaled variances and applying Doob's inequality proves the assertions about $Q_i(g)$, and together with (24) yields (26).

Here are the consequences in the original normalizations. At degree $\ell\ge1$ the Poisson sum of §2 and the addition formula give
$$
 \mathbb E\sup_{t\le T}\|\Pi_\ell D_h(t)\|_2^2
 \le C d_\ell\big(h+\lambda_\ell^{-1}\big),\qquad
 \lambda_\ell=\ell(\ell+1).                                        \tag{29}
$$
In detail the martingale square costs $C d_\ell h(1+p_\ell)/(1-p_\ell)$, and the endpoint square costs $C d_\ell h^3 p_\ell^2/(1-p_\ell)^2$. In (29) and below $p_\ell$ refers to degree when $\ell$ is the index.

Put $c_i=e^{t_i}\rho^i$. Then
$$
 V_h^{(2)}(t_i)=c_iB_i+(1-c_i)D_h(t_i)/\sqrt h
              +c_i(1-\mathbb EF_i)/h .
$$
By (26)–(29) the difference from $B_i$ vanishes in maximal $L^2$ at fixed degree. All terms have squared maximal norm at most $C d_\ell$ in degree $\ell$. The same conclusions hold with cap averaging, since the multiplier $\mu_\ell$ of $\mathcal C$ satisfies $|\mu_\ell-1|\le C\min(1,h^2\lambda_\ell)$ and
$$
 |\mu_\ell-1|^2(1+1/(h\lambda_\ell))
$$
is uniformly bounded and tends to zero at fixed positive degree. Interpolation preserves the maximal bounds. Finally $U_h=\sqrt h V_h^{(2)}-D_h$ gives
$$
 \mathbb E\sup_{t\le T}\|\Pi_\ell U_h(t)\|_2^2
 \le C d_\ell\big(h+(1+\lambda_\ell)^{-1}\big).                       \tag{30}
$$
At degree zero one may use the smaller bound $Ch$.

## 4. Joint identification of the two scales

For finitely many fixed test harmonics $g$, the local martingales $N_i(g)$ in (24) have joint limit $\mathcal W(H(t))(g)$ together with the fixed $S_j$ converging to the independent $B_j$. We detail the changes to §4 of the accompanying proof. By (9) replace the old indicators as in §3, and write $A=KF_{l(a)}$. On the support of the cap kernel $|g(y)-g(x)|=O_g(h)$. Thus
$$
 K(g(F_{l(a)}-1))(x)=g(x)(A(x)-1)+O_g(hd_h).
$$
For $z=X_{a-1}$, (10) and (12)–(13) give in $L^1$ uniformly per step
$$
 \begin{aligned}
 P[g(A-1)](z)&=o(1),\\
 P[gg'(A-1)^2](z)&=(c(t_{l(a)})-1)P[gg'](z)+o(1),\\
 P\left[g(A-1)
      \frac{\phi_j-p_j\phi_j(z)}{\sqrt{1-p_j^2}}\right](z)&=o(1).
 \end{aligned}                                                       \tag{31}
$$
Here $g'$ denotes another test, $c(t)=1+H'(t)$, and multiplication by a bounded fixed test preserves the density and total variation bounds for the measures used there. In the third line the contribution of the mean of $A-1$ is $o(1)$ by (12). Cumulative covariances follow by summing after multiplication by $h^2/\rho^2$ or $-h^2/\rho$. The centered part of $P[gg'](X_{a-1})$ averages out in the second line, even with the deterministic bounded weights $H'(t_{l(a)})$. Indeed the spectral variance estimate is still $O(h)$ by bounding absolute covariances at lag $k$ by $Ce^{-2\kappa hk}$. This gives the bracket $H(t)\langle g,g'\rangle$, uniformly by bounded increments. The mixed brackets vanish. The same jump and conditional variance bounds as in §4 there give the joint functional limit.

Now use (15) and (25). For each fixed harmonic polynomial $f$,
$$
 h^{-1/2}\langle F_i-1,f\rangle
 =-\sum_{k\ge1}\gamma_k\langle f,\phi_k\rangle S_{i,k}+o(1)            \tag{32}
$$
in maximal $L^2$, with a finite sum. At cutoff $b$ the return martingale $Q_i(g)$ has increments
$$
 -\sum_{\ell(j)\le b,\ j\ge1}
   \frac{\sqrt{h(1-p_j^2)}\,r_j\tau_j}{\rho}
    \frac{\langle F_{i-1}-1,g\phi_j\rangle}{\sqrt h}\Delta S_{i,j}.
$$
The first factor in each summand tends to $\gamma_j$. By (32) and the fixed-mode conditional variance bound $Ch^2$, the truncated process therefore differs in maximal $L^2$ by $o(1)$ from
$$
 \sum_{\ell(j)\le b,\ j\ge1,\ k\ge1}
       \gamma_j\gamma_k a_{jk}\sum_{a=1}^i S_{a-1,k}\Delta S_{a,j},
 \qquad a_{jk}=\int g\phi_j\phi_k\,d\sigma .                          \tag{33}
$$
For fixed $g$ and $b$, only finitely many $k$ occur.

To justify passage to the stochastic integrals, replace $S_{a-1,k}$ by its value at the preceding endpoint of a deterministic time partition of mesh $\eta$, rounded down to the grid. Use intervals of steps after one rounded endpoint up to and including the next. Each resulting maximal squared error is at most $C(\eta+h^2)$ by Doob's inequality, the conditional variance bound and the second moment of the increments of $S_k$. With this replacement the sum is a continuous path functional in the limit at fixed partition, since all limiting paths are continuous. The analogous Brownian integrals have maximal squared approximation error $C\eta$ by the same argument. Thus (33) converges jointly with the local terms and fixed orientations to the corresponding sum of $\int_0^t B_k\,dB_j$.

By the Brownian integral isometry the terminal mean square of a sum of these integrals with deterministic coefficients is $T^2/2$ times the sum of their squares. The series is square summable by (28). Consequently both the one-sided truncation in (33) and a symmetric degree truncation have the same limit in maximal $L^2$. For the symmetric one, the product rule gives precisely
$$
 \tfrac12\sum_{j,k}\gamma_j\gamma_k a_{jk}
       (B_j(t)B_k(t)-t\,1_{\{j=k\}}).
$$
This proves the claimed Wick interpretation, including the interactions between distinct modes. Its maximal mean square for normalized degree blocks is bounded by a constant independent of the output degree, by (28) and Doob's inequality. The same arguments prove convergence of the centered square truncations in $L^2$ of the uniform path norm in every Hilbert space with $\sum d_\ell w_\ell<\infty$, by summing the block bounds. The term $\mathcal W(H(t))$ exists in those spaces by the same trace estimate.

Equation (28) removes the prelimit cutoff after the fixed-cutoff passage. This proves all finite harmonic projections of (21) jointly, using (15) for $D_h$ and (20) for $U_h$. The bounds (26)–(29) allow removal of the output projection for $D_h$ and both versions of the second-order field in the indicated trace classes. They also suffice for the orientation process with the additional factor $\lambda_\ell$. These passages use the expected squared supremum of the omitted tail and bounded Lipschitz testing.

## 5. The spatial energy at critical regularity

A first bound comes from (30) for $\ell\le h^{-1}$ and the deterministic estimate $\sup_t\|U_h(t)\|_2^2\le C/h$ for higher degrees. It gives
$$
 \mathbb E\sup_t\|U_h(t)\|_{-1/2}^2\le C .                            \tag{34}
$$
Indeed $(2\ell+1)/\sqrt{1+\lambda_\ell}$ is bounded, and on higher degrees the weight itself is at most $h$. Hence for $\ell w_\ell\to0$ the uniform tail in the weighted norm is small. This proves the remaining convergence in (21). The limit $G$ has continuous paths in $H^{-1/2}$ by its trace there and Doob's inequality.

We now compute how much of (34) survives in arbitrarily high degrees. Use the weights $(\ell+1/2)^{-1}$ temporarily. For fixed $R>0$ the multiplier
$$
 a_{h,R}(\ell)=\frac{1-e^{-2hR(\ell+1/2)}}{\ell+1/2}
$$
has the positive kernel, with $d=|x-y|$ the chordal distance,
$$
 K_{h,R}(x,y)=\frac2d-\frac2{\sqrt{d^2+4\sinh^2(hR)}} .               \tag{35}
$$
Indeed the addition formula and the generating function
$\sum_{\ell\ge0}q^\ell P_\ell(z)=(1-2qz+q^2)^{-1/2}$
give the second kernel for $q=e^{-2hR}$ with prefactor $2\sqrt q$. Taking $q\uparrow1$ by domination by $2/d$ gives the first kernel. For fixed $x$ the chordal radius $d$ has density $d/2$ on $[0,2]$. The mass is $2(1-e^{-hR})\le2hR$. The positive operator and its kernel will carry the same symbol.

We claim, uniformly in the two times in probability,
$$
 \langle U_h(v),K_{h,R}U_h(t)\rangle
 \longrightarrow
 J_R(v\wedge t),\quad
 J_R(u)=2\int_0^2
 \left(1-\frac x{\sqrt{x^2+R^2}}\right)(e^{uL(x)}-1)\,dx .              \tag{36}
$$

Here is the required multi-time version of (4). For at most four survival indicators evaluated at possibly different grid times, split the steps at the observation counts. In a block of length $n_j$ let $K_j$ be the union of the caps still required to be avoided. Stationarity gives the joint probability as $\langle1,\prod_j T_{K_j}^{n_j}1\rangle$ with chronological product. The spectral projection bound in §2 of the accompanying proof gives
$\|T_K^n1-\rho_K^n1\|_2\le Ch$
uniformly. Telescoping from the right using the contractions bounds the total error by $Ch$. Thus the joint probability is
$$
 \exp\left(-\sum_j n_j\sigma(K_j)\right)+O(hd_h)                      \tag{37}
$$
by (3). This argument includes repeated points and times. Define $U_h^0(t_i)=\sqrt h U_h(t_i)$. In particular
$$
 \mathbb E[U_h^0(v,x)U_h^0(t,y)]
 =\exp\left((v\wedge t)\frac{\sigma(C_x\cap C_y)}m\right)-1+O(hd_h)
$$
on the grid. Also, the covariance of two such products, at pairs $(x,y)$ and $(x',y')$, is $O(hd_h)$ whenever all four cross distances between the pairs exceed $4h$. This follows by expanding the centering and using additivity of the block areas in (37). Without separation the covariance is bounded.

In (36) we integrate the product of the two $U_h^0$ against the positive measure $h^{-1}K_{h,R}(x,y)\,d\sigma(x)d\sigma(y)$. Its mass is at most $2R$ and its two marginals are constant multiples of $\sigma$. Two independent copies therefore give mass $O_R(h^2)$ to failure of the cross-distance condition. The variance of the integral is $O_R(hd_h+h^2)$. For its mean, the error contributes $O_R(hd_h)$ and the main integrand vanishes for $d>4h$. With $d=2hx$, the radial density becomes
$$
 2\left(1-\frac x{\sqrt{x^2+(\sinh(hR)/h)^2}}\right)\,dx.
$$
The overlap ratio tends to $L(x)$ as in (12), giving (36) at each time pair by dominated convergence.

For uniformity, removal of one cap changes $A_i$ in $L^1$ by at most $m$. Thus $U_h^0$ is uniformly bounded and is uniformly Lipschitz in time in $L^1$, also under interpolation. The marginal mass bounds give a deterministic Lipschitz bound depending only on $R,T$ for the left side of (36). A finite mesh gives uniform convergence in probability.

The complementary multiplier is $e^{-2hR(\ell+1/2)}/(\ell+1/2)$. By (30) the expectation of the uniform absolute contribution to the two-time inner product from degrees $\ell>b$ with that multiplier is at most
$$
 C\sum_{\ell>b}e^{-2hR\ell}(h+\ell^{-2})\le C(1/R+1/b),\qquad b\ge1. \tag{38}
$$
For finitely many degrees the complementary multiplier converges to $(\ell+1/2)^{-1}$. The finite projections already converge jointly by §4. Now send $b,R\to\infty$ and use the continuity of $G$ in the critical norm. The deterministic function $J_R$ converges uniformly to $2\int_0^2(e^{uL(x)}-1)\,dx$. This proves (22) with the temporary weights. The difference between the two weight systems is $O(\ell^{-3})$ at positive degree, so its contribution converges with the finite projections by (34) and the corresponding trace bound for $G$. This gives (22) as written.

## 6. Necessity of the weights

For $U_h$ suppose the weights are nonincreasing and $n w_n\ge c>0$ along a subsequence. Fix $t>0$ and set $h=M/n$ on this subsequence, for a large constant $M$. By (36) with $R=1$ the weighted energy with multiplier $a_{h,1}$ tends in probability to $J_1(t)>0$. The degrees above $n$ contribute at most $C/(nh)=C/M$ deterministically. Choose $M$ so that this is below $J_1(t)/4$. For any fixed $b$ the degrees up to $b$ contribute $o_{\mathbb P}(1)$ because $a_{h,1}\le 2h$. With probability tending to one, the energy in $b<\ell\le n$ in the proposed weights is therefore at least
$$
 \frac{w_n}{2h}\,\frac{J_1(t)}2\ \ge\ \frac{cJ_1(t)}{4M}.
$$
This contradicts tightness since compact sets have uniformly vanishing projection tails. Taking $w_\ell=(1+\lambda_\ell)^{-1/2}$ gives the critical obstruction.

For $D_h$ the first positive grid point is a multiple of $\delta_{X_1}-\sigma$, whose degree-$\ell$ squared norm for $\ell\ge1$ is exactly $d_\ell$. This proves necessity for $D_h$, and applying the derivative multiplier gives the orientation requirement.

For either second-order field the limiting independent white component already forces summable weights. Indeed at any $t>0$, condition on all $B_j$. For each finite projection the conditional expectation of the exponential of minus its squared weighted norm is bounded by
$$
 \prod_{\ell\le b}(1+2H(t)w_\ell)^{-d_\ell/2}
$$
by integrating shifted independent Gaussians. If the weight trace diverges, so does the sum of $d_\ell\log(1+2H(t)w_\ell)$, since $H(t)>0$. The bound tends to zero, excluding a finite norm almost surely. The finite projections determine the only possible path limit, so tightness in that space is impossible even for the version using ordinary hit counts.

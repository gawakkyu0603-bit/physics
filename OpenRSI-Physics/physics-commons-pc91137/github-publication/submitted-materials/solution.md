# Spatial fluctuations and critical energy for first-contact charging

The [spatial theorem](extension.md), including (20)–(22), is the new result. [Qingyun Qian, #10628](https://github.com/OpenRSI-Foundation/physics-commons/issues/10628) already reports a proof of the original finite-mode question. The alternate proof below was developed for that question and provides the notation and estimates for the spatial extension. See [the comparison](log.md).

# A joint path limit for first-contact charging with rotational memory

[PC-91137, issue 10034](https://github.com/OpenRSI-Foundation/physics-commons/issues/10034) asks about shrinking spherical caps at successive observations of rotational Brownian motion. **The proposed convergence holds**, with the same Brownian motions in the orientation coordinates and in the quadratic series.

## 1. Statement and method

Use probability area $\sigma$ on the unit two-sphere. Fix $\kappa,T>0$. Let $X_0$ be uniform and take transitions $P=\exp(\kappa h\Delta)$, with contacts at $X_i$ for $i\ge1$. Write $C_y$ for the cap of chordal radius $2h$ at $y$ and $m=h^2=\sigma(C_y)$. On the grid $t_i=im$ put
$$
 A_i(y)=\prod_{a=1}^i(1-1_{C_y}(X_a)),\qquad
 V_i=\int A_i\,d\sigma,\qquad
 Y_h(t_i)=e^{t_i}(V_i-\mathbb EV_i)/h.
$$
Let $\phi_j$ run through the nonconstant real orthonormal spherical harmonics for $\sigma$, with eigenvalues $\lambda_j$ of $-\Delta$. Set
$$
 Z_{h,j}(t_i)=\sqrt{\kappa\lambda_j/2}\ h^{3/2}\sum_{a=1}^i\phi_j(X_a).
$$
Use linear interpolation throughout. With $L(x)=(2\arccos(x/2)-x\sqrt{1-x^2/4})/\pi$ on $[0,2]$, define
$$
 H(t)=2\int_0^2 x\big(e^{tL(x)}-1-tL(x)\big)\,dx.
$$
For every finite set $J$, the limit in $C([0,T],\mathbb R^{1+|J|})$ is
$$
 (Y_h,(Z_{h,j})_{j\in J})
 \ \Longrightarrow\
 \left(W(H(t))+\frac1\kappa\sum_j\frac{B_j(t)^2-t}{\lambda_j},
           (B_j(t))_{j\in J}\right),
 \tag{1}
$$
where $W,B_1,B_2,\ldots$ are independent standard Brownian motions.

Zhang and Cui's [fixed proposal](https://github.com/DelicateNorman/contact-memory/blob/c0f9578abc8742d19994f1c24316611bda8dc7a1/proof.md) gives the candidate, the covariance and a conditional mean calculation. I use their avoidance operator and return kernel from §§5–7, deriving the estimates needed below. Related settings include independent-center coverage in [Goldstein and Penrose, Theorem 2.3](https://arxiv.org/pdf/0812.3084) and vacant-set fluctuations for lattice walks in [Dey and Kim](https://alea.impa.br/articles/v22/22-08.pdf).

The key step is an exact martingale for the surviving area. Its innovation has a local term and a smoother term from future returns. Conditioning on the past would bias the location at which these random fields are sampled. We remove the latest $\lceil h^{-1}\rceil$ observations from the fields and bound the cost of this change, including for the singular return kernel. This yields a deterministic conditional variance in the limit for the local martingale, and a summable spectral tail estimate for the smoother one.

## 2. Avoidance estimates

All estimates are uniform up to $t_i\le T+1$ as $h\downarrow0$. Constants may depend on $\kappa,T$ and on fixed test functions. Write $D=1+|\log h|$, $p_j=e^{-\kappa h\lambda_j}$ and $\Pi$ for projection onto constants. Integrals use $\sigma$ unless specified. For $0\le u\le4m$ let $R_u$ vanish on constants and have eigenvalues $p_j/(1-u-p_j)$ otherwise. Thus
$$
 R_u=\sum_{k\ge1}(1-u)^{-k}(P^k-\Pi).
$$
The addition formula at degree $\ell$ gives sums of squares $2\ell+1$ for the harmonics and $(2\ell+1)\ell(\ell+1)$ for their gradients, the latter by rotation invariance and integration. Consequently, for $s=kh$ and the kernel of $P^k$,
$$
 \|P^k-1\|_\infty\le C s^{-1}e^{-cs},\qquad
 \|\nabla_x P^k\|_\infty\le C s^{-3/2}e^{-cs}.                         \tag{2}
$$
Indeed one sums $(2\ell+1)e^{-\kappa s\ell(\ell+1)}$ for $\ell\ge1$, with one extra factor $\sqrt{\ell(\ell+1)}$ for the gradient. The exponential decay absorbs $(1-u)^{-k}$ for small $h$. In particular the kernel norms of $R_u$ and $\partial_uR_u$ are at most $CD/h$ and $C/h^2$.

For a union $K$ of at most four caps, $M=\sigma(K)$, set $T_K=P^{1/2}(1-1_K)P^{1/2}$ using multiplication in the middle. Its top eigenvalue $\rho_K=1-u_K$ is at least $1-M$ by the constant test. The rest of the spectrum lies in $[0,e^{-2\kappa h}]$ by $0\le T_K\le P$. Write the top eigenvector as $1+g_K$ with $\int g_K=0$ and set $a_K=P^{1/2}(1+g_K)$. The eigenvalue equation gives
$$
 P((1-1_K)a_K)=\rho_K a_K,\quad u_K=\int_K a_K,\quad
 a_K=1-R_{u_K}(1_Ka_K),\quad
 (g_K)_j=-\frac{\sqrt{p_j}}{\rho_K-p_j}\int_K a_K\phi_j .
$$
Thus $\|a_K-1\|_\infty=O(hD)$ by $M\|R_{u_K}\|_\infty=O(hD)$, and $\|g_K\|_2^2=O(h^2)$ by the addition formula and
$\sum_j p_j/(\rho_K-p_j)^2\le C h^{-2}\sum_j\lambda_j^{-2}$.
Here $\sum_j\lambda_j^{-2}=1$ by telescoping in $\ell$. Taking one substitution into $u_K$ and replacing $R_{u_K}$ by $R_0$ gives
$$
 \log\rho_K=-M+\int_{K^2}R_0(x,z)\,d\sigma(x)d\sigma(z)+O(h^4D^2).
 \tag{3}
$$
The substitution error is $O(M^2(D/h)hD)$ and the kernel replacement costs $O(M^2u_K/h^2)$. Avoidance for $i$ observations has probability $\langle1,T_K^i1\rangle=\rho_K^i+O(h^2)$ since the squared projection of 1 onto the top mode is $1/(1+\|g_K\|_2^2)$.

For one cap write $\rho=\rho_{C_y}$, $a_y=a_{C_y}$ and $R=R_{1-\rho}$. Define $F_i=\rho^{-i}A_i$. These fields are uniformly bounded. For $k\le4$ and any $y_1,\ldots,y_k$, (3) yields
$$
 \mathbb E\prod_{b=1}^k F_i(y_b)
 =\exp\{t_i(k-\sigma(\cup_b C_{y_b})/m)\}+O(hD).                      \tag{4}
$$
We also require a sharper estimate on individual nonconstant coefficients $F_{i,j}=\langle F_i,\phi_j\rangle$,
$$
 \mathbb E F_{i,j}^2\le C(h/\lambda_j+h^2D^2).                        \tag{5}
$$
For disjoint caps at $y,z$ the one-cap terms in (3) cancel, giving
$$
 \mathbb E[F_i(y)F_i(z)]=1+2i\int_{C_y\times C_z} R_0+O(h^2D^2).
$$
The cross term is uniformly $O(hD)$, so squaring it in the exponential expansion is allowed. For intersecting caps the error in this formula is bounded, and that set has measure at most $4h^2$ in either variable with the other fixed. Thus the error operator has $L^2$ norm $O(h^2D^2)$ by the row and column integral bounds. The cross operator is $2im^2 \mathcal C R_0 \mathcal C$ with $\mathcal C$ the normalized cap average, an $L^2$ contraction diagonal in harmonics by rotational symmetry. Since $p_j/(1-p_j)\le1/(\kappa h\lambda_j)$ this proves (5). Also for each fixed bounded $g$,
$$
 \sup_i \mathbb E|\langle F_i-1,g\rangle|^2=o(1)                    \tag{6}
$$
directly from (4) with $k=1,2$ and the same small intersection set.

## 3. Martingale and removal of recent contacts

Define
$$
 Kf(x)=m^{-1}\int_{C_x}a_y(x)f(y)\,d\sigma(y).
$$
The letter $K$ now denotes this weighted average. Its kernel is symmetric and zonal by the uniqueness of the normalized eigenvectors and rotational symmetry. It is nonnegative for small $h$. Its mass is $(1-\rho)/m=1+O(hD)$, and its eigenvalues $\tau_j$ are uniformly bounded with $\tau_j\to1$ for each fixed mode by continuity of $\phi_j$. Write $r_j=p_j/(\rho-p_j)$ for the eigenvalues of $R$.

Use the filtration of $X_0,\ldots,X_i$. For a function $f$ known at step $i-1$ set
$$
 \mathcal D_i f=f(X_i)-Pf(X_{i-1}).
$$
For fixed bounded $g$ the process
$$
 M_i(g)=\int g(y) F_i(y)a_y(X_i)\,d\sigma(y)
       =\langle g,F_i\rangle-m RK(gF_i)(X_i)                         \tag{7}
$$
is a martingale by the one-cap equation. Expanding its new value as a function of $X_i$ before subtracting the conditional mean gives the exact identity
$$
 \Delta M_i(g)=-\frac m\rho\,\mathcal D_i\big[(I+R)K(gF_{i-1})\big]. \tag{8}
$$
Indeed the $a_y-1$ term gives $-mRK$, and removal at the current contact gives $-mK$.

Put $b=\lceil h^{-1}\rceil$, $l=(i-1-b)_+$, and $U_i=g\cdot(F_{i-1}-F_l)$. In this section $g$ may be any fixed bounded test. Uniformly for $i\ge1$,
$$
 \mathbb E|KU_i(X_i)|^2=o(1),\qquad
 \mathbb E|\mathcal D_i RK U_i|^2=o(1).                              \tag{9}
$$
To see the first bound, use
$$
 |U_i|\le C_g\Big(h+\sum_{l<a<i}1_{C_{X_a}}\Big),\quad
 \|U_i\|_\infty\le C_g,\qquad \|U_i\|_1\le C_g h .
$$
The first $h$ comes from the change of $\rho^{-i}$ over $b$ steps. By (2), conditional on $X_a$, the density of $X_i$ is bounded by $C(1+1/((i-a)h))$. Integrating $K1_{C_{X_a}}$ costs $O(m)$, so the expectation of the absolute value is $O(hD)$, enough by boundedness.

Split $R$ at $k_0=\lceil h^{-1/2}\rceil$ in the kernel series of §2. For the first $k_0$ terms $R_s$,
$$
 \|R_s K U_i\|_\infty\le CD,\qquad
 \mathbb E|R_s K U_i(X_i)|\le C k_0 hD.
$$
The first estimate uses the kernel supremum bound summed up to $k_0$ and $\|U_i\|_1$. For the second, $\rho^{-k}$ is bounded here. Each positive operator $P^kK$ and $\Pi K$ has bounded mass and preserves integrals up to that factor. The preceding conditional density argument applies to each positive summand acting on the displayed majorant of $|U_i|$. This proves a vanishing second moment, which bounds the second moment of its innovation. For the remaining terms $R_d$ we have
$$
 \|\nabla R_d K U_i\|_\infty
 \le Ch \sum_{k>k_0}(kh)^{-3/2}\le C h^{-1/4}.
$$
Conditional variance is bounded using the difference of the function at $X_i$ and $X_{i-1}$. The conditional mean squared geodesic distance is $O(h)$ by comparison with squared chordal distance, whose conditional mean is $2(1-e^{-2\kappa h})$. This proves (9).

Here are two benefits of keeping the older field. For a nonnegative measurable function $\Psi$ of that field and a point,
$$
 \mathbb E\Psi(F_l,X_{i-1})\le C\int\mathbb E\Psi(F_l,x)\,d\sigma(x). \tag{10}
$$
This follows by conditioning at $l$ and using (2) at $b$ steps. If $l=0$, $F_0=1$ is deterministic and stationarity suffices. In particular, for $f$ determined by $F_l$, integrating $P(f^2)-(Pf)^2$ in (10) gives
$$
 \mathbb E|\mathcal D_i f|^2\le C\sum_j(1-p_j^2)\mathbb E|f_j|^2 .     \tag{11}
$$
Both estimates also apply to functions of $F_l$ that depend on the deterministic indices and $h$.

## 4. Joint limit of local and orientation innovations

Define martingales starting at zero by
$$
 \Delta N_i=-\frac h\rho\,\mathcal D_i K F_{i-1},\qquad
 \Delta S_{i,j}=\frac h{\sqrt{1-p_j^2}}\mathcal D_i\phi_j.
$$
For any fixed finite mode set, their joint interpolated limit is $(W(H(t)),(B_j(t))_j)$ with independent Brownian motions.

First, the conditional covariance of $\Delta S_{i,j},\Delta S_{i,k}$ divided by $h^2$ is a bounded function of $X_{i-1}$ of mean $\delta_{jk}$. Boundedness follows by the Lipschitz estimate and squared displacement bound, and the mean by orthonormality. For any uniformly bounded centered function, the variance of the sum over at most $(T+1)/h^2$ observations, multiplied by $h^2$ before taking the variance, is $O(h)$ by the $e^{-2\kappa h}$ spectral bound. Hence the cumulative predictable covariance tends to $t\delta_{jk}$, uniformly in probability by bounded increments on the time scale.

For the other brackets (9) allows $F_l$ in place of $F_{i-1}$ with $o(1)$ error in $L^1$ per covariance divided by $h^2$, by conditional Cauchy–Schwarz followed by expectation. Write $A=KF_l$. Its first and second moments are spatially constant. By (4),
$$
 \mathbb E A(x)=1+o(1),\qquad
 \mathbb E A(x)^2=c(t_l)+o(1),\qquad
 c(t)=2\int_0^2 xL(x)e^{tL(x)}\,dx .                                \tag{12}
$$
For the second formula, the factors $a_y$ may be replaced by one at cost $O(hD)$. The two cap centers sampled in $C_x$ become independent uniform points of the unit disk in tangent coordinates scaled by $2h$. Their caps have intersection fraction relative to $m$ tending to $L$ of the rescaled separation. Indeed in these coordinates the metric after rescaling tends uniformly to the Euclidean metric on bounded sets, the normalized area density tends to $1/\pi$, and disk boundaries have zero area. Dominated convergence applies uniformly in the bounded time parameter by the uniform Lipschitz dependence of the exponential on time. The distance of the two disk points has density $2xL(x)$ by convolution of disk indicators. In particular $c(t)-1=H'(t)$.

For $d=1,2$ and geodesic distance $\operatorname{dist}(x,x')>8(2\arcsin h)$,
$$
 |\operatorname{Cov}(A(x)^d,A(x')^d)|\le C hD.                       \tag{13}
$$
Indeed for every choice of at most two centers in each of $C_x,C_{x'}$ the two unions of caps are disjoint across groups. Their areas add, so the exponential in (4) factors. For closer pairs use boundedness. Consequently any deterministic signed measure of bounded total variation and density bounded by $Ch^{-3/2}$ averages $A^d-\mathbb E A^d$ to a variable of second moment $O(hD+\sqrt h)$ by integrating (13). The bound is uniform over all such measures with common constants.

Apply this estimate for each fixed $z$ to the two measures
$$
 P(z,dx),\qquad P(z,dx)\,\frac{\phi_j(x)-p_j\phi_j(z)}{\sqrt{1-p_j^2}}.
$$
The density bounds follow from (2). The signed measure has mass zero and bounded variation by the conditional second moment bound. By (10) we may then take $z=X_{i-1}$ with the same order of error. This gives
$$
 PA^2(z)-(PA(z))^2=c(t_l)-1+o_{L^1}(1),\quad
 \frac{P(A\phi_j)(z)-PA(z)p_j\phi_j(z)}{\sqrt{1-p_j^2}}=o_{L^1}(1).
$$
Thus the cumulative predictable variance of $N$ tends to $H(t)$ and the mixed brackets to zero, uniformly in probability since $|t_i-t_l|=O(h)$ and the summed absolute errors vanish in $L^1$.

For completeness the finite-dimensional martingale limit used here follows directly. All increments have size at most $C\sqrt h$ and conditional second moments at most $Ch^2$. For any fixed real linear combination of increments with bounded deterministic piecewise constant coefficients in time, write $d_i$ for the scalar increments and $v_i$ for their conditional variances. The conditional expectation of $\exp(\mathrm{i} d_i+v_i/2)$ differs from 1 by $O(\sqrt h\,v_i+v_i^2)$. Telescoping products in expectation is valid since $\sum v_i$ is bounded. As this sum tends in probability to the deterministic limiting variance, the characteristic functions converge to the centered Gaussian ones. This gives all joint finite-dimensional laws. Tightness follows also from the same increment bounds. On a grid interval of length $s$, the fourth moment of a martingale difference sum is at most $C(s^2+hs)$ by expanding the fourth power successively, using the second moment bound $Cs$ for partial sums and the conditional third and fourth absolute moments bounded by $C\sqrt h\,h^2$ and $Ch^3$. Doob's inequality and a partition into intervals of length about $\epsilon$ give a limsup probability at most $C\epsilon/a^4$ for oscillation above $a$ on one of the intervals. This proves tightness for interpolation. Finally
$$
 [S_j](t)=\sum_{i\le t/m}(\Delta S_{i,j})^2\longrightarrow t
 \quad\text{uniformly in probability},                               \tag{14}
$$
since the difference from its predictable counterpart is a martingale of terminal second moment $O(h)$ by the same fourth moment bound.

## 5. Orientation coordinates and survivor coefficients

For each fixed mode $j$ we claim
$$
 \max_i|Z_{h,j}(t_i)-S_{i,j}|\to0,\qquad
 \max_i\left|h^{-1/2} F_{i,j}+\sqrt{\frac{2}{\kappa\lambda_j}}\,S_{i,j}\right|\to0
 \quad\text{in } L^2 .                                                \tag{15}
$$
For the first identity use
$$
 \sum_{a=1}^i\mathcal D_a\phi_j
 =(1-p_j)\sum_{a=1}^i\phi_j(X_a)+p_j(\phi_j(X_i)-\phi_j(X_0)).
$$
The resulting coefficient of $S_{i,j}$ tends to one, the boundary term after rescaling is $O(\sqrt h)$, and $\mathbb E\max_i|S_{i,j}|^2$ is bounded.

For the second identity take $g=\phi_j$ in (7)–(8). Replacing $\langle g,F_i\rangle$ by $M_i(g)$ costs $O(hD)$ uniformly by the kernel bound. This includes the initial value since $\langle g,F_0\rangle=0$. In (8) the local term $K(gF_{i-1})$ contributes a martingale of terminal variance $O(h)$ after division by $\sqrt h$, by boundedness. We can replace $F_{i-1}$ by 1 in the return term at cost $o(1)$ in maximal $L^2$ after the same scaling. Indeed it suffices by orthogonality and Doob's inequality to show uniformly in $i$ that
$$
 h\,\mathbb E|\mathcal D_i RK(g\cdot(F_{i-1}-1))|^2=o(1).
$$
By (9) reduce to the older field. Put $f=g\cdot(F_l-1)$. By (11) the resulting expression is bounded by
$$
 Ch\sum_k (1-p_k^2)r_k^2 |\tau_k|^2\,\mathbb E|f_k|^2
 \le C\sum_k\lambda_k^{-1}\mathbb E|f_k|^2 .                          \tag{16}
$$
Here we used
$$
 (1-p_k^2)r_k^2\le C\frac{p_k^2}{1-p_k}
 \le C\frac{e^{-\kappa h\lambda_k}}{h\lambda_k},                       \tag{17}
$$
since $\rho-p_k\ge(1-p_k)/2$ for small $h$. Each fixed term vanishes by (6) and the tail is uniformly small by Parseval and boundedness of $f$. The remaining term of $h^{-1/2}M_i(g)$ is
$$
 -\frac{\sqrt{h(1-p_j^2)}\,r_j \tau_j}{\rho}\,S_{i,j}.
$$
Its coefficient tends to $-\sqrt{2/(\kappa\lambda_j)}$. This proves (15).

## 6. The return term and the path limit

For $g=1$, $M_0(1)=1$ by (7). From (8),
$$
 h^{-1}(M_i(1)-1)=N_i+Q_i,\qquad
 \Delta Q_i=-\frac h\rho\,\mathcal D_i RK F_{i-1},\qquad Q_0=0 .
$$
Let $Q^{(a)}$ keep only degrees $\ell\le a$ of $R$. For fixed $a$ its increments are
$$
 \Delta Q_i^{(a)}
 =-\sum_{\ell(j)\le a}
 \frac{\sqrt{h(1-p_j^2)}\,r_j \tau_j}{\rho}
 \,\frac{F_{i-1,j}}{\sqrt h}\,\Delta S_{i,j}.
$$
Here $\ell(j)$ is the degree of mode $j$. By (15) and the conditional variance bound $Ch^2$ for each fixed orientation innovation, replacing these predictable coefficients by $2S_{i-1,j}/(\kappa\lambda_j)$ costs $o(1)$ for the partial sums in maximal $L^2$. By $2\sum S_{i-1,j}\Delta S_{i,j}=S_{n,j}^2-[S_j](t_n)$ and (14), this identifies the joint limit with $N$ and any finite list of orientations. In particular the quadratic terms use precisely the observed Brownian motions. Passing between the grid identity and interpolation is harmless since the maximal jump of each fixed $S_j$ is $O(\sqrt h)$.

We show
$$
 \lim_{a\to\infty}\limsup_{h\to0}\mathbb E\max_i|Q_i-Q_i^{(a)}|^2=0.  \tag{18}
$$
For each fixed $a$, replacement by $F_l$ in the tail innovations before multiplication by $-h/\rho$ costs $o(1)$ per step in $L^2$. This follows from (9) for the full kernel. For the subtracted finite sum, each coefficient of $F_{i-1}-F_l$ is $O_a(h)$ by its $L^1$ bound, $r_j=O_a(1/h)$, and the corresponding $\mathcal D_i\phi_j$ has conditional second moment $O_a(h)$. With the older field, (11), (17) and (5) bound the expected square of the unscaled tail innovation by
$$
 C\sum_{\ell(j)>a}\frac{e^{-\kappa h\lambda_j}}{h\lambda_j}
               \left(\frac h{\lambda_j}+h^2D^2\right)
 \le C\sum_{\ell(j)>a}\lambda_j^{-2}+C hD^3 .
$$
Indeed $\sum_j e^{-\kappa h\lambda_j}/\lambda_j=O(D)$ by degree summation. Summing scaled variances and applying Doob's inequality proves (18).

Finally, in returning to the actual area in (7) the maximal endpoint error vanishes,
$$
 \max_i h\,|RK F_i(X_i)|\longrightarrow0\quad\text{in }L^2.
$$
For fixed modes this follows from $h r_j=O(1)$ and (15). For the tail, at each $x$ the squared $L^2$ norm of the kernel row of $hRK$ restricted to degrees above $a$ is bounded by $C\sum_{\ell(j)>a}\lambda_j^{-2}$ by the addition formula and $h r_j\le C/\lambda_j$. This works deterministically for every $F_i$ since their $L^2$ norms are bounded. Thus (7), with the same bound for the mean, gives
$$
 Y_h(t_i)=e^{t_i}\rho^i\big(N_i+Q_i+o_{L^2}(1)\big)
$$
with the error small in maximal $L^2$. By (3), $e^{t_i}\rho^i\to1$ uniformly. This step uses the exact centering in the question.

For the limiting series the independent centered martingale tails have maximal second moment bounded by $8T^2\kappa^{-2}\sum_{\ell(j)>a}\lambda_j^{-2}$. The same approximation procedure therefore applies on both sides of (1). First take the joint limit with any fixed degree cutoff containing the observed modes, then remove the cutoff by (18) and this last maximal inequality, for example by testing bounded Lipschitz functions of the paths. This proves (1) in the uniform topology.

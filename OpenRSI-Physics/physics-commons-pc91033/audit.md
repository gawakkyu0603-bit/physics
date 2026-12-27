# Internal adversarial checks and responses

Two AI reviewers investigated the variational argument independently. We added the count-restricted estimate in §3 and the full density ratio in §6. The second review suggested two new quantitative estimates. The first reviewer checked these separately. The exact stationarity test identified a wrong power of a in the initial perturbation coefficient. The corrected value is in §7 and in the final report below. We reproduce the second report only up to its quantitative appendix, whose calculations are superseded by §7 and the correction report. The paper does not rely on any optional attainment argument.

# Referee report on PC-91033

**Manuscript** — Yohtaro Soga, *The additive Brownian pursuit exponent as a Poisson boundary energy*, draft beginning with SHA-256 `dd771c4c7aada158`.

**Recommendation** — Minor revision. I find the variational limit supported by the argument, assuming the finite-system inputs from [Zhang and Cui](https://github.com/DelicateNorman/leader-gap/blob/a8a5e3df9ddf355c54a3d5514a1a0a8c66b70345/proof.md) (ZC). The proof uses the local excited-mode estimate in ZC (11), the tilted wall estimate in ZC (9), and the prior upper bound to control the energy. The new steps are the simultaneous identification of the two limiting derivatives and the construction of finite-system trials for arbitrary admissible profiles. I recommend making the two localization bounds below explicit. Neither requires an additional hypothesis.

## 1. Lower limit and the inserted derivative (§§2–3)

The assertion about tilted upper restrictions requires uniformity over bounded tests. This follows from the censoring argument. For a single correlated pair let $p$ be the probability of exceeding the floor and $p_{11}$ the probability of two exceedances. On the two-exceedance region the variation norm of the difference from independence is bounded by $p_{11}+p^2$. The same bound holds on each remaining region by equality of marginals. Thus the product-law error is at most $4N(p_{11}+p^2)=o(1)$ at fixed positive smoothing time. Entropy controls the high-density tail uniformly and the smoothing error is $O(\sqrt{s})$. This supplies the required order of limits.

The scalar extraction uses the pairing $E[aF_N\varphi]$. Its norm estimate contains $E[F_N^2]$ on the anchored window and $E[q\varphi^2]$. The latter converges for every fixed bounded test measurable above a fixed floor, including restrictions by the anchor. This also justifies approximating any such test by the countable family *after* taking a limsup. Arbitrary tests depending on the whole configuration need only be used in the limiting Hilbert space. The scalar source is $a^2{\bf1}_{t>T_N}$ after pairing, which accounts for the unit coefficient of the limiting slope. The factor two in rescaling the local derivative integral gives $4B_*$ from ZC (11).

**Suggested insertion in §3.** For a compact interval $I\subset(l,\infty)$, let $n_l=\eta((l,\infty))$. Then
$$
 E\int_I {\bf1}_{n_l\le m}|v(t,\eta+\delta_u)|^2\,\mu(du)
 = E[{\bf1}_{n_l\le m+1}\eta(I)|v(t,\eta)|^2]
 \le (m+1) E[{\bf1}_{T\ge l}|v(t,\eta)|^2].
$$
The right side is locally integrable in $t$ by anchored extraction. Apply the weak identity first on each count event, using background and time tests from a determining class, and then exhaust $m$ to obtain the one-dimensional identity for almost every background and time. This exhaustion gives a slice assertion. It does not imply an unrestricted joint second moment for the inserted value at this stage.

In the integration by parts the test depends on the other particles only through the deleted configuration. The Gaussian density contributes $1+u/b^2$ with positive sign on the right. The term differentiating $a$ is $O(b^{-1})$ by Cauchy–Schwarz, the bounded test multiplicity and the anchored $F_N$ estimate. There is no derivative of an anchor indicator, since the support of the tagged point itself enforces the anchor. Smooth tests across $u=t$ therefore impose the required trace.

## 2. Removal of the anchor (§4)

The ordering of the argument is essential. Apply (6) to the bounded clip $w_K$ of $v(t,\cdot)$. The preceding slice result and the chain rule give $|G_{w_K}|\le |G_v|$ before any global second moment of $v$ is available. Boundedness supplies local Hilbert-space integrability of the inserted values. In the variance proof the contribution of two or more points in a part is $O(k^{-1})$ after summing over the $k$ parts of a fixed window. Conditional expectation over the exterior commutes with adding a point in that window.

For the weighted derivative inequality, finite energy gives a strong limit of the difference at minus infinity. Its intensity averages converge to the same limit. Against a bounded upper test the pairing of these averages is bounded by the product of the two sup norms times $\mu([a-1,a])^{-1/2}$. Density forces the strong limit to vanish. The convolution kernel then gives the squared constant four. Finally, for a compact time interval with upper endpoint $R$,
$$
 (1-\exp(-e^{-R}))E w_K^2\le \operatorname{Var}(w_K).
$$
This bound is uniform in $K$, so monotone convergence removes clipping without a circular appeal to the desired integrability.

## 3. Approximation and transfer (§§5–6)

Cutting off time is legitimate for $w=v-v_0$, since its time derivative is globally square integrable and $w$ is locally an $L^2(P)$-valued Sobolev function. The cutoff cost is bounded by $C R^{-2}\int_{R<|t|<2R}\|w(t)\|_2^2\,dt=o(1)$. Clipping next permits use of (6). For the randomized replacement, conditional on the background, the inserted point is absent with probability $1-r(u)$ and present with probability $r(u)$. Differentiating this mixture gives exactly the displayed derivative in §5. The term containing $r'$ is controlled by the tail of the integrable squared add-one difference. Stationarity and Fubini justify differentiation under the background expectation in the weak sense. All high points are retained on the time support. The final smooth count cutoff has point-gradient cost bounded by $C/m$ times the squared bound on the function and the length of the time support.

**Suggested replacement for the domination argument in §6.** Put $J=(l-1,\infty)$, $\lambda=\mu(J)$, and $\lambda_N=\mu_N(J)$. For $k\le N$ the exact density ratio on the upper restriction is
$$
 R_N=e^\lambda\frac{(N)_k}{N^k}
       (1-\lambda_N/N)^{N-k}
       \prod_{j=1}^k c_b e^{-u_j^2/(2b^2)},
$$
where $(N)_k=N!/(N-k)!$, and $R_N=0$ for $k>N$. It tends to one for each fixed finite configuration. The crude bound $e^\lambda c_b^k$ alone is insufficient because the number in $(l-1,l]$ is unrestricted. For $l<-2$ the individual factors on this strip are at most $\exp((1-l^2/2)/b^2)\le1$. On the support of the perturbation or its derivatives at most $2m$ other factors remain. Thus $R_N\le e^\lambda 2^{2m}$ there for $b\ge1$. Use this fixed-cutoff bound before taking any approximation limits.

For the transfer, choose the representative as a function of the upper restriction and use its coordinate derivatives on each count sector. Absolute continuity is needed only on that restriction, including for the background of a tagged point. On a slice through the floor the inserted identity holds on a single interval containing the floor and the value is constant in the tagged position below it. This excludes any jump between sectors. Fubini gives the finite-dimensional weak gradient, and the same argument in time gives the zero extension across contact. The density estimate applies to the configuration function formed by summing squared derivatives. Cross terms follow by Cauchy–Schwarz on the compact perturbation support.

The energy must be centered at $\rho(b)$ before division by the trial norm. For each limiting trial $U$, direct integration gives $\int(U_t-{\bf1}_{t>T})\,dt=T$. Since $U_t=0$ below the wall, the integrated excess of $U_t^2$ over ${\bf1}_{t>0}$ equals the integrated squared slope discrepancy plus $T$. The sign therefore cancels the shift $-\gamma_E/4$, as claimed.

## 4. Independent normalization check against both ZC bounds

For the bounded clip in §4, the inserted value at $u=t$ vanishes by its trace and the difference at minus infinity is zero. Integrating its derivative to $t$ and applying weighted Cauchy–Schwarz gives
$$
 e^{-t}E|v(t,\eta)|^2\le E\int_{-\infty}^t |G_v(t,\eta,u)|^2\,\mu(du)
$$
after removal of the clip. Set $z=e^{-T}$, $g(s)=v(T+s,\eta)$ for $s>0$, and $H=2^{-1/2}\int_0^\infty s e^{-s}g(s)\,ds$. Then
$$
 H^2\le\int_0^\infty e^{-s}g^2\,ds,\qquad
 |H-\sqrt2|^2\le \tfrac58\int_0^\infty |g'-1|^2\,ds.
$$
The second inequality uses $g(0)=0$ and the kernel $(1+s)e^{-s}/\sqrt2$. Minimizing $\tfrac85(H-\sqrt2)^2+zH^2$ in $H$ gives $\mathcal E(v)/4\ge E[z/(2(1+5z/8))]$, the ZC lower bound.

For the other endpoint take $v=(t-d)-(T-d)e^{-a(t-T)}$ above the wall and zero elsewhere. Its trace vanishes. Only the largest point contributes to the moving derivative. With $D=T-d$ and $a>0$,
$$
 \mathcal E(v)/4=E[(aD)^2+(1+aD)^2]/(8a).
$$
Choosing $d=\gamma_E+1/(2a)$ and $a=1/(2\sqrt{\operatorname{Var}T})$ gives $\sqrt{\operatorname{Var}T}/4=\pi/(4\sqrt6)$. Both checks reproduce existing bounds. They test the normalization independently of the convergence proof.

This is an analytical review of the supplied drafts. It does not evaluate the infimum numerically or certify the argument in a proof assistant.


# Second independent technical audit of PC-91033

I read the argument against the question in proposal #9206 and Zhang and Cui's supplied proof. I tried to break the extraction using tilted laws, the weak point derivatives, and the approximation by restrictions to an upper half-line. I found no obstruction to the proposed answer. The question permits a variational constant independent of the original sequence. The estimates below also give independent tests of this characterization. This is an internal AI audit, with no external decision implied.

## Lower limit

The partial harmonic-oscillator conjugation and the successive limits agree with the proposal. With the prescribed normalization the factor converting each gradient square into the scaled energy is four. The wall gap in the region of bounded front displacement controls the difference between the fiber norm and the first eigenfunction coefficient. The estimate on the excited-state derivatives needs the sharp coefficient in Zhang and Cui's (11), as used here.

The tilted law can be handled without assuming independence of the tilt and the extremes. For censoring above a fixed floor, the total variation comparison of two coupled coordinates with two independent coordinates costs at most a constant times the sum of the double exceedance probability and the independent double exceedance probability. The same bound for the two single-exceedance sectors follows by subtraction from the common marginals. Tensorization, the Gaussian sum tail at fixed correlation less than one, and the subsequent smoothing removal justify the claim even for bounded measurable cylinder tests. The amplitude inserted in the weak test is the square root of the tilt. Its derivative in the scaled variables has squared norm at most $2A/b^2$. This distinction is necessary to obtain the lower bound.

In the tagged integration by parts the test depends on the remaining points and is smooth in the tagged point. Hence the count cutoff on the other points produces no surface term. The summed scalar test is bounded and supported where the front has a lower anchor. For a compact interval $I$ above a floor $l$ and $n_l=\eta((l,\infty))$, the useful estimate is
$$
 E\int_I {\bf1}_{n_l\le m}|v(t,\eta+\delta_u)|^2\mu(du)
 \le(m+1)E[{\bf1}_{T\ge l}|v(t,\eta)|^2].
$$
This follows by removing the tagged point and controls inserted representatives locally before any estimate on the remote lower tail. Exhaustion in $m$ suffices for the slice argument.

## A direct anchor and attainment

For any bounded clipped slice $w$ with the killing condition, use the argument in Section 4 to get $D(-\infty)=0$ in $L^2(P)$ for $D(u)=w(t,\eta+\delta_u)-w(t,\eta)$. Absolute continuity in $u$ and the killing condition for $u>t$ give $D(t)=-w(t,\eta)$. Cauchy–Schwarz with $\int_{-\infty}^t e^u du=e^t$ yields
$$
 e^{-t}E|w(t,\eta)|^2\le E\int |G_w(t,\eta,u)|^2\mu(du).
$$
Removing clipping by monotone convergence on the left and domination on the right gives the same bound for the full slice. This recovers the needed local square integrability directly. The convolution bound in Section 4 remains useful for approximating by a finite floor.

In fact the infimum is attained uniquely up to null sets. By the parallelogram law on the two residuals of (1), a minimizing sequence is Cauchy in both derivatives. The preceding estimate applied to differences makes it Cauchy in local $L^2(dt\,dP)$. The limit inherits the killing condition and weak time derivative. The count estimate above gives local convergence of inserted functions with a cutoff on the remaining count, hence the limiting moving-point gradient by closure of weak derivatives and exhaustion. The same estimate with the factor $e^{-t}$ implies uniqueness when the derivative difference vanishes.

## Conditioning, transfer and subtraction

The switch in the retention probability must move below the entire compact time support. There the derivative of the switch is controlled by the integrable add-one difference. Conditioning on a retained tagged point gives the stated derivative through the floor. A hard point-count cutoff would risk losing the matching traces. The smooth cutoff used here has the needed bound because the square of the switch derivative is controlled by the switch. Near the lower edge of the count strip it allows arbitrarily many points. Thus in density domination one must retain the actual Gaussian factors there. On the strip the intensity ratio is at most one when $l<-2$ and $b$ is large. At most $2m$ terms above it can cost a factor up to two each. Multiplying by the exponential of the limiting upper-window mean gives a finite domination for fixed floor and cutoff. Conditional product densities and the inserted Sobolev identity control the full finite-variable gradient, including passages across the floor.

Subtracting the wall eigenvalue times the trial norm **before** division is essential because the wall eigenvalue diverges. For $U$ with the prescribed right slope and intercept, the integral of $U_t-{\bf1}_{t>T}$ is $T$. The resulting derivative-square correction is $+T$ after combining with the difference of the two step functions. Its expectation divided by four cancels the negative wall shift.



# PC-91033 — Independent review of the proposed quantitative bounds

**Verdict.** Correct the trial coefficient in *Second independent technical audit of PC-91033* (SHA-256 prefix `d2a56cb4d249300f`) to $\epsilon_*=aB/[2(1+2a^2)]$. The stated upper endpoint is valid with this correction. Both analytic inequalities for $D_*=\inf_v\mathcal E(v)/4$ strictly improve the endpoints in [Zhang and Cui (ZC), Eq. (1)](https://github.com/DelicateNorman/leader-gap/blob/a8a5e3df9ddf355c54a3d5514a1a0a8c66b70345/proof.md). Their application to the pursuit exponent uses the variational identification in the main manuscript.

## 1. Lower estimate

Fix an admissible $v$. For almost every $t$, clip its value to $[-K,K]$ to obtain $w$. The function $D(u)=w(t,\eta+\delta_u)-w(t,\eta)$ has an $L^2(P)$ limit at $-\infty$ by weighted Cauchy–Schwarz. That limit is zero. Indeed, average $D$ on $[a-1,a]$ against normalized intensity and pair with a bounded upper-restriction test $H$ whose floor exceeds $a$. By the insertion identity the pairing is
$$
 E\left[wH\left(\frac{\eta([a-1,a])}{\mu([a-1,a])}-1\right)\right],
$$
which tends to zero as $a\to-\infty$ by the Poisson variance. These tests are dense. The inserted value is zero for almost every $u>t$, so its continuous Sobolev representative is zero at $u=t$. This is a trace argument, since the insertion identity alone cannot prescribe a value at one deterministic position. Integrating $D'$ from $-\infty$ to $t$ and using $\int_{-\infty}^t e^u\,du=e^t$ gives, after removing the clip,
$$
 e^{-t} E|v(t,\eta)|^2
 \le E\int_{-\infty}^t|G_v(t,\eta,u)|^2\,\mu(du).
$$
This inequality is averaged over configurations. Integrate in $t$ **before** reducing to the scalar problem for each configuration.

For $z=e^{-T}$, $g(s)=v(T+s,\eta)$ and $h=g'-1$ on $s>0$, the resulting lower bound on $\mathcal E(v)$ is the expectation of
$$
 J_z=\|h\|_2^2+z\int_0^\infty e^{-s}g(s)^2\,ds.
$$
The contact trace gives $g(s)=s+\int_0^s h(r)\,dr$. Thus $|g(s)-s|\le\sqrt{s}\|h\|_2$, justifying all weighted moments and changes of integration order below. With the weighted test pair $(s,1)$, the moment vector is $b+Kh$ for $b=(2,1)^\top$ and kernels $((1+r)e^{-r},e^{-r})$. The two Gram matrices use different measures. Direct integration gives
$$
 M=\begin{pmatrix}2&1\\1&1\end{pmatrix},\qquad
 C=KK^*=\begin{pmatrix}5/4&3/4\\3/4&1/2\end{pmatrix}.
$$
Here $M$ uses $e^{-s}ds$ and $C$ uses $dr$. Their determinants are $1$ and $1/16$. Orthogonal projection gives $J_z\ge\|h\|^2+z(b+Kh)^\top M^{-1}(b+Kh)$. For $y=(M+zC)^{-1}b$, put $h_*=-zK^*y$. Then $b+Kh_*=My$. Subtracting the value at $h_*$ from the projected cost leaves
$$
 \|h-h_*\|^2+z\|M^{-1/2}K(h-h_*)\|^2.
$$
In particular the minimum is $zb^\top y$. This minimization is a relaxation, so there is no need to realize $h_*$ by a joint Poisson profile. The determinant is $1+3z/4+z^2/16$ and $b^\top\operatorname{adj}(M+zC)b=2+z/4$. The unit exponential law of $z$ yields
$$
 D_*\ge L_2=\int_0^\infty e^{-z}\frac{z(z+8)}{z^2+12z+16}\,dz.
$$
After division by four the gain over the ZC integrand, suppressing $e^{-z}$, is exactly
$$
 \frac{z(z+8)}{z^2+12z+16}-\frac{4z}{8+5z}
 =\frac{z^3}{(8+5z)(z^2+12z+16)}>0\qquad(z>0).
$$

## 2. Upper estimate

Let $\sigma=\pi/\sqrt6$, $a=1/(2\sigma)$, $d=\gamma_E+1/(2a)$, $x=T-d$, $z=e^{-T}$ and $s=t-T$. On $s>0$ take
$$
 U=t-d-xe^{-as},\qquad W=zs e^{-as}
$$
and extend both by zero elsewhere. The admissible trial is $U+\epsilon W$. The perturbation $W$ alone has square-integrable gradients but its time slope tends to zero, so its own slope discrepancy has infinite norm. The two traces vanish at $s=0$. On compact time intervals $|U|\le |t|+|d|+|x|$ and $|W|\le z/(ae)$, which give local square integrability. In the inserted variable the maximum becomes $\max(T,u)$, so the values match across $u=T$ as well. After applying the insertion identity only the unique largest point contributes. The moving derivative is the derivative with respect to $T$ **at fixed $t$**.

On $s>0$ the residual for $U$ and the gradient for $W$ are respectively
$$
 R=e^{-as}(ax,-1-ax),\qquad
 Q=ze^{-as}(1-as,-1-(1-a)s).
$$
Both are square integrable, since $x$ and $z$ have finite second moments and $a>0$. Use $E x=-1/(2a)$, $E x^2=\sigma^2+1/(4a^2)$, $Ez=1$ and $Ez^2=2$. Integration by parts with $(z-1)e^{-z}=-(ze^{-z})'$ and $T=-\log z$ gives $E[(z-1)T]=-1$, hence $E[zx]=-1-1/(2a)$. With $I_j=\int_0^\infty s^j e^{-2as}\,ds=j!/(2a)^{j+1}$, the three coefficients are
$$
 \begin{aligned}
 \|R\|^2&=I_0 E[1+2ax+2a^2x^2]=\sigma,\\
 \langle R,Q\rangle
 &=I_0 E[z(1+2ax)]+I_1 E[z(1-a+ax(1-2a))]\\
 &=\frac{1+a+a(1+2a)E[zx]}{4a^2}
 =-\frac{B}{4a^2},\\
 \|Q\|^2&=2[2I_0+2(1-2a)I_1+(a^2+(1-a)^2)I_2]
 =\frac{1+2a^2}{2a^3},
 \end{aligned}
$$
where $B=2a^2+a-1/2$. Since $a>1/3$ and $B(1/3)=1/18$, the mixed term is strictly negative. Minimizing the quadratic gives
$$
 \epsilon_*=-\frac{\langle R,Q\rangle}{\|Q\|^2}=\frac{aB}{2(1+2a^2)},\qquad
 D_*\le U_2=\frac{\sigma}{4}-\frac{B^2}{32a(1+2a^2)}<\frac{\sigma}{4}.
$$

For a direct substitution check, the excess of the trial energy divided by four over $U_2$ is $(1+2a^2)(\epsilon-\epsilon_*)^2/(8a^3)$. The corrected coefficient is approximately $0.02897215925862477$. The original expression $B/[2a(1+2a^2)]$ is too large by the factor $1/a^2$. It gives a trial cost of about $0.39021977$, exceeding even the baseline $\sigma/4$.

## 3. Independent numerical enclosures

Integer and rational arithmetic give
$$
 0.25707505413975<L_2<0.25707505414202,\qquad
 0.31832831936039948<U_2<0.31832831936039949.
$$
These enclose the bounds separately. They do not measure the error of a numerical estimate of the infimum.

For reproducibility, put $S(z)=z(z+8)/(z^2+12z+16)$. With $r_\pm=6\pm2\sqrt5$, this is a convex combination of $z/(z+r_-)$ and $z/(z+r_+)$, with first weight $(8-r_-)/(r_+-r_-)$. Since $r_->1$, $|S^{(j)}|\le j!$ on the positive half-line for $0\le j\le4$. Hence $|(e^{-z}S)^{(4)}|\le65$. Composite Simpson quadrature on $[0,50]$ with $k=2000$, $n=50k$ and step $1/k$ costs at most $50\cdot65/(180k^4)$ in discretization error. The tail is below $10^{-20}$.

The following integer recipe avoids floating-point exponentials. Set $D=10^{24}$ and $q=\lfloor D\sum_{j=0}^7(-1)^j/(j!k^j)\rfloor=999500124979169270572938$. Start at $p_0=D$ and use $p_{i+1}=\lfloor p_iq/D\rfloor$. The alternating-series remainder is below $1/D$, so $|p_i/D-e^{-i/k}|\le3i/D$. With the usual Simpson weights $c_i=1,4,2,\ldots,4,1$ I obtain
$$
 \sum_{i=0}^n c_i\left\lfloor
 \frac{p_i i(i+8k)}{i^2+12ik+16k^2}\right\rfloor
 =1542450324845318579313722620.
$$
Divide by $3kD$. All rounding errors together are bounded by $50(3n+1)/D$ in the integral.

For $U_2$, take $A_j(q)=\sum_{i=0}^{j-1}(-1)^i/((2i+1)q^{2i+1})$. Bound $\pi$ below by $16A_{20}(5)-4A_{21}(239)$ and above by $16A_{21}(5)-4A_{20}(239)$ using the arctangent addition formula. Bound $\sqrt6$ by consecutive multiples of $10^{-30}$ using the integer square root of $6\cdot10^{60}$. For the resulting intervals $[\sigma_0,\sigma_1]$ and $[a_0,a_1]$, the lower endpoint for $U_2$ uses $\sigma_0$, $B(a_1)^2$ and denominator $32a_0(1+2a_0^2)$. Reverse the indices for the upper endpoint.

## 4. Attribution

ZC §§8–9 already use the projection onto $s$ and the one-dimensional killed estimate. The extra test here is the constant function. ZC §§4–5 already optimize the shifted exponential response underlying $U$. The gain here comes from the additional direction $zs e^{-as}$ after that optimization. These are strict improvements relative to the supplied ZC manuscript. The comparison does not establish literature-wide priority, optimality of either finite family, or an exact numerical value of $D_*$.

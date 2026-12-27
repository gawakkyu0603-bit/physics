# PC-91085. Review of the reduction, convergence and rate

These reports concern the development versions and the integrated proof. In this archive, intro.md corresponds to the variational input, global.md to the rigidity argument, rate.md to the rate estimate and the stationary pair proof to the appendix. The reviewed scripts are combined in check.py. The integrated review is last.

# PC-91085. Independent audit of the cosmological reduction and local pair

**Finding.** There is one necessary correction in [Zhang and Cui, §5, lines 173–184](https://github.com/DelicateNorman/growth-switching-law/blob/6e0154acc3878c11f740a7204fa68c6fb7a006c7/proof.tex#L173-L184). The terminal position and velocity terms in the switching function are one integral short. With the corrected formula below, the actual minimizing histories have the required sixth-order switching law. I found no additional blocking defect in §§3–8, the blow-up and nondegeneracy argument, or the local contraction and sign certificate.

The question checked is [#9503](https://github.com/OpenRSI-Foundation/physics-commons/issues/9503). The local copy of the pinned source matched Git blob 007a2300de679615c6175d06e30db6cef4590ae7. The audit concerns the model as posed, including its exact growth equation and free endpoint accelerations. The separate global convergence and rate arguments require their own checks.

## 1. Endpoint variation and the correction

Write $A=a''(0)$, $j=a'''$. The initial position and velocity are fixed. For a perturbation in these independent variables,
$$
 \Delta a(t)=\frac{t^2}2\Delta A+\int_0^t\frac{(t-s)^2}2\Delta j(s)\,ds,\qquad
 \Delta a'(t)=t\Delta A+\int_0^t(t-s)\Delta j(s)\,ds .
$$
As $D(T)=p'(T)/C$, the objective may be $p'(T)$. The initial data for $p,p'$ are fixed. Its linearization satisfies
$$
 (\Delta p)''-(C/a)\Delta p=-Cp\,\Delta a/a^2 .
$$
Integrating against $\chi''=(C/a)\chi$ with $\chi(T)=\lambda$ and $\chi'(T)=-\gamma$ gives the differential of $\lambda p'(T)+\gamma p(T)$. With $\alpha,b,c$ the age, terminal position and terminal velocity multipliers, this gives exactly
$$
 \int_0^T G(t)\Delta a(t)\,dt+b\Delta a(T)+c\Delta a'(T),
 \qquad G=\alpha-Cp\chi/a^2 .
$$
Substituting the independent variations gives $\phi(0)\Delta A+\int_0^T\phi(s)\Delta j(s)\,ds$, where the correct expression is
$$
 \boxed{\displaystyle
 \phi(s)=\frac b2(T-s)^2+c(T-s)+
 \int_s^T \frac{(t-s)^2}{2}G(t)\,dt .}
$$
In particular $\phi(T)=0$, $\phi'(T)=-c$, $\phi''(T)=b$ and $\phi'''=-G$. The expression $b(T-s)+c$ printed in the pinned source does not give the displayed endpoint differential. This correction is needed for the variational inequality and for the multiplier limit. The third and higher derivatives of the polynomial part still vanish.

## 2. Why the inactive constraints and multiplier argument are justified

From $S=a'^2-a/2=a^4X$ one obtains $3w=1-a(2a''-1/2)/S$. The reference has strict slack in positivity, pressure and jerk. In particular $1\le a_*'<1.2$, $T\le1/4$, $0<j_*<0.06$. On any feasible history $X$ lies between $1/(2B^3)$ and $1/2$ by conservation and monotonicity of $a$. This keeps $a'$ uniformly positive and bounded. The pressure inequality bounds $a''$, and the jerk bound gives compactness in $C^2$ with the constraints closed.

The reference logarithmic derivative $y_*=a_*'/a_*+L/a_*^2$ solves $y_*'+y_*^2=C/a_*$ and starts at $9/8$. With $h=a-a_*$, $z=p'/p-y_*$, the terminal momentum and age constraints give $\int z=\int h=0$. After multiplying the Riccati difference by $a_*^2$ and integrating, the linear contributions disappear, giving
$$
 B^2z(T)=\int_0^T(Ch^2/a-a_*^2 z^2)\,dt .
$$
The positive growth solution gives $|z(t)|\le C\sqrt t\,\|h\|_2$ from the linear difference equation. Hence the coercivity coefficient is at least $C/B-B^2 C^2/32=23451/40960>1/2$.

For feasibility and the upper estimate, a terminal perturbation of width $K\sqrt\varepsilon$ and height scale $K\varepsilon^{3/2}$ can have jerk at most $1/2$ by taking $K$ large. It fixes the two terminal expansion data, changes age and momentum by $O(\varepsilon^2)$ and has squared $L^2$ norm $O(\varepsilon^{7/2})$. The terminal momentum derivative kernel is $-Cp_*q/a_*^2$ for the adjoint $q(T)=0,q'(T)=-1$. This kernel is nonconstant on the interior since it vanishes at the right endpoint and is negative just inside. Two interior bumps therefore give a nonsingular correction to age and momentum, with amplitudes $O(\varepsilon^2)$ by the implicit function theorem. They preserve strict slack for sufficiently small perturbations. The reversed lower estimate from the unit-length scaling of the last $\sqrt\varepsilon$ is also valid, since the scaled derivative at zero equals $-1$ and the third derivative is bounded. Vanishing $L^2$ norm would force a $C^2$ subsequential limit zero by the bounded Taylor remainder and polynomial norm equivalence.

Attainment follows by compactness. Coercivity and the test history give $\|a-a_*\|_2=O(\varepsilon^{7/4})$ for every minimizer, hence convergence in $C^2$ by compactness. All positivity and pressure constraints are consequently inactive for small perturbations.

For any finite list of alternative bounded controls use nonnegative mixing weights near zero and the independent free increment of $A$. The endpoints and cost are differentiable on an open neighborhood in these variables. In the finite-dimensional Fritz John rule the gradients of the active weight bounds are independent. Thus some endpoint or cost multiplier is nonzero. Normalizing that five-vector, compactness and the finite intersection property give one choice for all controls. The corrected formula now gives $\phi(0)=0$ and $j=-\operatorname{sgn}\phi$ almost everywhere off the zero set.

Along a convergent subsequence of normalized multipliers, $\phi$ converges in $C^5$. A nonzero limit on a subinterval would force $a''$ to have constant slope $+1$ or $-1$ there, contradicting convergence to $a_*''$. Thus the limit vanishes, and **the corrected terminal derivatives** give $b,c\to0$. Then $Cp_*\chi=\alpha a_*^2$ in the limit. If the limiting $\lambda$ were zero this would force $\alpha=0$, then $\chi=0$ and also $\gamma=0$, contradicting normalization. Rescaling to $\lambda=1$ is legitimate. The limiting adjoint is strictly positive, $\chi_*=p_*(T)a_*^2/(B^2p_*)$.

## 3. Interior, junction and fixed-history equation

Let $P=p\chi$ in this paragraph. The corrected function belongs to $W^{6,\infty}$ and satisfies $\phi^{(6)}=-k(t)j+R(t)$, where $k=2CP/a^3$ and
$$
 \frac RC=\frac{P'''}{a^2}-\frac{6P''a'}{a^3}
 +3P'\left(\frac{6a'^2}{a^4}-\frac{2a''}{a^3}\right)
 +P\left(\frac{18a'a''}{a^4}-\frac{24a'^3}{a^5}\right).
$$
Both coefficients are Lipschitz because $P'''$ only uses derivatives of $a$ through $a'$. They converge uniformly to $k_*>0$ and $R_*=k_*j_*$. This gives the uniform strict inequality $\phi\phi^{(6)}\ge c_0|\phi|$ and the uniform bound on $\phi^{(6)}$ for all sufficiently small perturbations.

The expression $E=\phi\phi^{(5)}-\phi'\phi^{(4)}+\phi''\phi'''$ has derivative $\phi\phi^{(6)}+(\phi''')^2$. Scaling time by $e^{1/7}$ and height by $e^{6/7}$ sends a level segment $e\le|E|\le2e$ to $1\le|E_{\rm scaled}|\le2$ and leaves the sixth derivative bound unchanged. Its scaled $L^1$ integral of absolute height is bounded, while a unit subinterval has that integral bounded below by Taylor compactness in $C^5$. Summing the resulting lengths over the dyadic levels of both signs leaves only $O(\|E\|_\infty^{1/7})$ length outside the zero interval. This gives an interval containing $T/2$ on which $\phi=0$. Off it, accumulation of zeros would imply vanishing through order five and hence $E=0$. This includes one-sided accumulation at $T$ if $E(T)\ne0$.

On the zero interval $p\chi=\alpha a^2/C$. The constant Wronskian gives $p'/p=a'/a+M/a^2$ and the Riccati equation gives $a''=C-M^2/a^3$, with $M\to L$. Thus there is uniform slack, and the right endpoint $\tau$ is intrinsic. The continuation of this interior history differs from $a_*$ by $O(\varepsilon^{7/4})$ in $C^3$ on the whole interval. Indeed the two initial data at $T/2$ and the parameter $M^2$ have injective differential into $L^2[T/3,2T/3]$ by the linearized acceleration equation. The differential is bounded below on the finite-dimensional unit sphere. This supplies the local inverse bound at the reference used in §7. The terminal velocity mismatch therefore excludes $\tau=T$.

Finite switching to the right would give one weak sign immediately after $\tau$. All derivatives through five vanish at the junction. Integration of the strict sixth-derivative sign makes the sign strict and prevents a subsequent zero. The single saturated departure from the smooth continuation would then require $T-\tau\asymp\sqrt\varepsilon$ by the velocity constraint, but create a position error at least $(T-\tau)^3/12$, contradicting $O(\varepsilon^{7/4})$. Thus the infinitely many switches accumulate only at $\tau$.

For each fixed such history, $R(\tau)=k(\tau)d$ by continuity from the interior. Dividing by the positive $k(\tau)$ gives exactly
$$
 u(x)=\phi(\tau+x)/k(\tau),\quad u^{(j)}(0)=0\ (0\le j\le5),
 \qquad u^{(6)}=\operatorname{sgn}u+d+O(x)
$$
almost everywhere near zero. There is no need for a rate in $\varepsilon$ for this last remainder. The sign of $u$ is positive where $j=-1$, fixing the indexing convention. I get $V^2=2191/1600$ and $d_*^2=19719/39062500$, strictly between $0.022^2$ and $0.023^2$. The convergence $d\to d_*$ puts every sufficiently small minimizer in the certificate's range.

## 4. Local limits and certificate

The first sixfold integral estimate yields $\liminf a_i\ge1-((1+|d|)/2)^{1/6}>1/10$. The dyadic length argument from zero to $x$ gives $E_u(x)\ge c_1x^7$. For the additional expression $H$ in the limits proof, $H'=O(x)u'=O(x^6)$, so $H=O(x^7)$. Under sixth-order blow-up $E$ scales by the inverse seventh power and $H$ by the inverse sixth power. Thus $E_U(x)>0$ for positive $x$ and $H_U=0$. The ratio bound supplies zeros to both sides at every scale of the limiting function. At a multiple zero one can orient $A=U''>0$, $B=U'''>0$ and then $U^{(4)}=B^2/(2A)$. A nonnegative fifth derivative excludes a later zero, whereas a nonpositive fifth derivative excludes an earlier one by the strictly positive quadratic with discriminant $-B^2/72$. This verifies simplicity and the ensuing separation from ratio one.

At a stationary parity pattern, scaling at successive switches fixes the two signed interval polynomials and gives the equations for $F$. The prescribed pair solves the local residual equations because $B+C=Q$ in the certificate's polynomial notation and $B-C-u(B+C)=2000(J-J^\top)-(45+u)Q$. The endpoint polynomial identity $P_{r,s,d}(r)=-r^6P_{s,r,-d}(1)$ follows by scaling and negating the prescribed forcing, even before checking the signs. It is therefore legitimate to test only the five interior Bernstein coefficients at each orientation after matching.

I ran the standard-library certificate in the limits directory with Python 3.14.11 using `python -B check.py`. It returned the recorded 129 nodes and depth 14, and both local tests passed. I also checked the centered polynomial construction against direct rational evaluation of the original sums. For both orders of the two centers I used $x,y=0,\ldots,18$ in the affine substitutions and $z=0,\ldots,6$ in the interval polynomial. At each point I tested $A,B,C$ against the formulas from $QF$ and the seven-coefficient generating polynomial against
$$
 (1+z)^6 Q\left[F(r,s)X^6-
 \sum_{k=1}^6(-1)^k\binom6k\frac{\rho^k-r^k}{1-\rho^k}X^{6-k}\right],
 \qquad X=\frac{r+z}{1+z},
$$
including the common factor $10^{180}$. These rational identities passed. This grid is unisolvent since the cleared degrees in $x,y,z$ are at most $18,18,6$. The interpolation points need not lie in the parameter box. Recomputing the absolute centered coefficient sums gives image bounds below $0.657$, derivative row sums below $0.0061$, and interior coefficient relative variations below $0.00988$. Finally the entire prescribed box gives $0.33117231114\le rs\le0.33174808264$.

The finite checks here concern the algebra of the local certificate. The reduction, multiplier correction and limiting arguments are analytic. This review does not by itself prove convergence of the actual switches to the stationary pair or control cumulative scale drift.

## 5. Verification of the corrected introduction

I checked the revised introduction on 27 December 2026. The SHA-256 of the reviewed introduction source is

    2ba099e12bf66da941e6ae015f4e6d3362a0848ff6b1e495f0216469d793e2d7

The section “The variational input and a correction” explicitly replaces the endpoint terms as required in Section 1 above. Its adjoint terminal signs reproduce $\lambda\,\Delta p'(T)+\gamma\,\Delta p(T)$. Substitution of the free initial acceleration and control increments gives the same $\phi(0)$ and $\phi(s)$ as the direct variation. In particular the formula implies $\phi(T)=0$ and its first two terminal derivatives recover $-c,b$. These are sufficient to eliminate both endpoint multipliers in the zero-function limit and to justify normalization by the positive cost multiplier.

I also checked the connection to (G2). The polynomial correction contributes nothing to $\phi'''$. The coefficients of $-j$ and the remaining term in $\phi^{(6)}$ are Lipschitz and have values $k(\tau)>0$ and $k(\tau)d$ at the junction, respectively. With the zero jet through order five and the sign rule, division by $k(\tau)$ gives the stated positive-side equation for each fixed history, including its error order and the orientation of the switches. The corrected introduction resolves the endpoint defect identified in this audit.

# Independent review of the global convergence step for PC-91085

**Verdict.** I found no blocking defect in the proof of (G1). It identifies the limits of the successive ratios for every fixed sufficiently small positive perturbation and every minimizing history satisfying the switching law of [Zhang and Cui, §§5–8](https://github.com/DelicateNorman/growth-switching-law/blob/6e0154acc3878c11f740a7204fa68c6fb7a006c7/proof.tex#L171-L288). The proof uses a signed self-similar comparison solution. It does not assume that the rescaled limits are periodic. Summability of the errors and the amplitude in [the question](https://github.com/OpenRSI-Foundation/physics-commons/issues/9503) require the separate rate argument.

This is an independent AI mathematical review. The reviewed files have the following SHA-256 digests.

| File | SHA-256 |
|---|---|
| global/global.md | 27bd72bed99b021eb0f79909ca8f0cc7197dcdf61262e456e299c5280cc515e5 |
| global/check_global.py | 0b977f4cd4c4a50de84aa56d334e8de59761eec0ea4c0e72c90e4324914b7274 |
| prior.tex | bae338aa22c62feebd9e9adccb23f382cd7dfbb6e88a81d1e0c4ee1a6617c60f |

## Passage to a complete limiting profile

The dyadic estimate applies after fixing the history and dividing by its own positive coefficient at the transition. The expression $\mathcal E$ scales with power seven because every product uses a total of five derivatives of two functions scaling with power six. Summing the dyadic lengths from zero up to $\mathcal E(x)$ gives $\mathcal E(x)\ge c x^7$. This bound prevents a zero limiting orbit and rules out any accumulation of zeros at positive scaled times by Rolle's theorem.

The sixfold integral at an outer switch gives the required lower bound on the ratio of the preceding distance to the outer distance. The sign on the last open arc is fixed up to isolated zeros of measure zero. In rescaled coordinates, any prescribed interval $[y,Ky]$, $y>0$, eventually lies in the expanding domain and contains at least one switch. Uniform convergence consequently gives a zero of the limit there. This conclusion precedes the proof of simplicity and needs no assumption that limiting signs change at these zeros. On compact subintervals avoiding zeros, the forcing converges uniformly in essential supremum to the frozen forcing. The bounded sixth derivative yields the distributional equation there and the isolated zeros do not affect its almost-everywhere interpretation.

## Contact and regularization

The integration-by-parts sign is essential. For a change $h$ having zero endpoint traces through order two, $\int Y'''h'''=-\int Y^{(6)}h$. The subgradient of $|Y|+dY$ cancels this term even on intervals of rest, using $|d|<1$. Thus the cost difference is at least $\|h'''\|_2^2/2$. With the traces fixed this controls the full $H^3$ difference. Prescribing each solution's own endpoint second derivative is legitimate even when the two second derivatives differ.

The regularized and original integrands differ by at most $\eta$. Minimality for the smoothed problem bounds the excess original cost by $(b-a)\eta$. This gives strong $H^3$ convergence. The regularized equation bounds the sixth derivative uniformly, giving compactness through order five via the Taylor polynomial on the fixed interval. No bound uniform in $\eta$ on the derivative of the smoothed sign is necessary.

For each fixed $\eta$, the difference satisfies a scalar linear equation with continuous nonnegative coefficient. In the ordered three-row determinants a wrap from row five to row zero passes two rows, so its sign is positive. Terms with repeated rows are zero. The transition system therefore preserves nonnegativity. Even with all wrap coefficients zero, the nine increments from $(0,1,2)$ to $(3,4,5)$ give a positive integral term. Hence the denominator in the contact ratios is strictly positive. Equal terminal values and slopes kill the first two coordinates in the expansion of the higher rows in the first three. The sign of the third coordinate is exactly the sign of $D_{01j}/D_{012}$. Taking the limit in the resulting inequalities avoids any need for convergence of the determinant ratios themselves.

If the second derivative of the difference at contact is positive, all higher differences through order five are nonnegative there. Monotonicity of the sign graph then preserves the order to the right. The lower quadratic bound prevents a return to equality. Reversing the roles gives the opposite case. In comparison with the zero solution this excludes any multiple positive zero, since equal second derivatives imply equality throughout the past and unequal ones preclude later zeros.

## Strict order, phases and matching

For a fixed translation of the departure point, the ordering set is open by continuity at the time when all six inequalities hold. If it is nonempty it contains two distinct phases. Their positive arcs have the same proper length on the log circle and differ on a set of positive measure. The union therefore has excess length $\Delta>0$ over any single arc. For every ordered third phase, at least that much of the union lies outside its own positive arc. Away from isolated endpoints this produces a difference of two in the sixth derivatives because the two equations have the same bias.

The chosen log period corresponds to ordinary length weighted by at least $e^{-2H}(x-c_0)$ per unit log length. The distance factor in the integrated kernel is at least $(1-e^{-H})(x-c_0)$ on this period. The resulting six bounds in (G6) depend on the two fixed phases through $\Delta$. The time beyond which they hold can vary with the third phase. This suffices, since continuity of the six normalized jets on the compact phase circle gives the same positive neighborhood radius at every ordered phase. An ordered phase sufficiently close to any closure point brings that point into the ordering set. Connectedness and a finite covering by positive arcs would then force strict positivity of the limit at all sufficiently large times, contradicting its recurring zeros. Negation reverses the order while preserving the common-bias comparison with bias $-d$.

The exponent $1/5$ in slope matching follows from the scaling of the first derivative. The translation is free at this stage since both profiles extend by rest to a common earlier interval and satisfy the same inclusion. Unequal second derivatives at the matched zero first give strict value order. At a subsequent simple zero of the comparison solution, continuity gives a nonempty neighboring interval of opposite signs. Integrating the resulting strict difference in forcing makes all six jet inequalities strict, which was just excluded. Equal second derivatives force the pasts to coincide by strict convexity. Different departure times would then imply a forbidden initial zero interval for one profile. A common simple zero determines the next sign and the constant sixth derivative, so equality propagates over all subsequent arcs.

Finally the even-indexed switch is a crossing from positive to negative as distance increases. Normalizing that switch to one fixes the phase of the self-similar profile. Its three consecutive zeros $1,r,rs$ have disjoint neighborhoods where the derivative stays away from zero. The $C^1$ convergence of the rescaled functions gives precisely one switch in each neighborhood, while the compact intervening sets have no further zeros by uniform convergence. This controls the indices as well as the positions, proving (G1) on the full sequence.

## Checks and scope

The supplied global checker ran successfully. It counted 20 ordered minors, 36 transitions including six wraps and 42 nonwrap paths from $(0,1,2)$ to $(3,4,5)$, consistent with the explicit zero-feedback determinant $42/9!=1/8640$. The polynomial contact checks and 26,588 finite-circle comparisons also passed. These checks apply to finite identities. The continuum comparison and the uniform phase argument depend on the proof above.

The comparison solution used by the proof is supplied by the original local certificate. The companion stationary-pair certificate independently checks the same local existence and interval signs. A count of self-similar families for the [unbiased Fuller equation](https://geodesic.mathdoc.fr/item/SM_1996_187_12_a0/) alone does not settle convergence for this biased law. The contact and phase arguments address that distinction.

# PC-91085 — Second independent review of the global argument

27 December 2026, UTC. I independently checked the rescaling, contact comparison, phase argument and return to the observed switches. I found no blocking issue in (G1). This AI review includes a separate integer check of the existence and signs of the comparison solution. The local rate argument has its own review.

| Reviewed file | SHA-256 |
|---|---|
| latest23/91085.json | 253d4977f28c3776f0ccfac3b7a87919ab863f0a62496f78b5075462a8ab01b1 |
| cosmo85/prior.tex | bae338aa22c62feebd9e9adccb23f382cd7dfbb6e88a81d1e0c4ee1a6617c60f |
| cosmo85/global/global.md | 27bd72bed99b021eb0f79909ca8f0cc7197dcdf61262e456e299c5280cc515e5 |
| cosmo85/global/check_global.py | 0b977f4cd4c4a50de84aa56d334e8de59761eec0ea4c0e72c90e4324914b7274 |

## Inputs from the physical problem

The [original question](https://github.com/OpenRSI-Foundation/physics-commons/issues/9503) concerns each fixed small positive perturbation and every minimizer. The local TeX source agrees with the [pinned Zhang–Cui note](https://github.com/DelicateNorman/growth-switching-law/blob/6e0154acc3878c11f740a7204fa68c6fb7a006c7/proof.tex), Git blob 007a2300de679615c6175d06e30db6cef4590ae7. I checked how its Sections 3–8 supply (G2).

The integrated Riccati difference for $z=p'/p-p_*'/p_*$ loses its two linear terms by the age constraint and $\int z=0$. The coefficient in the lower bound for $B^2 z(T)$ exceeds $1/2$ using $T\le1/4$. The terminal velocity adjustment has width of order $\sqrt\varepsilon$ and height of order $\varepsilon^{3/2}$. The two interior adjustments are available because the derivative kernel of $p(T)$ vanishes at the right endpoint and is strictly negative just to its left. Together with compactness this gives convergence in $C^2$ and strict slack in the pressure and positivity conditions. For the first variation, varying initial acceleration contributes $\phi(0)$ and varying the control contributes $\int\phi\Delta j$. The finite-list multiplier argument is consistent with free accelerations and the closed interval of admissible controls. The limiting multiplier of the cost is positive as a zero value would force all normalized multipliers to vanish.

The sign rule gives $j=-\operatorname{sgn}\phi$ off the zero set. Three derivatives of $\phi'''=Cp\chi/a^2-\alpha$ give the term $-2Cp\chi j/a^3$ and a remainder depending on $a,a',a''$ and the smooth linear equations for $p,\chi$. These coefficients are Lipschitz, including across the departure time. The interior relation fixes the remainder at departure as $kd$ with $k>0$. Thus division by $k$ gives the stated bias and an $O(x)$ error. The first six traces of $\phi$, orders zero through five, vanish by continuity from the interior. The endpoint mismatch argument in Section 7 uses the strict separation of orders $\varepsilon^{3/2}$ and $\varepsilon^{7/4}$. This supplies actual switches approaching zero. The energy identity excludes accumulating zeros at any positive distance. These inputs allow isolated zeros that do not change sign before taking limits.

## Compactness and persistence of oscillation

With $e>0$, the change of time by $e^{1/7}$ and height by $e^{6/7}$ divides each product in the energy by $e$ and keeps the sixth derivative bounded. The scaled $L^1$ bound on a dyadic energy interval is $1/m_0$. A unit subinterval with arbitrarily small integral would give a vanishing $C^5$ limit by the Taylor remainder bound and finite-dimensional norm equivalence. This contradicts the lower bound on the scaled energy. Summation over dyadic intervals gives the stated uniform lower bound $c x^7$. It passes to the limit since the same scaling law applies to the rescalings by $\lambda_i$.

At consecutive switches $a<b$, the lower bound on the final contribution and upper bound on the preceding contribution imply $(N+m_0)(b-a)^6\le N b^6$. This gives a common upper bound $K$ on $b/a$. For each fixed $y>0$, a switch lies between $\lambda_i y$ and $K\lambda_i y$ for all sufficiently large $i$, by taking the first one at or above $\lambda_i y$. Uniform convergence therefore gives a zero of $W$ in $[y,Ky]$. This conclusion needs no upper bound on the number of switches in that interval.

The lower energy bound excludes any cluster of positive zeros by successive applications of Rolle's theorem. The zero set on the positive half-line has measure zero. On compact subintervals of its complement, signs stabilize, and integration or passage to distributions gives (G4). The sixth derivative remains bounded up to zero. Consequently no forcing concentrated at a contact or at the origin has been introduced.

## Contact comparison

On any finite interval with fixed endpoint values through derivative two, subtract the value of the nonsmooth functional at a solution from its value at a competitor with difference $h$. The subgradient $Y^{(6)}-d$ gives a lower bound whose linear part is
$$
 \int (Y'''h'''+Y^{(6)}h)=0.
$$
The remaining bound is $\|h'''\|_2^2/2$. It controls $\|h\|_{H^3}^2$ by the three zero traces at the left endpoint. This verifies uniqueness, including for solutions extended by zero before departure, since $-d\in[-1,1]$.

Smoothing with $\sqrt{Y^2+\eta^2}$ raises the functional by at most $\eta(b-a)$ uniformly. Applying the preceding lower bound to the smoothed minimizer yields $\|h'''\|_2^2\le2\eta(b-a)$. Its Euler equation gives a uniform sixth derivative bound $1+|d|$. The Taylor argument then upgrades convergence to $C^5$. The smoothed functions retain precisely the prescribed low endpoint traces. Their initial derivatives of order three and higher are allowed to vary, as required by the three-column propagation matrix.

For fixed $\eta>0$, the secant coefficient obtained by averaging $f_\eta'$ is nonnegative and continuous. All third-order minors obey a cooperative system because increasing the last index from five to zero requires two interchanges to put distinct rows back into order. The initial minor $D_{345}$ equals one. Even the evolution with zero feedback gives $D_{012}(b)=(b-a)^9/8640$ by the determinant of the integrated monomials. Nonnegative extra terms can only increase it. This justifies division in the contact formula. If the difference of the first two terminal traces vanishes, expressing row $j$ in the basis of rows $0,1,2$ gives coefficient $D_{01j}/D_{012}$ on row 2. The signs of the resulting derivatives persist under $C^5$ convergence. No uniform bound on the secant coefficients as $\eta\to0$ is needed.

A strict second derivative difference determines the sign immediately to the right of contact. While the difference is positive its sixth derivative is nonnegative almost everywhere, including when one solution is on its zero segment, by monotonicity of the multivalued sign. The integrated quadratic lower bound then prevents a return to zero. The reversed argument applies to negative differences. Comparing with the zero solution excludes any multiple positive zero of $W$, using its positive past energy for the equality case and arbitrarily distant future zeros for the two strict cases.

## Phase comparison and recovery of the ratios

The frozen profile is the sixfold integral from rest of the prescribed two-sign schedule. Its self-similarity matches all derivatives through order five across the joins when extended to all positive times. The quantities $y^{j-6}P_\theta^{(j)}(c_0+y)$ are continuous periodic functions of $\log y-\theta$ for $y>0$. This uniform continuity holds for all six components, including at the switches.

Strict order of all six components persists by the sign inclusion. If the open set of ordered phases were nonempty, choose two distinct phases in it. Their positive arcs on a period have a union of length $p+\Delta$, where $p$ is the length of one arc and $\Delta>0$. Removing the positive arc of any third ordered phase leaves length at least $\Delta$. Beyond the three ordering times, $W$ is positive there and the third profile negative, apart from isolated endpoints. On the period $[e^{-2H}y,e^{-H}y]$ relative to the common translation, this gives ordinary length at least $e^{-2H}y\Delta$. The integral kernel for derivative $j$ on that period is at least $((1-e^{-H})y)^{5-j}/(5-j)!$. The forcing difference is two and has no negative contribution later than the ordering time. These facts give (G6) with constants independent of the third phase. A threshold time depending on that phase suffices, since membership asks only for one time of strict order. Hence each ordered phase has a neighborhood of a common positive radius inside the set. This makes the open set closed as well. The full circle would force eventual positivity by a finite cover, contradicting future zeros. Negating both solutions gives the complementary exclusion.

Matching a simple zero with one of the same orientation uses a fifth root because the derivative scales as the fifth power. The translation can have either sign. The contact comparison starts before both departures. A strict second derivative inequality gives strict value order for all later times. At a later switch of the comparison solution, continuity supplies a neighboring interval with opposite signs. Integrating the strict forcing difference there produces strict order in all six components, which the phase argument forbids. Equality of second derivatives forces equality throughout the past interval. Different departure times would leave a zero interval for one function after the other had already departed, an impossibility by the energy bound and the explicit comparison profile. Equality extends forward across each simple zero because its derivative determines the next sign and the equation then has constant right-hand side.

Finally, for the scaling at even switches the zero at one has negative slope in the limit by the sign convention, simplicity and $C^1$ convergence. This fixes the scale modulo $\rho$. Uniform convergence away from three disjoint zero neighborhoods and strict derivative signs within them rule out extra switches or tangencies. Thus the first two smaller switch positions approach $r$ and $rs$ along every convergent subsequence. Dividing gives the second ratio $s$, with $r>0$. This proves the entry hypothesis of the local rate argument for the actual fixed minimizer.

## Exact and finite checks

I ran `python -I cosmo85/global/check_global.py` with Python 3.14.11. All checks passed, covering 20 minors, 36 positive transitions, 6 wrap terms, the zero-feedback propagation matrices, contact coefficients and 26,588 finite-circle comparisons. The continuous comparison is justified by the argument above.

I also checked the frozen comparison profile using the [pinned parameter data](https://github.com/DelicateNorman/growth-switching-law/blob/6e0154acc3878c11f740a7204fa68c6fb7a006c7/bench.json) and the equations in Sections 8–9 of the note. I read the [original certificate](https://github.com/DelicateNorman/growth-switching-law/blob/6e0154acc3878c11f740a7204fa68c6fb7a006c7/certify.py). For this review I implemented the following independent check with Python integers, avoiding its external algebra dependency.

Set $r=(583030+250x)/10^6$, $s=(568513+250y)/10^6$, $d=(45+u)/2000$ on the unit cube in absolute value. Multiply both endpoint polynomials by $Q=\prod_{k=1}^6(1-(rs)^k)$. I expanded the resulting polynomials by binomial coefficients after clearing the common denominator $2000(10^6)^{48}$. With $J$ the two-by-two derivative at the center and $H$ the two cleared endpoint equations, the coefficient sums for $(x,y)-J^{-1}H$ were below $0.65819,0.64540$, respectively. The sums of absolute derivative coefficients in $x,y$ were below $0.00884,0.00902$. Both comparisons were made by integer cross multiplication.

For the signs on each arc starting at $a=r$ or $s$, I computed the Bernstein ordinates $B_h$ of the cleared polynomial at $v=a+(1-a)z$ directly in degree six. For a monomial $v^p$ its contribution factor is
$$
 \binom6h^{-1}\sum_j\binom pj\binom{6-p}{h-j}a^{p-j}.
$$
For $h=1,\ldots,5$, the constant coefficient of $6B_h-(6-h)B_0-hB_6$ was positive and the sum of absolute nonconstant coefficients divided by it was below $0.67835$ on the first arc and $0.75913$ on the second. At the matched pair both endpoint values vanish, so the interior arc signs are strict. The comparison checks therefore include the full bias interval $[0.022,0.023]$.

For context, [Borisov's abstract](https://www.mathnet.ru/eng/sm176) counts self-similar families in an unbiased model. The [cyclic sign-variation paper by Ben-Avraham et al.](https://arxiv.org/abs/1807.02779) provides background for positive minor systems. The present argument directly derives the required contact and phase comparison. I make no claim of an exhaustive priority search.

# PC-91085 — Independent review of the local rate argument

27 December 2026, UTC. This independent AI review covers the argument from eventual control of the ratios to asymptotics for the switch distances. I found no mathematical obstruction to this implication. Entry into the neighborhood is addressed separately in the global argument.

## Scope and sources

I checked the local statement against [the original issue #9503](https://github.com/OpenRSI-Foundation/physics-commons/issues/9503) and the [pinned note by Zhang and Cui](https://github.com/DelicateNorman/growth-switching-law/blob/6e0154acc3878c11f740a7204fa68c6fb7a006c7/proof.tex). The local copy of that note matches Git blob 007a2300de679615c6175d06e30db6cef4590ae7. The prior work supplies the sign convention and the normalized sixth derivative in Section 8, as well as the candidate pair in Section 9. Section 8 explicitly leaves control of cumulative drift open.

| Reviewed file | SHA-256 |
|---|---|
| latest23/91085.json | 253d4977f28c3776f0ccfac3b7a87919ab863f0a62496f78b5075462a8ab01b1 |
| cosmo85/prior.tex | bae338aa22c62feebd9e9adccb23f382cd7dfbb6e88a81d1e0c4ee1a6617c60f |
| cosmo85/rate.md | 661a9b2a81b0ee4e60f92de9ceaf1b96bba31ad59f39561d0f7b911979246349 |
| cosmo85/check.py | 671e5550090efe73311cb3ed66664761dbc05fe473224c2be814719a8a7110a2 |

## Normalization of the switch relation

Let $U(x)=\phi(\tau+x)/k$ in the notation of the prior note. The prescribed $j=-1$ gives $U>0$ almost everywhere on the first indexed interval. Isolated nonswitching zeros do not affect integration. On $0<x<\ell_i$, the sign multiplied by $(-1)^i$ is the initial value 1 plus jumps $2(-1)^j$ on the prefixes $x<\ell_{i+j}$ for $j\ge1$. The weight for a sixth derivative integrated from rest is $(\ell_i-x)^5/120$. Its full integral is $\ell_i^6/720$, and a prefix of relative length $Y$ has normalized weight $1-(1-Y)^6$. An error bounded by $C x$ contributes at most $C\ell_i/7$ after normalization.

Once inside the proposed neighborhood, $Y_{i,j}\le(3/5)^j$, so the series of integrated prefix magnitudes converges. For the alternating reference starting at an even index, summing $(-1)^jY_{i,j}^k$ gives $(\rho^k-r^k)/(1-\rho^k)$. Thus the prefix sum with factor two equals $-2F(r,s)$, and the odd case exchanges $r,s$. The constant bias is $+d$ at even indices and $-d$ at odd indices. The log interpolation derivative of each normalized prefix is $6g(Y_{i,j})\sum_{k<j}z_{i+k}$. Division by $-12$ therefore produces the exact displayed sign $(-1)^{j+1}$. Absolute convergence of the differentiated sum follows from bounded logarithmic errors and $\sum j(3/5)^j<\infty$.

## Independent arithmetic check

I ran `python -I cosmo85/check.py` from the parent directory of cosmo85 using Python 3.14.11 with assertions enabled. All three checks passed. I separately read only the 17 proposed matrices as input to an independent calculation with rational numbers. I formed scalar coefficients for starting parity $a$ by reverse summation over $k=39,\ldots,0$,
$$
 C_a(k)=\sum_{j=k+1}^{40}(-1)^{j+1}g\left(\prod_{h<j}c_{(a+h)\bmod 2}\right).
$$
For error coefficients I accumulated the maximum absolute deviation for each term using the two interval endpoints and the projection of $1/6$ onto the interval. The omitted absolute row sum is bounded by
$$
 (3/5)^{41}\left(\frac{41}{1-3/5}+\frac{3/5}{(1-3/5)^2}\right)<8.522\,10^{-8}.
$$

In scalar coordinates let $b_a(i)$ be the multiplier from site $i$ into row $a$ of block zero. It equals the matrix entry of row $a$, column $i\bmod2$, shift $\lfloor i/2\rfloor$, including division by $10^7$. Its support is $-10\le i\le23$. I evaluated the residual directly at sites $-10\le h\le62$ by
$$
 \mathbf1_{h=a}-\sum_i b_a(i) C_{i\bmod2}(h-i),
$$
taking $C$ to vanish outside $0,\ldots,39$. The weight of a site $h$ is $q^{-\lfloor h/2\rfloor}$ since a component at block $n+t$ is divided by $q^{n+t}$ and measured at block $n$. In the perturbation sum the corresponding site is $a+k$. For a weight interval one takes the larger endpoint value separately for each shift. These formulas include negative shifts and the carry from an odd input index.

I checked all twelve strict inequalities of the manuscript table in exact arithmetic. The values below are rounded for display. The final column is the bound from the residual plus the product of the first two bounds.

| Weight | Multiplier | Perturbation | Finite residual | Combined bound |
|---|---:|---:|---:|---:|
| 1 | 320.635166600 | 0.0025806960 | 0.0000510170 | 0.827512923 |
| 2 | 277.178853812 | 0.0013914595 | 0.0000194505 | 0.385702599 |
| 3 to 3.1 | 311.124400933 | 0.0011673933 | 0.0001422208 | 0.363346755 |

The numerical construction of the multiplier plays no role in these checks. The supplied script asserts contraction and displays upper bounds for the other entries. The independent comparisons checked the individual printed thresholds in the manuscript as well.

## Two-sided extension and the amplitude

The interpolated coefficients are fixed for the particular sequence under consideration. Hence ordinary linear operator estimates apply even though the coefficients depend on the chosen sequence. The variable rows are bounded by the same row sums and the negative rows coincide with the truncated center operator. Submultiplicativity for the weighted supremum norm thus gives a strict contraction for $I-B\mathcal A$ in each space. Only a left inverse is required.

Zero extension of $X$ to negative blocks creates at most 20 nonzero negative blocks in $Y=\mathcal A X$, because the largest center shift is 20. On the positive side $\ell_{2n}\le\ell_0(3/5)^{2n}$. Therefore $Y$ is in both initial spaces, while $X$ is initially known to be bounded. The expansion for $X$ follows by telescoping the unweighted series, and its finite partial sums are identical in both spaces. Coordinate evaluation is continuous for each fixed index in either norm. This proves decay $O(2^{-n})$ without assuming it in advance.

Absolute summability then gives a finite positive amplitude and $\ell_{2n}=O(\rho^n)$. Even the enlarged radius $0.000260$ puts the product in $[0.33116080081,0.33175960317]$, so $1/\rho\in[3,3.1]$. The same argument at this weight gives an $O(\rho^n)$ bound on the logarithmic errors in both parities. The tail sums have the same rate. Exponentiating yields the claimed relative error for both distance subsequences, with an extra factor $r$ for odd indices. Restoring $m$ discarded pairs multiplies the amplitude obtained after reindexing by $\rho^{-m}$. This is a result for each fixed sufficiently small perturbation and minimizer, as requested.

# Independent proof review of PC-091085

**Verdict.** I found no blocking gap in the affirmative answer to [issue 9503](https://github.com/OpenRSI-Foundation/physics-commons/issues/9503). The argument supports the stronger relative error $O(\rho^n)$ for each fixed sufficiently small positive $\varepsilon$ and each minimizer, using its own $d$. The amplitude may depend on the minimizer and the indexing. The review concerns the stipulated growth model.

## Attempts to break the argument

1. **Dependence on the [pinned note](https://github.com/DelicateNorman/growth-switching-law/blob/6e0154acc3878c11f740a7204fa68c6fb7a006c7/proof.tex).** Section 5 as printed has incorrect endpoint terms. Varying $a'''$ gives $b(T-s)^2/2+c(T-s)$, as corrected in the solution. This gives $\phi(0)=0$ by free initial acceleration, $\phi(T)=0$ identically and $\phi'''=-G$. The finite-list multiplier argument survives. I checked the coercive estimate, the two independent interior adjustments and compactness in §§3–4. Normalization excludes a limiting abnormal multiplier. The uniform sign bound, dyadic estimate and interior continuation in §§6–7 then apply. The velocity mismatch forces $\tau<T$. If $\phi$ kept one weak sign on $(\tau,\tau+\delta)$, six integrations would make that sign strict through $T$, contradicting $\phi(T)=0$. The Lipschitz remainder gives (G2) with the actual bias. I obtain $d_*^2=19719/39062500$.

2. **Loss of oscillations in the limit.** The energy lower bound survives rescaling and prevents a vanishing interval or an accumulation of positive zeros. The lower bound on consecutive ratios supplies zeros in every $[y,Ky]$ in the limit. Uniform sixth-derivative bounds give local $C^5$ compactness. Away from isolated zeros the sign stabilizes, so no assumption on the convergence of sign functions at a zero is needed.

3. **Contact and rigidity.** Regularization preserves endpoint traces through order two. The cost estimate bounds the squared $L^2$ error of the third derivative by $2\eta(b-a)$, and compactness upgrades convergence to $C^5$. For each regularized problem the cyclic row replacement has positive sign. The paths without a wrap alone give $D_{012}(b)\ge(b-a)^9/8640$. Thus the contact estimate passes to the limit without an integrability assumption on a secant of the discontinuous sign law. In (G6) two fixed distinct ordered phases give a positive excess of log length over any single phase. The normalized derivative gaps are uniform even though the starting time varies. This suffices for closedness of the ordered set. A strict curvature difference at matched value and slope would force strict order of the value and derivatives through order five after a later sign disagreement. Equality of the past then fixes the translation. Simplicity and $C^1$ convergence exclude hidden extra switches near the three limiting zeros and fix the parity.

4. **Cumulative drift.** A forcing error bounded by $Cx$ contributes at most $C\ell_i/7$ to the normalized switch equation. The geometric majorant justifies termwise interpolation. Extending the negative rows by the finite stencil gives finite support of the forcing on negative indices. The identical Neumann partial sums converge coordinatewise in both norms. Weight 2 first gives summable logarithmic errors and a positive finite amplitude. Only then is the forcing known to admit weight $1/\rho$, giving the stated rate. This avoids assuming the target decay in advance.

## Arithmetic and scope

Running `python -B check.py` under Python 3.14.11 passed. The three contraction bounds rounded upward were $0.827513$, $0.385703$ and $0.363347$. The run covered 20 minors and 129 dyadic cells through depth 14, with eight cells inside the local box. The finite-circle tests are diagnostics. The extra global algebraic exclusion is unnecessary for the rigidity argument.

I also recomputed the bounds separately with exact arithmetic. Using the supplied multiplier table, I indexed the convolution by scalar offsets and bounded $g$ variations by the maximum of $|g'|$ on each product interval times its maximum deviation from center. Checking the endpoints and $1/3$ when included gave bounds $0.828579$, $0.386280$ and $0.363900$. Clearing the two matching equations with $\prod_{k=1}^6(1-\rho^k)$ gave an image bound $0.6581856$ and derivative row bound $0.0090185$. With this different denominator, the ten interior sign coefficients after eliminating the bias had relative variation below $0.012$.

This is an analytical review with finite arithmetic checks. I did not formally verify the continuum proof or assess priority. The problem snapshot uses PC-091085 and the solution abbreviates it to PC-91085. Both identify issue 9503.

## Reviewed files

| File | SHA-256 |
|---|---|
| 91085.json | 253d4977f28c3776f0ccfac3b7a87919ab863f0a62496f78b5075462a8ab01b1 |
| prior.tex | bae338aa22c62feebd9e9adccb23f382cd7dfbb6e88a81d1e0c4ee1a6617c60f |
| solution.md | 339617bee748c804a939aaf866ca9610ce061e5bf8679936fc8653755dd200b3 |
| check.py | 37efa63d1ed220284dcdb02fa9f6299133bb84bd2fce8fccb2cf103c2a9d3638 |

## Response to review

The main proof corrects the terminal multiplier terms, recomputes the boundary data, and explains why the zero initial jet and the sixth-order law still apply. The comparison and appendix explicitly use that correction. The paragraph excluding drift now refers to the unweighted contraction estimate. The ID PC-91085 is the issue form of PC-091085, as in the official assignment on #9503. The finite checks support the analytic proof, which is needed in particular for the passage from the comparison solutions to actual minimizing histories.

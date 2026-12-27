# Independent AI review and response

We clarified that the flow adds a nonnegative amount, spelled out the integrated positivity condition, and made the zero-frequency normalization explicit in the appendix. These changes were checked in the final review below.

# Independent technical review of the monotone taper proof for PC-91023

**Assessment.** I found no mathematical obstruction to the affirmative answer to [PC-91023](https://github.com/OpenRSI-Foundation/physics-commons/issues/9058). The construction gives a nonnegative real $L^2(0,1)$ slope with the exact prescribed mass for each sufficiently large contrast. Its error estimate covers the full positive frequency axis. I compared the argument with [Zhang and Cui, §§2–10](https://github.com/DelicateNorman/taper-reflection-constant/blob/e67f3a43783b482229f980eab44dd05ab3eb1a03/proof.tex). They supply the lower bound, the shifted cosine ansatz and the limiting kernel. The sign-preserving realization and the estimates for its nonlinear remainder are the steps that close the gap here.

## Transfer, evolution and an independent check at zero

The determinant is one, so centering the 21 entry of the inverse transfer with its free phase gives $-T_{21}$. The boundary condition gives $r=-T_{21}/T_{22}$ and flux conservation gives $|T_{22}|^2=1+|T_{21}|^2$. Thus no phase or normalization factor enters the cost.

For $U=2\int_0^s p$ and $M=U(1)$, the arguments of the two hyperbolic sines in the kernel are nonnegative and sum to at most $M$. In fact the kernel is at most $\sinh^2(M/2)/\sinh M<1/2$. The denominator stays positive under the evolution, including for seeds that vanish on an interval. Picard iteration preserves the closed cone of symmetric nonnegative functions. The derivative bound gives a limit in $L^2$ at any finite continuation time. No uniform Lipschitz constant as the seed mass tends to zero is required.

With the stated Pauli conventions the three terms of $[C,A]$ are $-2\gamma X$, $2pdY/k$ and $2ip\gamma D/k$. The second cancels the $Y$ derivative, leaving $iD/(2k)-2\gamma X$. At the endpoints the 21 variation involves the **sum** $d(1)+d(0)$, which vanishes by reflection symmetry. This proves constancy along increasing $k^2$ at unit speed. The even entire seed coefficient is an entire function of $k^2$, so the continuation through the threshold introduces no singularity.

As a separate check, put $a=M/2$ and $\Delta=U(u)-U(s)$ for $s<u$. Expanding about zero frequency using two insertions of $ikD$ between zero-frequency propagators gives
$$
B_p(k)=\sinh a-k^2\int_{s<u}\sinh(a-\Delta)\,ds\,du+O(k^4).
$$
Indeed $DXD=-X$ reverses the sign on the middle segment. Odd powers vanish by symmetry. The claimed shift predicts a mass derivative equal to the integral in this formula divided by $\cosh a$. Integrating (3) directly over $s$ gives
$$
\dot a=\int_{s<u}
\frac{\cosh(M-\Delta)-\cosh(M-U(s)-U(u))}{\sinh M}\,ds\,du .
$$
In the second term, symmetry under exchange allows integration over half the full square. Reflecting $u$ there replaces the second cosh by $\cosh\Delta$, since $U(1-u)=M-U(u)$. The numerator difference then equals $2\sinh a\,\sinh(a-\Delta)$ under the integral. The two mass derivatives agree. This check tests both the direction and the scale of the shift at the very frequency where $C$ itself is singular.

## Calibration and integrated cost

Take a bounded measurable kernel with positive integral. For fixed support and kernel, put $\lambda=\|h\|_1/\sqrt R$. The nonlinear remainder at $iR$ is bounded by $e^R(\sinh\lambda-\lambda)$. Relative to $e^R g(i)/(2\sqrt R)$ this is $O_h(R^{-1})$, and the other endpoint contributes the relative term $e^{-2R}g(-i)/g(i)$. The factor two in the inverse hyperbolic sine cancels the factor two in the first term. Continuity and divergence of $a_R$ suffice for exact matching. Any choices of preimages on $[K+1,\infty)$ tend to infinity as $a$ grows, by boundedness on compact intervals.

On the real line Plancherel at frequency $2k$ gives the factor $\sqrt\pi$. The ordered integral over the preceding variables then bounds the remainder in $L^2$ by $\sqrt\pi\|h\|_2(\cosh\lambda-1)$. Multiplying by the sum of the two $L^2$ norms bounds the error in squared modulus in $L^1$. The tail Jacobian is at most one even at the threshold. The oscillatory cross term vanishes because $g^2$ is absolutely integrable. These estimates leave precisely the factor $1/2$ in front of the nonoscillatory integral.

The order of limits matters. For fixed $\delta>0$ truncation converges in $L^2$ and evaluation at $i$ is continuous by pairing with $e^{-u}$. The weighted integral then tends to one as $\delta$ decreases to zero, with integrable majorant $2/[\pi(1+w^2)]$, and $g_\delta(i)=1/\sqrt{\pi(1+\delta)}$. No estimate uniform in the truncation or in $\delta$ is needed after the large-contrast limsup.

## Lower bound and the change to real-line convolution

The half-plane comparison in A.1 applies to the convolution majorant. The exponential-type bound gives uniform derivative bounds on a fixed strip for each pair $F,P$. A positive real-axis infimum keeps $P$ away from zero on a narrower strip. The accumulated Taylor error is $O(t^2/n)$ at fixed $t$, so it vanishes before stopping. Boundedness of the real-axis smoothed logarithm and finite mean exit time justify removing the stopping cutoff.

I checked the three probabilistic inputs. For [Ryznar, Theorem 1.1](https://arxiv.org/pdf/2503.12272#page=1), both the numerator constant and the Lévy mass outside the unit interval are $2/\pi$. [Profeta and Simon, Theorem A(a)](https://arxiv.org/pdf/1501.03926#page=2) gives the stated density at index one and positivity parameter $1/2$. Single points are polar here, so the choice of strict exit in that paper is harmless. [Bañuelos and Méndez-Hernández, Theorem 1.2](https://arxiv.org/pdf/0907.1598#page=4) allows measurable indicators at positive grid times. The Cauchy process is its own symmetrization. Only the interval requires convergence of gridded survival to true survival, which follows from strict exit and right continuity.

In the small-time estimate the three errors have orders $t^{4/3},t^{10/9},t^{10/9}$. Integration to $\eta^{9/19}$ gives $\Delta^2=O(\eta^{1/19})$ for the symmetric difference in A.2. The two square-root losses in comparing the exits give the stated exponent $1/152$. In the near-endpoint case the restart density at distance $b$ is bounded below by $c/b$ throughout the exterior strip at distances $b$ to $2b$. This gives a fixed conditional probability, enough to transfer the unconditional strip bound. The resulting replacement error times $\log a$ tends to zero.

In A.3 the clipped majorant has Lipschitz constant $O_\epsilon(b^{-5/4})$ near the endpoints, within the bound used. At infinity $G_0-\epsilon=O_\epsilon(|y|^{-2})$. Convolution followed by adding the uniform error preserves domination and gives exponential type at most $\sqrt a/L$ after rescaling. In particular $P(0)=O_\epsilon(L^{-1/2}b^{-1/4})$, so $W(0)=a-\log 2+o(1)$. The indicator in the second test controls the supremum even when $F$ is large inside $E$. The discarded lengths give errors bounded by a constant times
$$
\log a\left(\sqrt{m/(Lb^2)}+\sqrt b\right)=o(1).
$$
The remaining multiplicative loss costs $O(b^2m)=o(1)$. Finally the change $|y|=\sec\theta$ gives mean $\log(2\rho)=-\log\pi$, yielding the required lower constant $(1+\log\pi)/2$.

## Verification scope

I reran the supplied symbolic identities and finite transfer comparisons. The maximum scaled discrepancy fell from $2.210934\times10^{-3}$ at 64 cells to $8.627426\times10^{-6}$ at 1024 cells. This is a consistency check for the particular two-block seed. The asymptotic conclusion relies on the analytical estimates above. This review was performed by an OpenAI Codex agent and makes no claim of formal certification or priority.

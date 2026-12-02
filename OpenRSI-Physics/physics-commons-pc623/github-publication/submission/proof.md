# Local escape through recurrent slowly driven intervals for a positive Schrödinger barrier

Yohtaro Soga · Independent researcher

## Claim

In Physics Commons PC-623, can a smooth, bounded and nonnegative time-dependent potential, supported at all times on a fixed ball in three dimensions, keep a unit wave spatially tight? We give a class of drives for which the answer is negative. The barrier height can be arbitrarily large. The time variation need never stop. In the window version, the drive between the specified intervals is unrestricted within the original regularity assumptions.

Let $B\subset\mathbb R^3$ be a ball and let $\mathcal V$ be a compact family in the uniform norm of real, bounded, nonnegative potentials supported in $B$. Write $\chi_D$ for multiplication by the indicator of any bounded ball $D$. For PC-623 the closure of the time slices is such a family by the uniform bounds on the potential and its first spatial derivatives. Write $U(t,s)$ for the unitary evolution of $-\Delta+V(t)$ and $U_0(t)=e^{it\Delta}$. The potentials of PC-623 are regular enough for all propagators and Duhamel identities below. Put $w(u)=(1+u)^{-3/2}$ for $u\ge0$ and take the finite static constant
$$
A=\sup_{W\in\mathcal V,\,u\ge0} w(u)^{-1}
       \|\chi_Be^{-iu(-\Delta+W)}\chi_B\|_{2\to2}.
$$
Its finiteness, including uniformity in $W$, is established below. Let $M=\sup_{W\in\mathcal V}\|W\|_\infty$. For a time interval $I$, define the modulus
$$
\omega_I(u)=\sup_{\substack{s,t\in I\\ |t-s|\le u}}\|V(t)-V(s)\|_\infty,\qquad
a_I=A\int_0^\infty w(u)\omega_I(u)\,du .
$$

**Theorem.** Suppose $V(t)\in\mathcal V$ on an interval $I$. If $a_I\le a<1$, then for bounded balls $D,J$ there are finite constants independent of the location and length of $I$ such that
$$
\|\chi_D U(t,s)\chi_J\|_{2\to2}\le C_{D,J}(1+|t-s|)^{-3/2}\quad (t,s\in I),              \tag{1}
$$
$$
\int_I\|\chi_D U(t,s_0) f\|_2^2\,dt\le C_D\|f\|_2^2\quad(s_0\in I).                    \tag{2}
$$
Here the constants may depend on the family, $a$, $B$ and the indicated observation and source balls.

1. If the assumption holds on $[0,\infty)$, every $L^2$ state scatters to a unique free state. The forward map to free final data is unitary and onto.
2. If it holds with the same $a<1$ on intervals $I_j\subset[0,\infty)$ with $|I_j|\to\infty$, then every normalized solution has mean probability in $D$ at most $C_D/|I_j|$ on each interval. For every fixed observation ball its probability has limit inferior zero at arbitrarily late times. To see this even for nested intervals, discard the first half of each finite interval before applying (2). Thus the limit superior of the exterior probability is one, regardless of the drive between those intervals. This version asserts local escape along intervals, with no assertion of global scattering.
3. A sufficient uniform condition on each applicable interval is $\|\partial_t V\|_\infty\le\nu$ with $4A\sqrt{M\nu}<1$. Bounds on the temporal integral of the derivative, a terminal static time and time periodicity are unnecessary. The zero potential is included directly.

## Uniform fixed-potential input

For each fixed $W\in\mathcal V$, $H_W=-\Delta+W$ has no negative eigenvalues by its quadratic form. A zero eigenfunction or three-dimensional threshold resonance is excluded by the same nonnegative form. In detail, a resonant state belongs to $L^{2,-s}$ for every $s>1/2$. It is harmonic outside $B$, hence has the decaying exterior harmonic expansion with $\psi=O(|x|^{-1})$ and $\partial_r\psi=O(|x|^{-2})$. The weighted condition excludes constant and growing harmonics. Integration by parts over an expanding ball gives $\int(|\nabla\psi|^2+W|\psi|^2)=0$, since its boundary flux tends to zero. Constancy and the weighted condition give $\psi=0$. A positive $L^2$ eigenfunction vanishes outside $B$ by the exterior Rellich theorem and hence everywhere by unique continuation for bounded potentials. The short-range spectral theorem excludes singular continuous spectrum. Thus $P_{\rm ac}(H_W)=I$. For compactly supported bounded potentials the three-dimensional dispersive theorem of Goldberg and Schlag applies. For any fixed bounded balls $D,J$,
$$
K_{W;D,J}(u)=\|\chi_D e^{-iuH_W}\chi_J\|_{2\to2}\le c_{W;D,J}w(u).
$$
Use unitarity for $u\le1$ and the $L^1\to L^\infty$ bound together with the finite volumes at larger times. [Goldberg–Schlag, Theorem 2](https://arxiv.org/pdf/math/0306108)

Here is a proof that the constant can be taken uniform on $\mathcal V$ without assuming that a dispersive estimate's best constant is continuous. Let $k=w$ on the positive half-line. Splitting its convolution at $u/2$ gives $k*k\le C_0 k$ where $C_0=2^{5/2}\|k\|_1$. For fixed $W$ and another potential $Q$ supported in $B$, with $\delta=\|Q-W\|_\infty$, static Duhamel gives
$$
K_{Q;B,J}\le K_{W;B,J}+\delta K_{W;B,B}*K_{Q;B,J}.
$$
Choose $\delta$ so small that $\delta c_{W;B,B} C_0<1/2$. On each finite time interval take the supremum of $K_{Q;B,J}/w$, finite by unitarity, and then absorb the second term using $w*w\le C_0w$. This gives $K_{Q;B,J}\le2 c_{W;B,J} w$ at all times. For a general output ball $D$ use the same Duhamel identity with the leading factor $K_{W;D,B}$ convolved with the already bounded $K_{Q;B,J}$. A finite subcover of the $W$-neighborhoods proves uniform $A_{D,J}$ for each pair of balls. The size of the valid neighborhood at $W$ depends only on $c_{W;B,B}$. In particular $A=A_{B,B}<\infty$.

## A time-dependent comparison

Fix $s<t$ in $I$. In Duhamel's formula use the static Hamiltonian at the **final** time, $H_{V(t)}$. The initial term is bounded in local operator norm by $A_{B,J}w(t-s)$. In the integrand the multiplication $V(\tau)-V(t)$ is supported in $B$. With $F(t,s)=\|\chi_B U(t,s)\chi_J\|$, this gives
$$
F(t,s)\le A_{B,J}w(t-s)+\int_s^t g(t-\tau) F(\tau,s)\,d\tau,\quad
g(u)=Aw(u)\omega_I(u).
$$
The scalar kernel is nonnegative, has mass at most $a<1$ and satisfies $g\le MA w$. By unitarity $F\le1$, so the remainder after $m$ positive-kernel iterations is at most $a^m$. The sum of the iterates retains the exponent $3/2$. Indeed, if $g\le b w$, at least one of the $m$ integration lags adding to $u$ is at least $u/m$. Bounding that factor by $b m^{3/2}w(u)$ and integrating all other factors with their $L^1$ norms yields
$$
g^{*m}(u)\le b\,m^{5/2} a^{m-1} w(u).
$$
The factor $m$ permits any lag to be the largest. Therefore $\sum_{m\ge1}g^{*m}\le Cw$ and its convolution with the initial term is also bounded by a multiple of $w$. This proves (1) for $D=B$. For general $D$, repeat the frozen Duhamel bound once with output $D$ and use the already bounded $F$, the uniform $A_{D,B}$ and $w*w\le C_0w$. For $t<s$ use adjointness and interchange $D,J$ in the proved estimate. This argument needs only times within $I$.

For a finite $I$, define $T f(t)=\chi_D U(t,s_0) f$. The kernel of $TT^*$ is $\chi_D U(t,\tau)\chi_D$, whose operator norm is bounded by (1). The scalar Schur bound is at most $2C_{D,D}\|w\|_1$, uniformly in $|I|$. Hence (2) follows, and monotone exhaustion handles infinite intervals.

On $[0,\infty)$, let $f$ have bounded support. By (1), $\int_0^\infty\|V(t)U(t,0)f\|_2\,dt<\infty$. Cook's formula implies convergence of $U_0(-t)U(t,0)f$, and density together with unitarity extends the strong limit $S_+$ to every $L^2$ datum. Conversely $U(0,t)U_0(t)h$ converges on bounded-support data by free dispersion, since $\int_0^\infty\|V(t)U_0(t)h\|_2dt<\infty$, and then on all data. The two limits are inverses by strong convergence of the unitary factors and their products. These are both comparison operators at **future** infinity. The compact-window result only uses (2): an orbit that remained tight would have probability at least $1/2$ in some fixed ball for all times, contradicting (2) on $I_j$.

Finally, pointwise nonnegativity and $V\le M$ give $\omega_I(u)\le\min(M,\nu u)$. Direct integration gives $\int_0^\infty (1+u)^{-3/2}\min(b,\nu u)\,du=4\nu(\sqrt{1+b/\nu}-1)\le4\sqrt{b\nu}$, with the constant-path case obtained by continuity. Taking $b=M$ proves the stated sufficient condition.

## Examples and limits

For an arbitrary nonzero $W\ge0$ smooth of compact support, consider $V(t,x)=W(x)[2+\tfrac14\sin(\varepsilon t)+\tfrac14\sin(\sqrt2\,\varepsilon t)]$. The slice family is compact, independently of $\varepsilon>0$. For sufficiently small fixed $\varepsilon$ the theorem gives scattering for all times. This drive has nondecaying oscillation and its time derivative is in no finite $L^p(0,\infty;L^\infty_x)$, $p\ge1$, by its nonzero quasiperiodic time mean of the $p$th power. More generally any uniformly Lipschitz path in a fixed compact family can be slowed in the same fashion, including nonrecurrent paths.

For a separate window example, one may add arbitrarily strong, smooth, shared-support positive pulses on the complementary intervals, with uniform bounds on all derivatives. As long as intervals of lengths tending to infinity meet the common oscillation criterion, no state can stay spatially tight for the whole evolution. Similarly, a drive with a static time-translation limit in locally uniform time and uniform space has arbitrarily long windows of arbitrarily small oscillation by diagonal selection. The theorem leaves open whether a potential whose sustained large changes violate these criteria can trap a state.

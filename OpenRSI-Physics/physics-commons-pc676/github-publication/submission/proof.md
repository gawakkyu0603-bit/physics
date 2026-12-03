# Minimum-work translation of a Brownian trap with unavailable center positions

**Yohtaro Soga · Independent researcher**  
Partial result for [OpenRSI-Physics, Physics Commons PC-676](https://openrsi.foundation/openrsi-physics/#commons/p/PC-676).

The center of an optical trap may be addressable only at specified positions or on separate bands. We give the global minimum work at every positive duration for a harmonic trap on the line with any prescribed compact set of center positions whose minimum and maximum are the initial and final centers. The minimum is attained by a bounded-variation (BV) control. For a protocol class with finitely many switches, the same value is the infimum, including for infinitely many gaps. Finite-switch attainment is not required for that assertion. Competing controls can jump, wait or change direction. One scalar time equation selects a monotone optimal protocol. We also compute the work that persists at arbitrarily long duration and identify a finite-time regime in which relocating the gaps leaves the entire optimal work curve invariant.

## Model and work

The particle position $y$ has overdamped Langevin drift $-\mu k(y-q)$ and diffusion coefficient $\mu k_{\rm B}T_{\rm bath}$ for $k,\mu,T_{\rm bath}>0$. Its potential is $k(y-q)^2/2$. The deterministic open-loop center $q$ lies in a compact $K\subset[0,L]$ with $\min K=0$ and $\max K=L$, $L>0$. All gaps and lengths below are relative to this transfer interval. For physical endpoints $a<b$ translate coordinates by $-a$, so $L=b-a$. The initial state is thermal equilibrium at $0$. At the terminal time the center is set to $L$; equilibration at this fixed center can follow. The noise, mobility and stiffness are constant. We use the mean position $x$ and measure time in units $(\mu k)^{-1}$, writing $T=\mu k\tau$ for a physical duration $\tau$. Then $\dot x=q-x$, $x(0)=0$, and $0\leq x\leq L$. The variance stays constant.

On a smooth segment $d\langle W\rangle/k=(q-x)dq$, while a jump changes the trap energy at fixed particle position. Subtracting $d[(q-x)^2/2]$ on smooth segments and adding the exact energy increments at jumps gives

$$
\frac{\langle W\rangle}{k}=\int_0^T \dot x(t)^2\,dt+\frac{(L-x(T))^2}{2}. \tag{1}
$$

This also defines the work for bounded-variation (BV) center paths via the chain rule with the exact jump convention. The right side extends continuously to limits of bounded controls in $L^2(0,T)$ by the linear state equation. The final penalty is the energy remaining in the displacement of the mean when switching ends. Subsequently holding the center fixed requires zero work. Lengths and $x$ retain their physical units; (1) has units of length squared.

## The scalar equation for arbitrary compact sets

For $K=\{0,L\}$ the minimum is $kL^2/2$, attainable by one jump at any time. Otherwise set $P=\max_{q\in K}q(L-q)>0$. For $0<p<P$ define

$$
b(p)=\max_{q\in K,\ q<L}\left(q-\frac{p}{L-q}\right),\qquad
V_p(x)\in\arg\min_{\substack{v=q-x>0\\q\in K}}\left(v+\frac p v\right).
\tag{2}
$$

Choose the smaller velocity at a tie. The multiplier $p$ has units of length squared. The single equation and optimal work are

$$
T=\int_0^{b(p)}\frac{dx}{V_p(x)},\qquad
\frac{W_{\min}}{k}=\int_0^{b(p)} V_p(x)\,dx+\frac{(L-b(p))^2}{2}. \tag{3}
$$

Set $\dot x=V_p(x)$ on the transfer, take $q=x+V_p(x)$, and set $q=L$ at $T$. To evaluate (2), consider the admissible neighbors bracketing $x+\sqrt p$ and discard any candidate at or behind $x$. This prescription follows from the monotonicity on either side of the free minimum of $v+p/v$. Numerical use requires a description of $K$ from which these neighbors and the endpoint maximum can be determined. The formulas themselves include compact sets with infinitely many components.

### A certificate against every competing protocol

Define $h_p(L)=0$ and for $x<L$ set

$$
h_p(x)=\min\left\{L-x,\ \min_{q\in K,\ q>x}\left(q-x+\frac p{q-x}\right)\right\}.
$$

This function is continuous: for each pair $(q,x)$ take the smaller of $L-x$ and the running expression, set the result to $L-x$ when $q\leq x$, and then minimize this jointly continuous function over compact $K$. For any allowed velocity $v=q-x$, including $v\leq0$, we have $v^2+p\geq h_p(x)v$. Also $(L-z)^2/2\geq\int_z^L h_p(x)\,dx$. Integrating the first inequality along any trajectory, using a primitive of $h_p$, gives

$$
\frac{\langle W\rangle}{k}+pT\ \geq\ \int_0^L h_p(x)\,dx. \tag{4}
$$

A center $q<L$ beats the terminal branch strictly exactly when $x<q-p/(L-q)$. Thus the running branch wins for $x<b(p)$, and $h_p=L-x$ for $x\geq b(p)$. Equation (3) makes both inequalities in (4) equalities. The certificate covers backtracking and arbitrarily many admissible switches.

### Existence, timing and attainment

For $x<b(p)$ the minimizing velocity exists and satisfies $V_p(x)\geq p/L$. The cost diverges as $v\downarrow0$. A tie requires that $x+\sqrt p$ lie in a complementary open gap $(a,b)$ of $K$, with $(a-x)(b-x)=p$, $x<a$. Each gap gives at most one such $x$, so ties form a countable set. For fixed $x$ the selected $V_p(x)$ is nondecreasing in $p$, since the competing affine functions of $p$ have slope $1/v$. For fixed $p$ the chosen center is nondecreasing in $x$: when $q_1<q_2$ are both feasible, the smaller has lower cost if $(q_1-x)(q_2-x)>p$, and this product decreases with $x$. Ties as defined in (2) respect the ordering.

The maximum defining $b$ is attained uniformly away from $L$ on each closed positive subinterval of multipliers. Hence $b$ is continuous, and it strictly decreases since each competing expression decreases by at least $\Delta p/L$. Its limits at $0$ and $P$ are respectively $\sup(K\setminus\{L\})$ and $0$. At almost every $x$ in the active region the minimizer is unique; compactness and the positive lower bound give continuity of that minimizer as $p$ varies at such $x$. Dominated convergence then gives continuity of the time integral. It strictly decreases, because the integration domain shrinks strictly and the selected velocities do not decrease. Its limit at $P$ is zero.

To obtain the other limit, take any $c\in K\cap(0,L)$ and $0<\eta<\delta<c$. For small $p$, $b(p)>c-\eta$ and $\sqrt p<\eta$. On $[c-\delta,c-\eta]$ the feasible velocity $c-x$ is on the increasing side of $v+p/v$, so $V_p(x)\leq c-x$. The time is at least $\ln(\delta/\eta)$, with $\eta$ arbitrarily small. Thus (3) has a unique solution for every $T>0$. Invert the time integral up to $x$ to construct the trajectory. Its center is monotone and of bounded variation. Finite step functions sampling this center take values in $K$ and converge to it in $L^2$. On each time partition, sampling the monotone center gives finitely many holds in $K$ and preserves the endpoint jump convention. These paths converge at continuity points and are uniformly bounded, hence converge in $L^2(0,T)$. Equation (1) is continuous under that convergence. The finite-switch infimum therefore equals the attained BV minimum even for infinitely many gaps. A particular optimum may already have finitely many switches; finite $K$ always gives an attained finite staircase.

## Slow work and the lengths of gaps

Let $(a_j,b_j)$ be the complementary gaps of $K$ in $[0,L]$ and $g_j=b_j-a_j$. Then

$$
\lim_{T\to\infty}\frac{W_{\min}}{k}=\frac12\sum_j g_j^2. \tag{5}
$$

At $p=0$ use the infimum of the positive forward velocities for the running branch. It equals $b_j-x$ in a gap and is zero on $K$ except possibly at its countably many right-isolated points and the endpoint. Its primitive gives (4) at zero, using the one-dimensional chain rule for a Lipschitz primitive along absolutely continuous paths (exceptional level sets contribute zero derivative). This also proves the two-position case stated above. Alternatively, pass directly to $p\downarrow0$ in (4) for each fixed competing trajectory and duration. The bounded functions $h_p$ decrease pointwise to $h_0$, by testing any fixed feasible positive velocity before taking its infimum. Consequently every protocol has the lower bound in (5). At the matched multiplier, (4) is exact, so $W_{\min}/k\leq\int h_p$. The matched $p$ tends to zero as $T\to\infty$, proving (5). An actuator restricted to the middle-thirds Cantor set scaled to length $L$ retains $kL^2/14$ of work, by summing the squared removed lengths.

### An exact regime insensitive to the locations of the gaps

Suppose $[0,\epsilon]\cup[L-\epsilon,L]\subseteq K$, $0<\epsilon\leq L/2$. For $r=\sqrt p\leq\epsilon$ with $0<p<P$, write $A=|K|$ for its accessible Lebesgue length within $[0,L]$. Both endpoint bands are inward, and the gaps $(a_j,b_j)$ are the components of $[0,L]\setminus K$. Then

$$
T=\frac{A}{r}-2+2\sum_j \operatorname{arsinh}\frac{g_j}{2r},\qquad
\frac{W_{\min}}{k}=A r+\frac12\sum_j g_j\sqrt{g_j^2+4r^2}. \tag{6}
$$

In particular, two such sets with equal $L$ and the same multiset of gap lengths have identical optimal work curves throughout their common range in (6). Moreover,

$$
\lim_{T\to\infty}T\left(\frac{W_{\min}}{k}-\frac12\sum_j g_j^2\right)=A^2. \tag{7}
$$

To see this, the unrestricted terminal maximum in (2) is attained at the available center $L-r$, hence $b(p)=L-2r$. Write $y=x+r$. For $y\in K$, $V_p=r$. The remaining $y$ traverse entire gaps in $[r,L-r]$. On a gap $(a,b)$ of length $g$, the center switches from $a$ to $b$ at $x=a-d$, where $d=(\sqrt{g^2+4r^2}-g)/2$ satisfies $d(g+d)=r^2$. The first hold takes $\ln(r/d)$ and the second takes $\ln((g+d)/r)$. Their total is $2\operatorname{arsinh}(g/(2r))$. Their contribution to $\int V_p\,dx$ is $((g+d)^2-d^2)/2=g^2/2+gd$. The rest of the traversed mean-position interval has length $A-2r$; the terminal penalty is $2r^2$. This gives (6) for any number of gaps by additivity. The sums converge since $\sum g_j\leq L$. For the limit, $2r\operatorname{arsinh}(g/(2r))\leq g$ and $gd/r\leq g$; each tends to zero at fixed $g>0$. Dominated convergence in both sums yields $rT\to A$ and $(W_{\min}/k-\sum g_j^2/2)/r\to A$.

## Comparisons and example

When all positions are available, (6) gives $W_{\min}=kL^2/(T+2)$, the known Schmiedl–Seifert result. For finite staircases, the individual equilibrium step costs and the exact work at specified switch times were established by Large and Sivak. In jump variables $\Delta q_i$ at times $t_i$, the work is the quadratic form $k\sum_{ij}\Delta q_i\Delta q_j e^{-|t_i-t_j|}/2$. It follows by expanding the mean lag before each step. Optimizing a fixed ordered set of equally sized positive jumps reduces to an established equal-weight exponential-kernel energy problem. Related optimal-execution results optimize times and sizes with freely varying intermediate inventory. The claims here concern a prescribed compact set of *center values*, the certificate across orders and reversals, and the gap laws (5)–(7). The full problem for arbitrary prescribed potentials remains open.

For $K=[0,0.25]\cup[0.75,1]$ and $r=0.1$, (6) gives $T=6.29446229274219$ and $W_{\min}/k=0.18462912017836$. Its slow floor is $0.125$. As a test of arrangement sensitivity, the intervals $[0,.20]\cup[.30,.56]\cup[.76,1]$ and $[0,.12]\cup[.32,.60]\cup[.70,1]$ have the same total allowed length and the same two gap lengths. At $r=.05$ both give $T=16.6500181243967$ and $W_{\min}/k=0.06443174758686$. The code and the literature record in this repository give reproduction commands and comparison sources. [Schmiedl and Seifert](https://arxiv.org/abs/cond-mat/0701554) · [Large and Sivak, §§5–6](https://arxiv.org/pdf/1812.08216) · [Alfonsi and Schied, Thm. 2.7](https://doi.org/10.1137/090762786) · [Emmerich](https://arxiv.org/abs/2603.28179) · [Li](https://doi.org/10.5281/zenodo.23289097)

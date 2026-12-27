# The cubic peak-speed delay as an effectively specified constant

**Proposed solution to [PC-91126](https://github.com/OpenRSI-Foundation/physics-commons/issues/9773).** The limit exists. Here is one exact value using only finite convex programs with rational data. The error bound specifies how far to go for any prescribed accuracy. An elementary closed form is not needed for the construction.

Let
$$
 a=\frac23\sqrt{\frac23},\qquad k=a\,6^{3/4},\qquad
 f(u,v)=\frac{u^2}{1-v^2}
       =\frac12\left(\frac{u^2}{1-v}+\frac{u^2}{1+v}\right)
$$
on the diamond $|u|+|v|\le1$, with $0/0=0$ there. For each integer $H\ge5$ form the following number $P_H$.

1. On the square $0\le t,s\le H$ use a square grid of spacing $h=1/(2304 H^6)$. Split each cell along the same diagonal. Assign a variable in $[-1,H+1]$ to each vertex and interpolate continuously and affinely on the triangles, obtaining $q$.
2. Require $q(0,s)\le s$ and $q(t,H)\le H$ at the boundary nodes. In each triangle require $|q_t|+|q_s|\le1$. For each horizontal time strip require
$$
 4\int_0^H f(q_t,q_s)\,ds\le1
$$
at **both one-sided ends of the strip**, using its own gradients. This integral varies affinely within the strip, since the gradients are constant on each triangle and the lengths cut by a time slice vary affinely.
3. $P_H$ is the maximum of $\int_0^H(q(H,s)-s)\,ds$, just a trapezoidal sum. The objective is linear. The energy constraints admit rotated quadratic cones by upper-bounding each perspective $u^2/(1\pm v)$ with a nonnegative auxiliary variable $b$ satisfying $b(1\pm v)\ge u^2$.

My answer is the unique real number $C$ in all of the following explicit intervals:
$$
 \boxed{\quad H-k(P_H+H^{-1})^{3/4}
 \ \le\ C\ \le\
 H-kP_H^{3/4}+\frac12(5/H)^{1/3},\qquad H=5,6,\ldots .\quad} \tag{1}
$$
In particular $T(B)=\pi/(8\sqrt6)+C B^{-3}+o(B^{-3})$. The intervals have widths at most $kH^{-3/4}+(5/H)^{1/3}/2$. The finite programs have algebraic optima, computable for instance by bisection with real quantifier elimination. The mesh in (1) favors simplicity of an a priori proof over computational efficiency. Section 8 gives an equivalent formulation using startup paths. Neither specification calls the original mixing-time function.

The starting point is the [fixed note of Zhang and Cui](https://github.com/DelicateNorman/capped-stirring/blob/be4d5615ddd8a6cf4a91809c2d0ed022842a4959/proof.md), especially their two-stage smooth recovery. Their numerical interval $1/(6\sqrt3)\le C<0.265$ is sharpened in Section 10 to $0.12393<C<0.12963$. The unrestricted optimal profile is due to [Gebhard](https://arxiv.org/abs/2409.16886v1). The main new step here is a continuation estimate for an arbitrary sufficiently advanced startup, Sections 5–7. A control of the final area alone gives only one direction of the answer.

## 1. Scaled problem and recovery

Write $c=1/4$, $A=B^2 c$. Use scaled time $t=B^3t_{\rm phys}$ and distance $s=B^2 |x-c|$ on the positive half of the primitive of the initial stripe. The one-dimensional problem has a Lipschitz unknown $Z$ on $0\le s\le A$ with
$$
 Z(0,s)=A-s,\quad Z(t,A)=0,\quad Z(t_{\rm end},s)=0,\qquad
 |Z_t|+|Z_s|\le1,\quad 4\int_0^A f(Z_t,Z_s)\,ds\le1. \tag{2}
$$
The differential inequalities are almost everywhere. The infimum of $t_{\rm end}$ equals $B^3T(B)$.

Here are details of the reduction and the recovery being used, following Sections 3–9 of the fixed note. Average the transported colors and horizontal velocities vertically and mix equally with their reflected law at $-x$ with horizontal velocity reversed. The mean horizontal velocity of the mixture is zero by incompressibility. If $\rho$ is mean color and $m$ mean color flux, the two probabilities are $(1\pm\rho)/2$ and fluxes $\pm m/2$. Thus
$$
 \rho_t+m_x=0,\quad |m|\le B(1-|\rho|),\quad
 \int m^2/(1-\rho^2)\,dx\le1
$$
in physical units, by the cap and conditional Jensen. The odd periodic primitive $W$ of $\rho$ has $W_t=-m$, with no additive flux because $m$ is odd. It is Lipschitz and has terminal value zero by weak mixing. Average it also with $W(t,2c-x)$, preserving the constraints by convexity. We get (2) by $Z=B^2W$ on one quarter, counting four copies in the energy. Conversely reflect a path (2) evenly about $c$ on the positive half and oddly about zero, undoing the scaling. This gives precisely the required averaged path. No sign restriction on the evolving primitive has been imposed.

For clarity, the recovery applies to **every** Lipschitz averaged path at each finite $B$. The following summarizes the argument with its endpoint requirement.

* Stretch the physical time by a factor slightly above one, extend constantly at the ends, convolve with positive smooth space-time mollifiers even in space, and multiply $W$ by a constant slightly below one. Include short rest intervals. Convexity gives strict energy and speed margins, and the fractions $p=(1+\rho)/2$, $1-p$ are bounded away from zero. The initial fraction approaches the original indicator in $L^1$, and the final fraction is exactly $1/2$.
* Write $j=m/2$, so $p_t+j_x=0$. In each horizontal cell of height $b=1/K$ use the streamfunction $Yj/p$ below $Y=bp$ and $(b-Y)j/(1-p)$ above, with local height $Y$. Both values agree at the interface. The horizontal velocities give the stated averaged energy and cap exactly as upper bounds, and the vertical velocity is $O(b)$, so both margins suffice. Interior trajectories preserve $Y/(bp)$ below and $(b-Y)/(b(1-p))$ above. Spatial mollification preserves the budgets by Jensen and gives smoothness in time by integration over the smooth moving subdomains. Almost every initial point stays a positive distance from all layer edges for the entire finite interval, so the mollified trajectories converge there by ordinary smooth dependence inside a tube. Area preservation and dominated convergence give arbitrarily small mismatch from the final layered coloring. Starting from the actual stripe adds at most the initial fraction error. For any prescribed grid of side $\ell=1/M$ choose $K$ a multiple of $M$. The ideal final coloring is balanced on that grid.
* The uniform local operation used in the fixed note matches any two measurable patterns of the same positive area on a square or double square, up to arbitrarily small area error, in time $O(\ell)$ at unit speed. To recall why, approximate by an equal number of tiles on each side of the matching, using majority and a count correction. A permutation on an $n$ by at most $2n$ grid takes $O(n)$ disjoint adjacent-swap rounds. Color the regular bipartite multigraph of initial and final rows by successive perfect matchings to assign intermediate columns, then route along rows, columns, rows by odd-even sorting. A neighboring tile swap at side $d$ uses central inversion on almost the whole pair in time $O(d)$. In normalized rectangle coordinates $x',y'$ the Hamiltonian $((x')^{2j}+(y')^{2j})^{1/j}$ has sublevel area linear in the level and hence constant period equal to the area at level one in physical coordinates. Use a half period, smoothly cutting off the derivative near levels zero and one, and a smooth time multiplier. Its spatial gradient before slowing is $O(1/d)$ uniformly in $j$, the period is $O(d^2)$, and the missed area tends to zero with large $j$ and small cutoffs. Errors add by area preservation. The operations can be supported in the open rectangles and rest near both temporal ends.
* Once the sum of absolute cell imbalances from half area is below $\ell^2/100$, route the signed subtree excesses on a grid spanning tree. There are four edge matchings by direction and parity. Each scheduled transfer has magnitude below $\ell^2/100$, so all four stages remain feasible using the actual current cell areas even with total errors below $\ell^2/100$. Approximate the prescribed transfers to arbitrarily small total error, then within each cell distribute its new fraction equally among its four children, again to arbitrarily small error. This attains the threshold $(\ell/2)^2/100$ on the finer grid. Repeat on dyadic scales using speed $\min(1,B)$ in fixed slots of duration proportional to the side length divided by that speed. The sum is $O(\ell/\min(1,B))$. The fields are smooth before the sum of the slots and at rest near joins. Smooth tests tend to zero at stage starts by cell balance and oscillation, and throughout every intervening stage by the $O(\ell)$ displacement at that scale. Density gives weak $L^2$ mixing.

Choosing the grid first and the approximation errors second makes the total added time arbitrarily small for fixed $B$. This permits taking the infimum in (2) before the large-$B$ limit.

## 2. The remaining-time bound on the finite interval

Put $U=A-\lambda$ for $0<\lambda<A$. The reference profile is given by
$$
 z_*(\lambda,s)=
 \begin{cases}
 A/2-s^2/(2\lambda),&s\le\lambda,\\
 (A-s)^2/(2U),&\lambda\le s\le A,
 \end{cases}
 \qquad Z_*=\sqrt{2U z_*},\qquad
 E_*(\lambda)=\sqrt{\frac{2A\lambda}{3U}} . \tag{3}
$$
It satisfies $(z_*)_\lambda=(z_*)_s^2/2$ and
$$
 \int_0^A (z_*)_s^2\,ds=A/3,\qquad
 \int_0^A Z_*^2\,ds=A(A^2-\lambda^2)/3 .
$$
The energy clock of this profile is $E_*\,d\lambda$. Its total length is
$$
 \int_0^A E_*\,d\lambda=\frac\pi2\sqrt{2/3}\,A^{3/2}
 =B^3\frac{\pi}{8\sqrt6}. \tag{4}
$$

Here is a direct calibration, also explaining the role of the squared primitive. For any time slice define $\lambda\in[0,A]$ by $\int Z^2=A(A^2-\lambda^2)/3$, possible since $|Z|\le A-s$. For an interior value let $z=Z^2/(2U)$. Then $\int(z-z_*)=0$, while $z-z_*\le0$ for $s\ge\lambda$. Integration by parts against the continuous slope of $z_*$ gives
$$
 \int z_s^2\ge \int (z_*)_s^2=A/3.
$$
Indeed the cross term is $-2(1/\lambda+1/U)\int_\lambda^A(z-z_*)\ge0$. Therefore
$$
 \left|\frac{d}{dt}\int Z^2\right|
 \le\sqrt{\int Z^2(1-Z_s^2)}\le U E_*(\lambda).
$$
This gives $E_*(\lambda)|\dot\lambda|\le1$ wherever $0<\lambda<A$. Applying the chain rule with the clock truncated to compact interior subintervals and then taking limits proves that the remaining time is at least $\int_\lambda^A E_*$. The path need not be monotone in any norm.

## 3. The half-line startup problem

A startup on $[0,H]$ is a Lipschitz path $q(t,s)$, $s\ge0$, with
$$
 q(0,s)=s,\quad q(t,s)=s\quad(s\ge t),\quad
 |q_t|+|q_s|\le1,\quad 4\int_0^\infty f(q_t,q_s)\,ds\le1. \tag{5}
$$
It follows that $s\le q(t,s)\le\max(s,t)$, by the spatial slope bound and the cap integrated along characteristics from $t=0$. For example, at $s<t$ integrate along the segment from $(0,0)$ to $(t,s)$, of speed $s/t$ in space. Straight-line estimates for Lipschitz functions with an almost-everywhere diamond bound follow by mollification in the interior and continuity.

Introduce the area, the radius, the available mobility and its deficit,
$$
 L=\int_0^\infty(q-s)\,ds,\qquad R=\sqrt{6L},\qquad
 J=\int_0^\infty(1-q_s^2)\,ds,\qquad D_0=2R/3-J .
$$
The area-matched parabola is $p_R(s)=(R^2+s^2)/(2R)$ on $[0,R]$ and $s$ beyond, with $p_0(s)=s$. Its area is $R^2/6$. For $R>0$ integration by parts shows
$$
 D_0=\int_0^\infty(q_s-p_R')^2\,ds+
           \frac2R\int_R^\infty(q-s)\,ds\ \ge0 . \tag{6}
$$
The derivative of $p_R$ is continuous, zero at zero and has derivative $1/R$ up to $R$. This proves the identity using $\int(q-p_R)=0$. At $R=0$ the whole path slice equals $s$.

Set
$$
 \tau(R)=aR^{3/2}=k L^{3/4},\qquad e(t)=t-\tau(R(t)).
$$
Since $|L'|\le\sqrt{J}/2$, for $R>0$ we have
$$
 \left|\frac{d}{dt}\tau(R(t))\right|
 \le\sqrt{1-\frac{3D_0}{2R}},\qquad
 e'(t)\ge\frac{3D_0}{4R}. \tag{7}
$$
Truncating at small positive $L$ and taking limits gives global Lipschitz continuity of the composed clock. In particular $e$ is nondecreasing from zero. Define
$$
 L_H=\sup_{\text{startups on }[0,H]}L(H),\qquad
 C_H=H-kL_H^{3/4},\qquad C_\infty=\sup_{H>0} C_H .
$$
Restriction of paths shows $C_H$ is nondecreasing. It is at most $1/2$, since $p_R$ with clock $dt/dR=\max(1,\sqrt{2R/3})$ satisfies (5). Indeed $\partial_R p_R=(1-(s/R)^2)/2$ in the active part, so its peak clock is one and its energy clock is $\sqrt{2R/3}$. The integrated excess is $\int_0^{3/2}(1-\sqrt{2R/3})\,dR=1/2$.

## 4. Lower bound on the physical delay

For any fixed $H$ and large $A$, paths (2) have duration at least $H$ by (4). Use $q=A-Z$ up to time $H$. The slope bound from $s=A$ gives $q\ge s$. For $s\ge t$, integrating along the ray of speed one from $s-t$ gives $q\le s$. Thus this is a startup after extension by $s$ beyond $A$. At time $H$ the finite-interval parameter of Section 2 obeys
$$
 A\lambda^2/3=\int_0^A\big[(A-s)^2-(A-q)^2\big]\,ds
 =2AL-\int_0^A(q^2-s^2)\,ds\le 2AL.
$$
Hence $\lambda\le\sqrt{6L_H}$. By Section 2 the excess over (4) is at least $H-\int_0^{\sqrt{6L_H}}E_*$. On bounded intervals this last integral tends to $kL_H^{3/4}$. Taking the infimum, then the lower limit, then the supremum over $H$ gives
$$
 C_\infty\le\liminf_{B\to\infty} B^3\big(T(B)-T_0\big),
 \qquad T_0=\frac{\pi}{8\sqrt6}. \tag{8}
$$
Conversely the path (3) itself is feasible with clock $\max(E_*,\sqrt{A/U})$ because $|(Z_*)_\lambda|=Z_*(1-(Z_*)_s^2)/(2U)$ and $Z_*\le\sqrt{AU}$. This gives a physical upper limit at most $1/2$ by integration up to $\lambda=3/2$.

## 5. Continuing an arbitrary startup

Write $\overline C=\limsup_{B\to\infty} B^3(T(B)-T_0)$ and $K=\sqrt{3/2}$. The essential comparison is
$$
 \boxed{\quad \overline C\le e(t)+K\sqrt R\,D_0
 \quad\text{at every startup slice with }R\ge4.\quad} \tag{9}
$$
All quantities on the right refer to that fixed slice. The claim is automatic if $K\sqrt R\,D_0\ge1/2$. Otherwise fix the startup through this time and take $A$ arbitrarily large relative to $R,t$. The segment $Z=A-q$ is admissible on the finite interval. It ends with $0\le Z\le A-s$.

Start the next segment at **parameter** $\lambda=R$ with $z_0(s)=(A-q(t,s))^2/(2(A-R))$ for $0\le s\le A$, extended evenly and by zero off $[-A,A]$. The parameter of this construction need not equal the parameter defined by a norm in Section 2. Define for $R<\lambda<A$
$$
 z(\lambda,s)=\sup_{y\in\mathbb R}
 \left\{z_0(y)-\frac{(s-y)^2}{2(\lambda-R)}\right\},\qquad
 Z(\lambda,s)=\sqrt{2(A-\lambda)z(\lambda,s)} . \tag{10}
$$
In particular $Z$ matches the startup exactly at the join. This is the Hopf–Lax formula with the sign appropriate for a supremum.

Here are the required regularity and boundary facts. The supremum preserves the Lipschitz constant in $s$ by translating the competitors. Its semigroup property follows by optimizing the sum of two quadratic penalties at the intermediate point. Applied to Lipschitz data with constant $M_0$, an increment of length $h$ raises values by at most $M_0^2 h/2$. Thus $z$ is jointly Lipschitz. At a differentiability point, touching by any maximizing competitor gives
$$
 z_\lambda=z_s^2/2,\qquad z_s=(y-s)/(\lambda-R).
$$
Put $U=A-\lambda$. For $h=\lambda-R$ and $s\ge0$ symmetry allows $y\ge0$. If $0\le y\le A$, use
$$
 z_0(y)\le\frac{(A-y)^2}{2(U+h)}.
$$
For $s\le A$ completing the square after subtracting the penalty bounds the result by $(A-s)^2/(2U)$. For $s\ge A$ the result is nonpositive. Competitors outside $[-A,A]$ contribute at most zero. Consequently $z$ remains even, nonnegative, supported in $[-A,A]$, and $Z\le A-s$ for $0\le s\le A$.

We also need $|Z_s|\le1$. At a maximizing $y$ with $z>0$, local Lipschitz continuity of $A-q(t,|y|)$ with constant one bounds the absolute slope of the touching penalty by $\sqrt{2z_0(y)/(U+h)}$, using both one-sided difference quotients. Since $z_0(y)=z+h z_s^2/2$, this implies $U z_s^2\le2z$. It follows that $|Z_s|\le1$ where $Z>0$, and continuity extends the bound across zeros. On the positive set
$$
 Z_\lambda=-\frac{Z}{2U}(1-Z_s^2). \tag{11}
$$
On compact parameter intervals up to but excluding $A$ these derivative bounds give Lipschitz continuity, including across zeros by continuity on the components of the positive set along lines. The derivatives vanish almost everywhere on the zero set. At the final parameter $Z$ tends uniformly to zero because $z\le\max z_0$. Thus the required peak and energy clocks are bounded above by, respectively,
$$
 \sqrt{\frac{2\max z_0}{U}},\qquad
 E(\lambda)=\left(\int_0^A \frac{2z}{U}-z_s^2\,ds\right)^{1/2}. \tag{12}
$$
Here and below the integral in the energy expression includes both terms. In fact the energy clock equals $E$ by (11), including on regions of unit slope.

## 6. A decaying defect along the continuation

First, the squared slope integral $I(\lambda)=\int_0^A z_s^2\,ds$ is nonincreasing, including from $\lambda=R$. We give the proof to cover nonsmooth startups. Work on the whole line for this step and divide by two by evenness. Write $p=z_s$, so $p_\lambda=\partial_s(p^2/2)$ in distributions. Since $z+s^2/(2(\lambda-R))$ is a supremum of affine functions of $s$, we have $\partial_s p\ge-1/(\lambda-R)$ in distributions. Convolve in space with a smooth positive unit mollifier of compact support, indicated by a superscript $\epsilon$. On any interior parameter interval,
$$
 \frac{d}{d\lambda}\int_{\mathbb R}(p^\epsilon)^2
 =-\int_{\mathbb R}(\partial_s p^\epsilon)
       \left[(p^2)^\epsilon-(p^\epsilon)^2\right]
 \le\frac{1}{\lambda-R}\int_{\mathbb R}
       \left[(p^2)^\epsilon-(p^\epsilon)^2\right].
$$
This uses integration by parts, the vanishing integral of the cubic derivative and Jensen. The mollified functions are absolutely continuous in the parameter by their evolution equation, with their traces given by the continuous $z$. Integrate, then send $\epsilon$ to zero by bounded convergence in the parameter and spatial $L^2$ convergence at each endpoint. Finally $p(R+h,\cdot)\to z_0'$ in $L^2$ as $h\downarrow0$. Indeed at a differentiability point of $z_0$ every maximizer has $|y-s|\le2M_0h$, and maximizing in the variable $(y-s)/h$ gives convergence to the unique maximizer of $v z_0'(s)-v^2/2$. Along any sequence of positive $h$ tending to zero the derivative formula holds outside a common null set, so bounded convergence applies. This proves the claim.

On the half interval put
$$
 \delta=z-z_*,\quad M=\int_0^A\delta\,ds,\quad P=M/\lambda,\qquad
 D=\int_0^A\delta_s^2\,ds-2(1/\lambda+1/U)\int_\lambda^A\delta\,ds .
$$
The cone bound on $Z$ gives $D\ge0$. Integration by parts as in Section 2, now allowing a nonzero mass difference $M$, gives the identities
$$
 D=I-A/3-2P,\qquad
 M'=\tfrac12(I-A/3),\qquad P'=D/(2\lambda). \tag{13}
$$
In particular $(\lambda D)'=\lambda I'\le0$ in the sense of measures. Equivalently, use ordinary integration by parts for monotone $I$ in (13). With $D_R=D(R)$ this yields almost everywhere
$$
 0\le D(\lambda)\le D_R R/\lambda,\qquad
 0\le P(\lambda)-P(R)\le D_R/2. \tag{14}
$$

At the join, as $A\to\infty$ with the startup fixed,
$$
 M(R)\longrightarrow0,\qquad D_R\longrightarrow D_0 .
$$
Indeed $\delta(R,\cdot)$ is supported in $[0,\max(R,t)]$ and tends to $p_R-q(t,\cdot)$ there, with derivatives converging almost everywhere and uniformly bounded. The areas match, and the tail in $D_R$ becomes the tail term of (6). This convergence does not require closeness in a second moment of the slopes.

## 7. The clock and the sharp comparison

The energy difference in (12) satisfies
$$
 E^2-E_*^2=2M/U-2M'=2(\lambda/U-1)P-D. \tag{15}
$$
In the case still requiring proof, $K\sqrt R\, D_0<1/2$ and $R\ge4$. For sufficiently large $A$ we have $D_R\le1/3$, $|P(R)|\le1/12$, hence $|P|\le1/4$. Since $|\lambda/U-1|\le A/U$ and $\max z_0\le A^2/(2(A-R))$,
$$
 E^2\ \ge\ \frac A U\left(\frac{2\lambda}3-\frac12-\frac13\right)
 \ \ge\ \frac{11 A}{6U}
 \ \ge\ \frac{2\max z_0}{U}
$$
for large $A$. Thus energy time alone enforces the peak cap. Equations (14)–(15) also show that $E$ is integrable up to $A$. Its positive lower bound allows reparametrization by the absolutely continuous clock $\int_R^\lambda E$, with Lipschitz inverse. Equation (11) gives (2) in the new time. The uniform terminal trace and the cap extend the Lipschitz path to the endpoint.

By concavity of the square root and (15),
$$
 E-E_*\le\frac{M/U-M'}{E_*}
       =-\left(\frac{2\lambda P}{E_*}\right)'
           +\frac{D}{2E_*}.
$$
For the last equality use $(2\lambda/E_*)'=(1-\lambda/U)/E_*$ and (13). The boundary term at $A$ vanishes by boundedness of $P$. The resulting excess is at most
$$
 \int_R^A(E-E_*)\,d\lambda
 \le\frac{2M(R)}{E_*(R)}
 +\frac{K D_R R}{2}\int_R^\infty\lambda^{-3/2}\,d\lambda
 =\frac{2M(R)}{E_*(R)}+K\sqrt R\,D_R.
$$
The initial segment lasted $t$ and replaced $\int_0^R E_*$, which tends to $\tau(R)$. Sending $A$ to infinity proves (9). In particular the estimate concerns paths recovered for each finite cap and with a full terminal weak limit.

## 8. Identifying the limit with an error bound

For every startup on $[0,H]$, $H\ge5$, we claim
$$
 \overline C-e(H)\le\tfrac12(5/H)^{1/3}. \tag{16}
$$
If $e(H)\ge\overline C$ this holds immediately. Otherwise $e(t)\le e(H)<\overline C\le1/2$, hence $\tau(R(t))\ge t-1/2>\tau(4)$ for $5\le t\le H$. On that interval (7) and (9) give
$$
 e'(t)\ge\frac{3}{4K R(t)^{3/2}}(\overline C-e(t))
 \ge\frac{\overline C-e(t)}{3t},
$$
since $\tau(R(t))=aR(t)^{3/2}\le t$ and $3a/(4K)=1/3$. Integrate the differential inequality for $t^{1/3}(\overline C-e(t))$ to prove (16). Taking the infimum of $e(H)$ gives $\overline C\le C_H+\tfrac12(5/H)^{1/3}$. In combination with (8) this proves
$$
 \lim_{B\to\infty} B^3(T(B)-T_0)=C_\infty
 =\sup_{H>0}\big(H-kL_H^{3/4}\big),
 \qquad 0\le C_\infty-C_H\le\tfrac12(5/H)^{1/3}.
$$
The bound does not assume existence of an infinite-horizon minimizing startup.

## 9. Finite rational approximation

We prove $0\le L_H-P_H\le H^{-1}$ for integer $H\ge5$. A feasible grid interpolant can be replaced by $\max(q,s)$ inside the square and extended by $s$ at $s\ge H$. This enforces the initial and spatial boundary traces. The diamond and energy constraints persist because the replacement gradient on the clipped set has zero cost. The characteristic estimate of Section 4 forces $q=s$ wherever $s\ge t$. Thus the area can only increase upon conversion to a startup. The finite problem has a maximum by compactness of the nodal box and continuity of $f$ on the diamond. The path $s$ itself is feasible.

For the converse take any startup, extend evenly in $s$ and constantly beyond both time endpoints. Use the box average $Q$ over $[-\epsilon,\epsilon]^2$ in $(t,s)$, with
$$
 \epsilon=\frac1{12H^2},\qquad \eta=\frac1{4H^3},\qquad
 h=\frac{\eta\epsilon}{48H}.
$$
The averaged gradients satisfy both inequalities for every time slice by convexity, evenness and the whole-line integral bound, including the endpoint times. In fact $Q$ has continuous first derivatives, each with modulus of continuity at most $(|\Delta s|+|\Delta t|)/\epsilon$ by translating the box against the bounded original derivative. We have $|Q-q|\le2\epsilon$ inside the square.

Interpolate the nodal values of $(1-\eta)Q-2\epsilon$. They satisfy the node bounds and both boundary inequalities since $0\le q\le H$ on the square. On each triangle each component of the interpolated gradient differs from the corresponding scaled gradient by at most $2h/\epsilon$, by the coordinate-aligned legs of the triangle. Thus the diamond slack $\eta$ suffices. On that diamond $f$ is Lipschitz with coordinate constants $2,1$ in $u,v$, as seen from the two perspectives since $|u|/(1\pm v)\le1$. The energy of the scaled gradient is at most $1-\eta$ by convexity, and the interpolation error in the integrated energy is at most $24Hh/\epsilon=\eta/2$, including both one-sided strip limits. Thus the interpolant is feasible. Its terminal area loss is at most
$$
 H(\eta H+4\epsilon+2h)\le H^{-1}.
$$
Taking the supremum proves the approximation. Substitution into Section 8 gives exactly (1).

## 10. A smaller certified numerical interval

The exact specification (1) has a deliberately fine mesh. Two simple independent estimates locate its value much more economically. The attached [integer verifier](check.py) proves
$$
 \boxed{0.12393<C<0.12963.} \tag{17}
$$
This section is optional for the existence and value proof. The bounds here use no solution of the large convex programs.

### A lower estimate from the moving support

Since $q=s$ beyond $t$,
$$
 \int_0^t s q_s\,ds=t^2/2-L,\qquad
 L'\le\frac12\sqrt{t-\frac{3(t^2/2-L)^2}{t^3}}. \tag{18}
$$
The second inequality follows from Cauchy–Schwarz first on the slopes and then on the velocities as in Section 3. At $t=1/4$ use $L\le t^2/2$ by the cap.

Use time steps $1/N$, $N=2^{18}$, through time 3. If $L(j/N)\le X/(2N^2)$, then on that step $L\le(X+2N)/(2N^2)$ since $L'\le\sqrt t/2\le1$. Consequently $d=\max(j^2-X-2N,0)$ bounds $2N^2(t^2/2-L)$ from below. With $l=j+1$ an upper bound on the increase of $2N^2 L$ from (18) is
$$
 \sqrt{\frac{N(4l^4-3d^2)}{4l^3}}.
$$
Add the ceiling of this number to $X$ each step starting with $X=(N/4)^2$. The verifier ends at $X=210801218626$, which gives $C\ge C_3\ge 3-k(X/(2N^2))^{3/4}>12393/100000$ by taking fourth powers.

### An upper estimate by a varying quadratic profile

Until time $1/4$ take $q=\max(s,t)$, which costs energy $4t$. Then keep $q=s$ outside $s<t$, and use
$$
 q=t\left(1-\frac{\beta(t)}2(1-z^2)\right),\qquad z=s/t,\qquad 0\le s\le t .
$$
Increase $\beta$ continuously and piecewise affinely from zero to one. On an affine interval with intercept $b=\beta-t\beta'$ we have
$$
 u=q_t=1-\beta+\tfrac b2(1-z^2),\qquad v=q_s=\beta z .
$$
We require $0\le\beta\le1$, $|b|\le1$, $b\le\beta$ and $2(1-\beta)+b\ge0$. These give $0\le u\le1-v$ throughout. At a fixed $z$ on this interval the function $f(u,v)$ is nonincreasing as $\beta$ grows. Indeed the sign of its derivative is controlled by $-(1-v^2)+\beta z^2u\le0$. Thus on a step from $j/N$ to at most $(j+1)/N$ it suffices to verify
$$
 \frac{4(j+1)}N \int_0^1 f(u,v)\,dz\le1
$$
using the starting $\beta$ and the step's own intercept. At the first time $T$ with $\beta=1$ we have exactly $p_T$. If $T\ge3/2$, continue with the parabolas of Section 3 on the energy clock alone. This yields $C\le T-\tau(T)$ by Section 8.

Here is the finite check. Use $N=2^{15}$, $n=256$, $P=N2^{30}$, $S=2^{40}$. In this paragraph $P$ denotes just an integer denominator. At the start of a step let $X=P\beta$, initially zero. For a positive integer increment $r$ let $Y=X-jr$, so $b=Y/P$. Truncate the interval upon reaching one. Check $-P\le Y\le X<P$ and $2(P-\min(P,X+r))+Y\ge0$.

For the integral at the starting value take $n$ equal spatial subintervals. On each one, $v$ is affine and $u$ differs from its chord by at most $|b|/(8n^2)$. The chord pair lies in the diamond. Convexity and the Lipschitz bound 2 in $u$ show that the composite trapezoid sum plus $1/(4n^2)$ is an upper estimate. At $z=i/n$ put
$$
 w_i=\left\lceil\frac{S n^2 P^2}{n^2P^2-i^2X^2}\right\rceil,\qquad
 g(Y)=\sum_{i=0}^n m_i w_i
 \left[2n^2(P-X)+(n^2-i^2)Y\right]^2,
$$
where $m_0=m_n=1$ and other $m_i=2$. With $d_*=2n S(2n^2P)^2$ the trapezoid sum is bounded above by $g(Y)/d_*$. Choose a candidate increment from the larger root of the resulting quadratic inequality by integer square root. The verifier tests the inequality itself on every step,
$$
 4(j+1)\big(g(Y)+d_*/(4n^2)\big)\le N d_* .
$$
The quality of the candidate selection cannot invalidate an accepted step. The final step has $j=101532$ and
$$
 T=\frac{jr+P-X}{Nr}=\frac{10704694412968}{3454775558144}.
$$
Squaring the comparison $T-12963/100000<(2T/3)^{3/2}$ proves the upper bound in (17).

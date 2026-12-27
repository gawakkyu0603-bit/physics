# Single rejection bands for thermal radiation with a uniform slope threshold

**Partial result for [PC-91097](https://github.com/OpenRSI-Foundation/physics-commons/issues/9637).** There exists a finite constant $L_*$ such that a single finite rejection band attains the maximum for every temperature ratio $0<r<1$, slope limit $L\ge L_*$ and prescribed rejected power $0<m<W(r)$. No numerical threshold is claimed.

Part I gives a reduction to three ramps for all positive slope limits and budgets, and proves uniqueness for large rejection at fixed temperature ratio and slope limit. Part II proves coexistence of distinct maximizers at some budget for each $L\ge1$ and each temperature ratio. Parts III and IV prove the uniform slope theorem, first in the interior and then at the two temperature limits. Section numbers and equation tags restart in each part. We have not settled single-band existence below the threshold for intermediate budgets.

Zhang and Cui's [proposal and small-budget result](https://github.com/OpenRSI-Foundation/physics-commons/issues/9637) are the starting point. The related [PC-91058 proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9398) and [submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/10115) concern cutoff monotonicity for prescribed transmissivities.

## Part I. One rising ramp at most, and a unique optimizer at large rejection

**Partial result for [PC-91097](https://github.com/OpenRSI-Foundation/physics-commons/issues/9637).** For all allowed parameters an optimum exists among the profiles

$$
u(x)=\min\{D_b(x),\ \max\{D_c(x),U_a(x)\}\},
\qquad
D_z(x)=[L(z-x)]_0^1,\quad U_z(x)=[L(x-z)]_0^1,
\tag{1}
$$

where the brackets mean clipping to $[0,1]$, the parameters are finite, $a<b$, and $0\le c\le b$. Thus it suffices to compare the proposed single band against a profile with just one extra descending edge at the origin. An initial plateau at one, a positive valley, a zero valley of positive length, and a final peak below one are all covered.

**Large-rejection theorem.** For fixed $r,L$ and $m$ sufficiently close to $W=\int w$, the **unique** optimizer is $D_b$, with $b$ determined by the mass. Section 5 gives an explicit sufficient condition and proves the theorem for the entire Lipschitz class.

The open step is to show that $c=0$ can always be chosen or to exhibit a strict counterexample. The [pinned note of Zhang and Cui](https://github.com/DelicateNorman/radiation-notch/blob/8c33c7f6435605d3bba40c60f12e91ac29284ecb/proof.md) proves the single-band assertion itself for sufficiently small budget at fixed temperature ratio and slope. I use their gain transformation, spatial monotonicity, tail estimate and tail rearrangement, recalling the arguments below.

## 1. Two strict monotonicities

Use the problem's $H,C,s,r,L$ and put $d=H-C$, $w=x^3d$, $W=\int_0^\infty w$. At fixed mass $m=\int wu\in(0,W)$, maximize

$$
J=\int w B(x,u(x))\,dx,\qquad
B(x,v)=r\left(\frac{s(H)-s(H-vd)}{xd}-v\right).
$$

Indeed $\mathcal F(u)=\mathcal F(0)-(1-r)m+J$. Its marginal gain is

$$
P(x,v)=B_v(x,v)=r\left(\frac{\ell(H-vd)}x-1\right),
\qquad \ell(z)=\log(1+1/z).
$$

For each $x>0$, $P$ increases strictly from $0$ to $1-r$ with $v$. For $0<v<1$ it decreases strictly with $x$. To see this, the strictly convex function $1/t$ lies below its secant on $[z,z+1]$. Thus $Q(z)=z(z+1)\ell(z)$ satisfies $Q''(z)=2\ell(z)-(2z+1)/(z(z+1))<0$. For $n=(1-v)H+vC$ this gives

$$
x\frac{d}{dx}\ell(n)
=\frac{(1-v)Q(H)+vQ(C)}{n(n+1)}<\ell(n).
$$

On any bounded $x$ interval the functions extend smoothly at $x=0$ for $0\le v\le1$. Indeed $xn$ extends analytically with positive limit $1-(1-r)v$, and $\ell(n)/x=\log(1+x/(xn))/x$ has a removable singularity. Also $w(0)=0$, $w\sim(1-r)x^2$ at the origin, and $w\sim x^3e^{-x}$ at infinity.

The weight is **strictly log-concave**. Put $A=1/2$, $D=1/(2r)$ and $G=D-A>0$. The identity

$$
w(x)=\frac{x^3\sinh(Gx)}{2\sinh(Ax)\sinh(Dx)}
$$

gives

$$
(\log w)''=-\frac3{x^2}-\frac{G^2}{\sinh^2(Gx)}
+\frac{A^2}{\sinh^2(Ax)}+\frac{D^2}{\sinh^2(Dx)}
<-\frac1{x^2}.
$$

Consequently, for $F(x)=\int_0^x w$, the function $w\circ F^{-1}$ is strictly concave on $(0,W)$, since its derivative is $(\log w)'\circ F^{-1}$. It extends continuously to the endpoints.

## 2. Why a rising ramp has a positive second variation

Consider a straight rising ramp on $[s,e]$, $0\le s<e$, with heights $p$ and $q=p+L(e-s)$ in $[0,1]$. Write $f(x)=p+L(x-s)$, $M=\int_s^e w$ and

$$
\lambda=M^{-1}\int_s^e w(x)P(x,f(x))\,dx,\qquad
g(x)=w(x)(P(x,f(x))-\lambda).
$$

We claim the strict inequality

$$
\int_s^e w(x)P_v(x,f(x))\,dx
+\frac{g(s)-g(e)}L>0. \tag{2}
$$

Translate the ramp together with the window by $h\ge0$, preserving its endpoint heights, and let $\lambda(h)$ denote its new weighted mean marginal gain. For each $0<\theta<1$, let $x_\theta(h)$ be the spatial quantile in the translated window,

$$
F(x_\theta(h))=(1-\theta)F(s+h)+\theta F(e+h).
$$

Writing $x=x_\theta(h)$, we have

$$
0<x_\theta'(h)=
\frac{(1-\theta)w(s+h)+\theta w(e+h)}{w(x)}<1
$$

by the strict concavity in Section 1. In the quantile integral for $\lambda(h)$ the integrand is $P(x,p+L(x-s-h))$. Its spatial coordinate increases and its height coordinate decreases, with strictly nonzero speeds. Thus $\lambda'(0+)<0$. Differentiation under the integral is justified by the uniform speed bounds and smoothness on the compact coordinate range. Direct Leibniz differentiation gives

$$
M\lambda'(0+)=g(e)-g(s)-L\int_s^e wP_v,
$$

proving (2). This calculation does not require $P(x,f(x))$ to be monotone along an individual ramp.

## 3. An optimization with finitely many ramps

For $N\ge1$ consider the class of continuous paths on $[0,\infty)$ in $[0,1]$ with at most $N$ nonconstant straight pieces of slopes $\pm L$, allowing constant pieces only at $0$ and $1$. The terminal tail is constant at a cap. Merge adjacent pieces of equal slope. A single falling ramp clipped to $[0,1]$ supplies every interior budget by continuous variation of its intercept.

The class is sequentially compact for local uniform convergence. Indeed the uniform Lipschitz bound gives local uniform subsequential convergence. Pass to a further subsequence with fixed ordered list of piece types and all breakpoints converging in $[0,\infty]$. The surviving intervals have the indicated slopes or cap values. Intervals of length tending to zero disappear. Integrability and boundedness give continuity of mass and gain, so choose a maximizer at the prescribed budget.

### Independent first variations

Each ramp can be moved vertically by a small signed amount $\epsilon$ while keeping every other sloped line fixed. Reconnect the two adjacent pieces locally at their new intersections and clip at the caps. At a corner the graph is locally the minimum of the two lines at a peak, or their maximum at a valley, followed by clipping. At a pre-existing cap plateau the displaced line simply meets the same cap at its new intersection. At the free left endpoint one restricts the displaced clipped line to $x\ge0$. These prescriptions stay in the same class and may create a short cap plateau. For sufficiently small displacements the neighborhoods of distinct corners are disjoint, and every positive-length ramp survives. This works for simultaneous small displacements as well.

The first mass derivative of a ramp displacement is the mass $M$ of its original window, and the first gain derivative is $\int_s^e wP$. This follows from differentiation away from the finitely many contacts and dominated convergence. Equivalently, endpoint corrections are confined to intervals of length $O(|\epsilon|)$ with heights differing by $O(|\epsilon|)$. The first derivatives depend continuously on the displacements, since all surviving ramp intervals vary continuously. In particular each such mass derivative is positive.

If at least two ramps are present, the implicit function theorem permits any one displacement to be compensated by another. First-order optimality implies the same window mean $\lambda$ on every ramp. Necessarily $0<\lambda<1-r$. At the left endpoint $s$ of any rising ramp,

$$g(s)\le0,\qquad g(e)\ge0 \text{ at its right endpoint}.$$

Indeed $w(0)=0$, the cap signs follow from $P(x,0)=0$, $P(x,1)=1-r$, and a descending ramp has strictly decreasing $P$ along it, with mean $\lambda$. Thus a preceding descending ramp ends below the mean, and a following one begins above it.

### Second order at contacts

Write $K=J-\lambda\int wu$. For a rising ramp displacement the linear term of $K$ vanishes. The change to second order is

$$
\frac{\epsilon^2}{2}\left(\int_s^e wP_v+
\frac{\beta_s g(s)-\beta_e g(e)}L\right)+o(\epsilon^2),
\qquad 0\le\beta_s,\beta_e\le1. \tag{3}
$$

Here the endpoint coefficients can depend on the sign of the displacement. The interior term comes from integrating the displaced line over the original window. For clarity, to compute its endpoint corrections one may smoothly extend $B$ a little beyond the caps on this compact window. Relative to adding $\epsilon$ on the old ramp and zero elsewhere, the area correction at a valley is positive and the one at a peak negative. At a meeting with a constant cap the correcting triangle has base $|\epsilon|/L$ and height $|\epsilon|$. At an ordinary meeting with an opposite slope the base is $|\epsilon|/(2L)$ and height $|\epsilon|$. At a point contact with a cap, moving the intersection into the admissible range gives the latter triangle, and moving it outside gives the former by clipping. At $x=0$ the coefficient is immaterial since $w(0)=0$. Multiplication by the continuous marginal $w(P-\lambda)$ at the contact gives the corrections in (3), with an error $o(\epsilon^2)$.

By the endpoint signs the parenthesis in (3) is at least the left hand side of (2), hence strictly positive. Two distinct rising ramps have disjoint contact neighborhoods, being separated by a descending ramp of positive length. Displace one by $\epsilon$ and the other by $-(M_1/M_2)\epsilon+o(\epsilon)$ to preserve mass exactly. Their changes in (3) add. For all sufficiently small nonzero $\epsilon$ this strictly increases $K$ and therefore $J$, a contradiction.

The finite-class maximizer consequently has at most one rising ramp. With only cap plateaus, it has at most one descending ramp before it and one after it.

## 4. Passage to the full problem

For completeness the finite classes are dense at **exactly fixed budget**. Given any admissible $u$, first use the family

$$
u_t=(1-|t|)u+\max(t,0), \qquad -\delta\le t\le\delta,\quad 0<\delta<1 .
$$

The endpoint masses straddle $m$ by $\delta m$ and $\delta(W-m)$. On a fine mesh of $[0,R]$ interpolate each adjacent pair of endpoint values by the pointwise minimum of the two upper cones of slopes $\pm L$ and the constant $1$. This interpolation matches the data, varies continuously with $t$, and differs from $u_t$ by at most twice the mesh size times $L$. From $R$ continue by a downward ramp to zero, clipped there. The tail mass error is at most $\int_R^\infty w$. Taking $R$ large and the mesh fine retains the straddling, so an intermediate parameter achieves exact mass. Let $\delta\downarrow0$, the mesh size tend to zero and $R\to\infty$. The resulting functions converge locally uniformly to $u$, and the gains converge.

It follows that the suprema over the finite classes tend to the full supremum. All the corresponding maximizing profiles lie in the compact class with at most three ramps, at most one of them rising. A limit maximizes the full problem with the same restriction.

The terminal cap cannot be one. In that case replace the far tail by a descending clipped ramp ending at $b\to\infty$, removing mass $\Delta_b\ge\int_b^\infty w$ tending to zero. The gain loss is at most

$$
\frac{r}{b-1/L}\int_{b-1/L}^\infty w = O_L(\Delta_b/b).
$$

Indeed $H-vd\ge(1-v)H$ gives $P(x,v)\le-r\log(1-v)/x$ for $v<1$, hence $B(x,1)\le r/x$, and the tail ratio is bounded by the asymptotic in Section 1. Restore the removed mass by shifting any existing ramp upward slightly, as in Section 3. Such a ramp exists since $m<W$ and its gain per added mass approaches a strictly positive mean. For large $b$ these disjoint operations improve the unrestricted optimum. This argument follows the tail replacement in §13 of Zhang and Cui.

Thus the limiting optimizer ends in a downward ramp and zero tail. If there is an earlier descending ramp, call the zero intercepts of the first and last descending lines $c,b$ and that of the rising line $a$. They satisfy $0<c<b$ and $a<b$. The maximum in (1) joins the initial descent to the rise, and the minimum joins this rise to the final descent. Clipping takes care of all intervening plateaus. With no initial descent take $c=0$. A single falling ramp is covered by taking $c=0$, $a=-1/L$. This proves (1).

## 5. A unique optimum near full rejection

We first show that **every optimizer vanishes on some tail**, for an arbitrary budget. This gives a bound on its marginal price with no unknown profile parameters.

Let $u$ be any optimizer, $p(x)=P(x,u(x))$, and $d_0=1/L$. There is a number $\lambda$ such that $u$ maximizes $\int w(p-\lambda)v$ over all $L$-Lipschitz $v$ with values in $[0,1]$, without a mass constraint. In fact the first variation on segments at fixed mass gives maximality of $\int wpv$ at mass $m$. The maximum of this linear objective as a function of the mass is concave by mixing profiles, and has a supporting slope at the interior point $m$. This argument is from §8 of Zhang and Cui. Testing against $v=1$ yields

$$
\lambda\ge\frac{\int wp(1-u)}{W-m}>0,
$$

because a continuous profile with interior budget takes intermediate values on an open interval.

The weight satisfies

$$
-1+1/x\le(\log w)'(x)\le-1+4/x. \tag{4}
$$

Indeed use $t\le t\coth(tx)\le t+1/x$ in the hyperbolic formula of Section 1.

### Why the extreme tail is transmitted

There are arbitrarily large $x$ with $u(x)\le1/2$. Otherwise replace $u$ by $v_b=\min(u,D_b)$ for large $b$, removing mass $\Delta_b\ge\frac12\int_b^\infty w$. The same estimate as in Section 4 gives $J(u)-J(v_b)=O_L(\Delta_b/b)$. Restore the mass by mixing $v_b$ with the constant one in proportion $\theta_b=\Delta_b/(W-m+\Delta_b)$. By convexity the increase is at least $\theta_b\int wP(x,v_b)(1-v_b)$, which divided by $\Delta_b$ has strictly positive lower limit by dominated convergence. This contradicts optimality.

Next suppose $x>4+d_0$ and $0<h=u(x)\le1/2$. Take $0<\epsilon<h$ and lower the profile to the minimum of itself and the cone $h-\epsilon+L|y-x|$. At distance $s$ on either side the height removed is

$$
a_\pm(s)=[u(x\pm s)-h+\epsilon-Ls]_+.
$$

Each $a_\pm$ is nonincreasing by the Lipschitz condition, is positive at zero and vanishes for $s\ge d_0$. On either side $w(x\pm s)e^{-s}$ is nonincreasing on $[0,d_0]$ by (4). On the support of the removal,

$$
p(x\pm s)\le P(x-d_0,\min(1,h+Ls)).
$$

Averaging an increasing function against $w(x\pm s)a_\pm(s)\,ds$ gives at most its average against $e^s\,ds$, on any interval containing that support and contained in $[0,d_0]$. Indeed the likelihood ratio is nonincreasing, so its covariance with the increasing function is nonpositive, as follows by integrating the product of their differences over two independent draws.

For this application the support lies in $0\le s\le(1-h+\epsilon)/L$. The supporting inequality bounds $\lambda$ above by the mean of $p$ over the removed mass. Applying the comparison on both sides and letting $\epsilon\downarrow0$ gives

$$
\lambda\le
\frac{\int_h^1 e^{t/L}P(x-d_0,t)\,dt}{\int_h^1 e^{t/L}\,dt}
\le
\frac{r\int_0^1 e^{t/L}[-\log(1-t)]\,dt}
{(x-d_0)\int_{1/2}^1 e^{t/L}\,dt}.
$$

This is impossible for large $x$. Continuity, together with the arbitrarily distant points of height at most $1/2$, now gives $u=0$ on a tail.

### A uniform price bound and a budget threshold

Let $b=\sup\{x:u(x)>0\}$, so $0<b<\infty$ and $u(b)=0$. Lower the profile by taking its minimum with $D_{b-\epsilon/L}$. On $0\le s\le\min(b,d_0)$, the height removed at $b-s$ is
$\min(u(b-s),[u(b-s)+\epsilon-Ls]_+)$.
The removed height divided by $\epsilon$ is bounded by one everywhere since $D_b\ge u$ and $D_{b-\epsilon/L}\ge D_b-\epsilon$. Take the right derivative of the removed mass at $\epsilon=0$. Its density relative to $w$ is the indicator of $u(b-s)=Ls$ for $0<s<\min(b,d_0)$, with zero contribution elsewhere almost everywhere. This contact set is an initial interval because $u(b-s)-Ls$ is nonincreasing. It has positive length. Indeed near $b$ the coefficient $w(p-\lambda)$ is strictly negative, so the optimizer on $[b-\delta,b]$ must be the lowest admissible extension from its two traces, for small $\delta>0$. That extension is $\max\{0,u(b-\delta)-L(y-b+\delta)\}$ at $y$ in the interval. The definition of $b$ precludes a terminal zero interval ending at $b$, forcing $u(b-\delta)=L\delta$.

Consequently the supporting inequality and dominated convergence bound $\lambda$ by the mean of $P(b-s,Ls)$ against $w(b-s)$ on this initial contact interval. Since $P(b-s,Ls)\le P(0,Ls)$ and $w(b-s)e^{-s}$ is nonincreasing by (4), the same likelihood ratio comparison, extending the density by zero to $d_0$, gives

$$
\lambda\le\Lambda:=
\frac{\int_0^1 e^{t/L}P(0,t)\,dt}{\int_0^1 e^{t/L}\,dt}
<1-r,\qquad P(0,t)=r\left(\frac1{1-(1-r)t}-1\right).
$$

Choose $X=4+d_0$, and let $0<\rho<1$ solve $P(X,1-\rho)=\Lambda$. The following threshold is explicit and strictly positive,
$$
q_0=\min_{0\le x\le X}\int_0^{\rho d_0}w(x+s)(\rho-Ls)\,ds.
$$
If $0<W-m<q_0$ then $u>1-\rho$ on $[0,X]$. Indeed a smaller or equal value forces the displayed lower bound on the transmitted mass by the Lipschitz condition. Thus $p>\lambda$ there. The linear maximizer on this interval must be the largest Lipschitz extension of its right trace, namely $\min(1,u(X)+L(X-x))$. Otherwise raising the profile to that extension would strictly improve the linear objective. In particular $u=1$ throughout $[0,4]$.

### The rest of the spectrum

The tail rearrangement of §§12–13 of Zhang and Cui now applies from the common trace $u(4)=1$, since (4) gives strictly decreasing weight on $(4,\infty)$. Here are details to isolate what is needed. For each $t\in(0,1)$ move the superlevel set of $u$ in this tail to an initial interval $[4,y(t))$ of equal $w$-mass, possibly the whole tail. At each level the integral of $w(x)P(x,t)$ can only increase, strictly unless the sets already agree up to null sets. Integrating levels gives the comparison of $J$.

The rearranged profile preserves the Lipschitz bound. Write $M(t)=\int_4^{y(t)}w$. At levels above the tail infimum the first point $z(t)$ with $u=t$ satisfies $z(t)\le y(t)$. Immediately before this point a length $\delta/L$ lies in $t<u\le t+\delta$ up to endpoints for sufficiently small $\delta>0$. Therefore

$$
M(t)-M(t+\delta)\ge(\delta/L)w(z(t))\ge(\delta/L)w(y(t)).
$$

On the interval of finite endpoints this gives $-y'(t)\ge1/L$ almost everywhere. Monotonicity, including any jumps, gives $y(s)-y(t)\ge(t-s)/L$ for $s<t$ there. By taking intermediate levels this is the Lipschitz bound for the nonincreasing inverse profile. Its trace at $4$ is one because $y(t)\ge4+(1-t)/L$. Thus it glues to the unchanged prefix, and optimality forces $u$ to be nonincreasing by equality on almost all levels and continuity.

Finally choose a new $b$ so the clipped ramp $D_b$ has the prescribed mass. This ramp has the same trace at $4$. The smallest Lipschitz extension from that trace is $D_{4+d_0}$, so mass monotonicity gives $b\ge4+d_0$. The difference $D_b-u$ is nonnegative first and nonpositive later, since it is nonincreasing on the open ramp. The secant

$$
S(x)=\int_0^1 P(x,\theta u(x)+(1-\theta)D_b(x))\,d\theta
$$

is nonincreasing and strictly ordered between a point of positive difference and any later point of negative difference. Therefore the equal mass condition gives $\int w(D_b-u)S>0$ unless $u=D_b$. This proves uniqueness for all $0<W-m<q_0$.

## 6. Restrictions on the remaining double peak

Suppose a genuine three-ramp optimizer as in (1) exists. Write $s=\max(0,c-d_0)$, let $z$ be the end of its first descent, and put $v=L(c-z)$. Let $M_D,M_A$ be the window masses on the initial descent and the ascent respectively, and $k=M_D/M_A$. The common mean marginal gain of the three ramps is $\lambda$. Two more restrictions narrow the search.

### A long initial plateau is impossible

Let $T(y)=\int_y^\infty w$. We must have either $s=0$ or
$$
(\log w)'(s)>w(s)/T(s). \tag{5}
$$
Indeed $w/T$ is increasing because $T(y)/w(y)=\int_0^\infty w(y+t)/w(y)\,dt$ is decreasing by log-concavity. If $s>0$ and (5) fails, consider any regular level with two superlevel intervals $[0,l)$ and $(a',b')$. Here $l\ge s$ and the second interval has mass $\delta\le T(a')$. If $F(y)=F(l)+\delta$, concavity from Section 1 gives
$$
w(y)\le w(l)+(\log w)'(l)\delta
\le w(l)+w(a').
$$
The negative derivative of total superlevel mass in the level variable is $(w(l)+w(a')+w(b'))/L$, hence at least $w(y)/L$. The same bound holds with equality at regular levels with a single initial interval. The initial plateau guarantees such an initial interval at every level below one. The decreasing rearrangement on the whole half-line is thus Lipschitz by the level separation argument of Section 5, including any jump at a plateau. It improves the gain strictly. This proves (5).

### An initial descent without a plateau needs a positive valley

Suppose $s=0$, so $c\le d_0$. In fact we must have
$$
\frac{v}{Lc}>\frac{(1-k)^2}{2}. \tag{6}
$$

To see this, write $G=w(z)(\lambda-P(z,v))>0$. The strict inequality here follows from the strictly decreasing marginal along a descent. We first prove
$$
L\int_0^z w(x)P_v(x,L(c-x))\,dx>\frac zc G. \tag{7}
$$

For $0<\xi\le c$, let $R(\xi)$ denote the window mean of $P(x,L(\xi-x))$ for $0<x<\xi z/c$. Its left derivative at $c$ is strictly positive. In fact put $x=\xi t$ so the averaging interval becomes $0<t<z/c$. Along this scaling the derivative of $P$ is $(xP_x+yP_v)/\xi$ at $y=L\xi(1-t)$. This is positive in the interior. For a proof, set
$$
K(x)=\frac{1-e^{-(1/r-1)x}}{1-e^{-x/r}},\qquad
\frac{xP(x,y)}{r}=\log(1-yK(x)e^{-x})-\log(1-yK(x)).
$$
The function $K$ is strictly increasing, since $a/(e^{ax}-1)$ decreases with $a>0$. At fixed interior $y$ the displayed difference is strictly increasing with $x$, so $P+xP_x>0$. Also $yP_v\ge P$ by convexity of $P$ in its height and $P(x,0)=0$. Convexity follows immediately by differentiating the log difference twice.

The change in the normalized weighting with $\xi$ contributes a nonnegative covariance. The function $P(\xi t,L\xi(1-t))$ decreases in $t$, and its weight score $t(\log w)'(\xi t)$ decreases too. For the latter assertion differentiate $x(\log w)'(x)$ using Section 1. The result is
$$
G_1 h(G_1x)-A h(Ax)-D_1 h(D_1x),\qquad
h(y)=\coth y-y\,\mathrm{csch}^2 y,
$$
where $A=1/2$, $D_1=1/(2r)$ and $G_1=D_1-A$. This is negative since $h$ is positive and increasing on the positive axis, with $h(0+)=0$ and $h'(y)=2\,\mathrm{csch}^2 y\,(y\coth y-1)>0$. These derivatives are integrable on the fixed averaging interval since the weight score extends continuously at zero. This proves $R'(c-)>0$. Differentiation in the original spatial coordinate, with endpoint speed $z/c$, gives (7).

Now displace the initial descending line vertically by $\epsilon$ and the rising line by $\epsilon'=-k\epsilon+o(\epsilon)$ at exact mass, holding the final descent fixed. At the start of the initial descent the endpoint correction is zero since $w(0)=0$. At the far end of the ascent the correction is bounded as in (3).

If $v=0$, the valley correction to the Lagrangian $J-\lambda\int wu$ is bounded below by $-\big(G\epsilon^2+G_A(\epsilon')^2\big)/(2L)+o(\epsilon^2)$ where $G_A$ denotes $\lambda w$ at the start of the ascent. For a zero plateau this follows from separate triangles at its two ends. At a point contact with zero, $G_A=G$. If the new intersection is below zero the same separate cap correction applies, and otherwise the actual correction is $-G(\epsilon-\epsilon')^2/(4L)+o(\epsilon^2)$, which obeys the same lower bound. The area factor comes from the displacement of the intersection by $(\epsilon-\epsilon')/(2L)$ and the height difference $\epsilon-\epsilon'$ of the shifted lines at the old corner. Equations (2) and (7) with $z=c$ now give a strict positive second variation, impossible at an optimum.

For $v>0$ the valley correction is always $-G(\epsilon-\epsilon')^2/(4L)+o(\epsilon^2)$. By (2) the ascent's interior term together with the far endpoint term has second-order coefficient strictly greater than $k^2G/(2L)$ in powers of $\epsilon$. By (7) the descent contributes strictly more than $(z/c)G/(2L)$. Thus the total coefficient exceeds
$$
\frac{G}{2L}\left(\frac zc+k^2-\frac{(1+k)^2}{2}\right)
=\frac{G}{2L}\left(\frac{(1-k)^2}{2}-\frac{v}{Lc}\right).
$$
Since it cannot be positive, (6) follows. In particular an optimum with separated peaks and a zero valley requires a nonempty initial plateau.

## 7. Remaining scope

At fixed $a,c$ in the genuine two-peak case, increasing $b$ strictly increases mass whenever the final descent is active. Thus the mass constraint leaves at most two adjustable real parameters there. The conditions above do not rule out a short initial plateau or all positive valleys. Parts III and IV exclude these possibilities for all sufficiently large slope limits.

## Part II. Coexistence of distinct optimal profiles

**Additional theorem for [PC-91097](https://github.com/OpenRSI-Foundation/physics-commons/issues/9637).** For every $0<r<1$ and $L\ge1$, there is at least one $m_*\in(0,W)$ at which two different profiles maximize the free energy. One vanishes at zero frequency and the other is positive there. Both can be chosen in the reduced family (1) of Part I.

This rules out uniqueness over the entire parameter range. It is compatible with the existence of a single-band optimizer at each budget. In fact one of the two optimizers at the coexistence budget is a single band.

## 1. A forbidden initial ramp

Retain the notation $w,P,W$ and the reduction of the accompanying proof. We claim that a reduced optimizer cannot start at zero with slope $+L$ on a nonempty initial interval. Such an optimizer would consist of a rising ramp starting at the origin, a possible plateau at one, a falling ramp and a zero tail. If its maximum is $h>0$, the two ramps pass through height $t\in(0,h)$ at

$$
x_A(t)=t/L,\qquad x_D(t)=b-t/L,\qquad x_D(t)>x_A(t).
$$

Their mean marginal gains must agree by the independent first variations in Section 3 of the proof. In computing these means the densities on $t$ are proportional to $w(x_A(t))$ and $w(x_D(t))$, respectively.

Write $\beta=1/r-1>0$. Since

$$
w(x)=\frac{x^3 e^{-x}(1-e^{-\beta x})}
{(1-e^{-x})(1-e^{-(\beta+1)x})},
$$

the function $k=(\log w)'$ obeys

$$
k(x)=\frac3x-1-\frac1{e^x-1}
+\frac{\beta}{e^{\beta x}-1}
-\frac{\beta+1}{e^{(\beta+1)x}-1}
>\frac2x-1.
$$

Here $a/(e^{ax}-1)$ is decreasing in $a>0$. As $x_A(t)\le1$ and $k(x_D(t))>-1$, the logarithmic derivative of $w(x_A(t))/w(x_D(t))$ is $(k(x_A(t))+k(x_D(t)))/L>0$. Thus the increasing function $P(x_D(t),t)$ has strictly larger mean under the ascending-ramp density than under the descending-ramp density, by strict positive covariance with the density ratio. But $P(x_A(t),t)>P(x_D(t),t)$ pointwise. Hence the ascending mean exceeds the descending one, a contradiction.

## 2. Stability at positive budgets

Let $\mathcal R$ be the compact class of profiles made of at most three straight ramps, each of slope $\pm L$, with at most one rising ramp and all constant pieces at the caps. Compactness is for local uniform convergence, as in Section 3 of the proof. For every interior budget at least one global optimizer belongs to $\mathcal R$, by Section 4. Each optimal member vanishes on a tail by Section 5.

If $m_j\to m\in(0,W)$ and optimal members $u_j$ of $\mathcal R$ at those budgets converge locally uniformly to $u$, then $u$ is optimal at mass $m$. Mass and gain are continuous under this convergence by dominated convergence. For any competitor at $m$, mixing it with zero or one in a proportion tending to zero realizes masses $m_j$ and converges uniformly back to the competitor. Passing to the limit proves the assertion.

Suppose $u_j(0)>0$ but $u(0)=0$. Write $h_j=u_j(0)\to0$. For large $j$ a purely descending profile is impossible since $m_j\le Wh_j$ would give $m=0$. The profile cannot start with a plateau since $0<h_j<1$. Thus it either rises immediately or initially descends without an initial plateau. In the latter case Section 6 of the proof excludes a zero valley, so its rising ramp starts at some $z_j\le h_j/L$. In the former case take $z_j=0$. Its height at $z_j$ lies in $[0,h_j]$.

The peak at the far end of this rising ramp has height at least $m_j/W$ for large $j$, since $h_j<m_j/W$. The rising intervals therefore start at points tending to zero and have lengths bounded away from zero. Their limit is an initial rising interval of slope $+L$ from height zero. Section 1 excludes precisely this case. We have proved that limits of positive-origin optimal members at interior budgets retain a positive value at the origin.

## 3. Both classes occur

The large-budget theorem of Section 5 of the proof supplies budgets where the only optimizer has positive value at zero. At small budgets the theorem of [Zhang and Cui, §§3–14](https://github.com/DelicateNorman/radiation-notch/blob/8c33c7f6435605d3bba40c60f12e91ac29284ecb/proof.md) supplies the other class. Here is also a short direct check for the weaker small-budget fact needed here.

Suppose along $m_j\downarrow0$ there were positive-origin optimal members of $\mathcal R$. They tend locally uniformly to zero by compactness and strict positivity of the weight in the interior. For large $j$ an initial plateau is impossible. If a rising ramp occurs, it begins by $u_j(0)/L$ as in Section 2, so its peak also tends to zero, since it occurs no later than one ramp length afterwards. If no rising ramp occurs the maximum is at the origin. In either case the maximum height $H_j$ tends to zero and is attained in a common compact interval. The profile stays at least $H_j/2$ over the following length $H_j/(2L)$, and $w(x)\ge c x^2$ on a slightly enlarged compact interval for some $c>0$. Thus $m_j\ge c' H_j^4$. Since $P(x,v)\le P(0,v)\le C_r v$, this implies $J(u_j)=O(m_j^{5/4})$.

Instead use the rising ramp $U_a=[L(x-a)]_0^1$ of the same mass $m_j$, with $a\to\infty$. Its mass is comparable to $a^3e^{-a}$ by the tail asymptotic for $w$ and its fixed-width rise. On $[a+1/L,a+1/L+1]$ it equals one and $B(x,1)\ge c_r/x$ for large $x$. Indeed $xP(x,1/2)\to r\log 2$ by the logarithmic formula in Section 6 of the proof, and $P$ increases in height. Therefore $J(U_a)\ge c''m_j/\log(1/m_j)$ for large $j$, a contradiction.

Now let $m_*$ be the supremum of interior budgets admitting an optimal member of $\mathcal R$ with value zero at the origin. The two endpoint results give $0<m_*<W$. A sequence of these budgets converging to $m_*$ and compactness give a zero-origin optimizer there. Taking budgets strictly above $m_*$ approaching it gives, by Section 2, a positive-origin optimizer there too. Both are members of the reduced family by their shape and zero tails. The zero-origin member has no initial descent and hence is a single band. By Section 1 its rising edge starts at strictly positive frequency.

## Part III. A single band at every budget for sufficiently large slope limits

**Theorem for [PC-91097](https://github.com/OpenRSI-Foundation/physics-commons/issues/9637).** For each fixed $0<r<1$ there exists a finite $L_0(r)$ such that **for every $L\ge L_0(r)$ and every $0<m<W$**, a maximizer is a single rejection band of the stated form. The threshold may be chosen uniformly for $r$ in any compact subinterval of $(0,1)$.

This is an existence theorem. It gives neither an explicit optimal threshold nor a claim for all positive slopes. In particular coexistence in Part II at some budgets does not interfere with the theorem.

Use the notation of the finite-ramp reduction in Part I. We use Sections 1–4 of that proof, together with the weight bound and decreasing-tail rearrangement from Section 5. Put $d=1/L$ for the horizontal length of a full ramp.

## 1. Conditions on a putative extra peak

By the reduction there is an optimum among (1). If this optimum is not a single band, its successive genuine ramps descend, rise and descend, and all three window means of $P$ equal the same $\lambda$. The first descent starts at $s=\max(0,c-d)$, with zero intercept $c$. Its terminal height $v$ is the height where the ascent starts, allowing a plateau of zero height between them. Write $e$ for the right end of the ascent, $h>v$ for its peak height, and $b$ for the zero intercept of the final descent. There may be a plateau at height one before the final descent. We have

$$
b>c,\qquad b-dh\ge e.
$$

Indeed if $z=c-dv$ is the first descent's endpoint, $e\ge z+d(h-v)$ and $b\ge e+dh$, giving $b-c\ge2d(h-v)>0$.

First, $s<4$. Otherwise the profile is one up to $s$ and $w$ is decreasing from $s$ onward by (4) in the reduction. On that tail the decreasing rearrangement of Section 5 of the reduction preserves the Lipschitz bound and improves the objective strictly since there is a subsequent rise. Equivalently one can use (5) in Section 6.

Second, **$e>1$**. At levels $v<t<h$ the ascending and final descending crossings are $x_A=e-d(h-t)$ and $x_D=b-dt$. If $e\le1$, then $k(x)=(\log w)'(x)>2/x-1$ implies

$$
\frac{d}{dt}\log\frac{w(x_A)}{w(x_D)}=d\big(k(x_A)+k(x_D)\big)>0.
$$

For the bound on $k$, use $w=x^3e^{-x}(1-e^{-\beta x})/[(1-e^{-x})(1-e^{-(\beta+1)x})]$ with $\beta=1/r-1$ and the decrease of $a/(e^{ax}-1)$ in $a$. The comparison of the two weighted means now has three steps. Conditioning the descending mean on $t>v$ cannot decrease it because $P(x_D,t)$ increases with $t$. Reweighting that conditional mean by the strictly increasing ratio $w(x_A)/w(x_D)$ strictly increases it by positive covariance. Finally $P(x_A,t)>P(x_D,t)$ pointwise. The ascending mean therefore exceeds the descending mean, which contradicts stationarity.

In particular, if $c\to0$ along a sequence with $d\to0$, we must eventually have $v=0$ and a **positive-length** zero plateau. Otherwise the rise would end at $e\le c+d$, contradicting $e>1$. The ascent then has no contact with the first descent.

## 2. The mean on a full descending ramp

For $y\ge d$ define

$$
K_d(y)=
\frac{\int_0^1 w(y-dt)P(y-dt,t)\,dt}
{\int_0^1 w(y-dt)\,dt}.
$$

In the interior of the spatial half-line,

$$
K_d(y)\longrightarrow B(y,1),\qquad
K_d'(y)\longrightarrow \partial_y B(y,1)<0
\tag{1}
$$

uniformly on each compact subinterval of $(0,\infty)$. This follows by differentiating numerator and denominator on compact rectangles, on which $w>0$ and $P$ is smooth even at the endpoint heights. Strict negativity follows by integrating the strict spatial derivative for interior heights. For the tail, when $y-d\ge4$ the logarithmic derivative of $w$ is between $-1$ and $0$. Thus

$$
K_d(y)\le\frac{r e^d}{y-d}\int_0^1-\log(1-t)\,dt
=\frac{r e^d}{y-d}.
\tag{2}
$$

When $c\ge d$ and $b\ge d$, the common-mean condition implies

$$
K_d(c)\le\lambda\le K_d(b). \tag{3}
$$

In fact the first down-ramp retains the upper portion $v<t<1$ of the full window, while the final one retains the lower portion $0<t<h$. In each window the marginal increases strictly with $t$.

## 3. A contradiction away from the origin

Suppose a genuine three-ramp optimum exists for a sequence $d\downarrow0$. By Section 1, pass to a subsequence with $c\to c_*\in[0,4]$. If $c_*>0$, both $c,b$ eventually exceed $d$. Also $K_d(c)$ stays bounded below by a positive constant by (1). Equations (2) and (3) imply that $b$ stays bounded. Thus for all large indices both $c$ and $b$ belong to a common compact subinterval of $(0,\infty)$ where $K_d$ is strictly decreasing by (1). This contradicts (3) and $b>c$.

## 4. Two scales near the origin

Suppose now $c\to0$. There is eventually a positive-length zero plateau between the first two ramps, by Section 1. Pass to a further subsequence such that $C=c/d$ tends to a limit in $[0,\infty]$.

### The first descent is far from zero relative to its own width

If $C\to\infty$, then $c>d$ eventually and $w(c-dt)/w(c)\to1$ uniformly in $0\le t\le1$, because $w(x)/x^2\to1-r>0$ and $d/c\to0$. It follows that $K_d(c)\to B(0,1)$. In contrast $b>1$ ensures

$$
\limsup K_d(b)\le B(1,1)< B(0,1).
$$

Indeed apply (1) on bounded subsequences and (2) on subsequences tending to infinity. This contradicts (3).

### The endpoint lies within a bounded number of ramp widths

For $C>0$ let $R_d(C)$ be the mean marginal gain of the clipped initial descent with zero intercept $dC$. When $0<C\le1$, substituting $x=dCy$ gives

$$
R_d(C)=
\frac{\int_0^1 y^2 A(dCy)P(dCy,C(1-y))\,dy}
{\int_0^1 y^2 A(dCy)\,dy},\qquad
A(x)=w(x)/x^2,\quad A(0)=1-r.
$$

The right hand side extends smoothly to $C=0$. On $[0,1]$ it converges in $C^1$ as $d\to0$ to
$$
3\int_0^1 y^2P(0,C(1-y))\,dy.
$$
The derivative of this limit is strictly positive at every $C\in[0,1]$ since $P_v(0,t)>0$. For $1\le C\le M$, with any fixed finite $M>1$, the full descent instead gives
$$
R_d(C)=
\frac{\int_0^1 (C-t)^2 A(d(C-t))P(d(C-t),t)\,dt}
{\int_0^1 (C-t)^2 A(d(C-t))\,dt}.
$$
This also converges in $C^1$ on its compact interval. Its limit is the mean of $P(0,t)$ with weight $(C-t)^2$. Its derivative is the covariance of $P(0,t)$ and $2/(C-t)$ under that normalized weight. Both functions increase strictly in $t$, so this derivative is strictly positive, including at $C=1$ where the score is integrable against the weight. The $C^1$ convergence in both calculations follows from smoothness of $A$ and $P$ at $x=0$ and the positive limiting denominators. The one-sided formulas agree in value and derivative at $C=1$ since the moving endpoint has weight $w(0)=0$.

Consequently for every finite $M>1$ and all sufficiently small $d$,
$$
R_d'(C)>0\qquad(0<C\le M).
$$

This is impossible at the presumed optimum. For fixed $d$ vary $C$ by a small signed amount $\epsilon$. This shifts the initial sloped line vertically by exactly $\epsilon$, with both caps respected. The positive zero gap allows it to be moved independently of the ascent. The derivative of $J-\lambda\int wu$ for that descent at parameter $C'$ is its ramp window mass times $R_d(C')-\lambda$, by first variation. At $C'=C$ this vanishes and its derivative is strictly positive, since the mass is positive and $R_d'(C)>0$. Compensate by moving the ascending line to restore exact mass, leaving the last descending line fixed. Section 3 of the finite-ramp reduction gives a strictly positive second variation from the ascent, including a possible point contact with the upper cap. The two changes add because their supports are disjoint. This contradicts maximality and exhausts the cases.

## 5. Quantifiers

The contradiction excludes three-ramp optima in the reduced family for every sufficiently small $d$, independently of the budget. The reduction supplies an optimizer in that family for every budget. The remaining shapes are precisely single bands, including purely falling clipped ramps.

If $r$ ranges over a compact subinterval of $(0,1)$, a hypothetical sequence of failures with $L\to\infty$ has a subsequence with $r\to r_*\in(0,1)$. All local smoothness statements and convergences above hold along that subsequence with limiting temperature ratio $r_*$. The strict derivative signs and the gap $B(0,1)-B(1,1)>0$ hold at $r_*$, and the tail estimate (2) is uniform. This gives the same contradiction, proving the stated uniformity.

## Part IV. Uniformity of the large-slope theorem over both temperature endpoints

**Theorem.** There is an absolute finite $L_*$ such that the single-band existence assertion in [PC-91097](https://github.com/OpenRSI-Foundation/physics-commons/issues/9637) holds simultaneously for all $0<r<1$, all $L\ge L_*$ and all $0<m<W(r)$. The proof is nonconstructive. It does not specify a numerical value of $L_*$.

We complement the large-slope proof in Part III by treating the endpoint sequences $r\to0$ and $r\to1$. Use its notation $d=1/L$, $s,c,v,e,h,b$, $K_d$ and $R_d$, with temperature dependence implicit. We also use the two exclusions in Part I, Section 6.

Suppose a sequence of genuine three-ramp optima exists with $d\to0$. Pass to a subsequence with $c\to c_*\in[0,4]$ and $r$ convergent. An interior limit of $r$ has already been excluded. We always have $b>c$, $b>1$ and $s<4$. When $c\to0$ the first two ramps are separated by a positive-length zero plateau. In this case Section 6 of the reduction implies $c>d$. When $c_*>0$ we also have $c>d$ eventually. Thus throughout, after discarding finitely many indices,

$$
K_d(c)\le K_d(b),\qquad c>d. \tag{1}
$$

Whenever $v=0$, we have in addition
$$
K_d'(c)\le 0. \tag{2}
$$
Indeed an increase in the descending line's vertical intercept shifts $c$ right by $d$ times that increase. At the common price the Lagrangian's second derivative for this descent alone, allowing clipping at both ends, is its positive window mass times $dK_d'(c)$. A positive derivative of the mean would therefore contradict maximality by compensation with the ascent, as in Section 4 of the large-slope proof. If the valley is a single zero contact, the sum of the two separate clipping corrections is a lower bound for the true second-order change, as verified in Section 6 of the reduction. The same contradiction applies. Only (2) will be needed.

We will use the following elementary bound. Let $\langle\cdot\rangle_d$ denote averaging on $[0,1]$ with density proportional to $e^{dt}$. For $y\ge d$ and $Y\le y-d$ with $Y\ge0$,
$$
K_d(y)\le\langle P(Y,t)\rangle_d. \tag{3}
$$
In fact $P(y-dt,t)\le P(Y,t)$ and $w(y-dt)e^{-dt}$ is nonincreasing in $t$ by $(\log w)'\ge-1$. The same upper bound with $Y=0$ also holds for the mean over the final ramp truncated at any $h\le1$.

## 1. The cold limit $r\to0$

Normalize the prices by $r$. On compact subintervals of $0<x<\infty$ the weight tends in $C^1$ to $x^3H$, and for $0<t<1$
$$
\frac{P(x,t)}r\longrightarrow
P_*(x,t)=\frac{\log(1-te^{-x})-\log(1-t)}{x}.
$$
The convergence at each such height holds also for the spatial derivative, uniformly on these compact intervals, by the explicit logarithmic formula in Section 6 of the reduction. The numerator of $P_*$ is strictly concave in $x$ and vanishes at zero, so $\partial_x P_*<0$. By the same logarithmic formula,
$$
0\le -xP_x(x,t)\le P(x,t)\le -\frac r x\log(1-t).
$$
This integrable majorant on compact spatial intervals yields $C^1$ convergence of $K_d(y)/r$ to $\int_0^1 P_*(y,t)\,dt$ there, by integrating the suprema of the pointwise errors over $t$. If $c_*>0$, the strictly negative limiting derivative contradicts (1) exactly as in Section 3 of the large-slope proof. Boundedness of $b$ there follows from the same tail estimate divided by $r$.

Suppose $c\to0$. Then $K_d(b)/r$ stays bounded by (3) with $Y=1/2$. Write $C=c/d>1$ and pass to a subsequential limit in $[1,\infty]$. For small $x$, uniformly as $(x,r)\to(0,0)$,
$$
A(x,r)=w(x)/x^2=xH-x/(e^{x/r}-1)\to1,\qquad |A_x(x,r)|=O(1).
$$
Indeed $A=f(x)-r f(x/r)$ with $f(u)=u/(e^u-1)$ smooth at zero and with bounded derivative on the positive axis. For each fixed $t<1$,
$$
\frac{P(x,t)}r\to\frac{t}{1-t},\qquad
\frac{xP_x(x,t)}r\to0,\qquad (x,r)\to(0,0). \tag{4}
$$
To see this, $x n=(1-t)f(x)+t r f(x/r)$ tends to $1-t$ and has bounded spatial derivative. Apply the smooth extension at $x=0$ of $\log(1+x/z)/x-1$ for $z$ near $1-t>0$. These convergences are uniform over heights in $[0,1-\epsilon]$ for each $\epsilon>0$.

If $\lim C>1$, the normalized weight in $K_d(c)$ tends to a density proportional to $(\lim C-t)^2$ for finite limit, or the uniform density for infinite limit. Both are strictly positive at $t=1$. Fatou's lemma with (4) gives $K_d(c)/r\to\infty$, contradicting (1).

It remains to consider $C\to1$ from above. For $u=C-t$ and $x=du$ set
$$
D(C)=\int_0^1 u^2 A(du,r)\,dt,\qquad
\gamma=D'(C)/D(C).
$$
Here primes hold $r,d$ fixed. Along the sequence $D\to1/3$ and $\gamma\to3$. Differentiate the full-window mean $R_d(C)=K_d(dC)$ to obtain
$$
\frac{D(C)}r R_d'(C)
=\int_0^1 u A(x,r)
\left[
\left(2+\frac{xA_x(x,r)}{A(x,r)}-\gamma u\right)\frac{P(x,t)}r
+\frac{xP_x(x,t)}r
\right]dt. \tag{5}
$$
The integrand is nonnegative near $t=1$ uniformly for all large indices. Indeed $xP_x\ge-P$, $xA_x/A\to0$ uniformly and $\gamma u$ is uniformly small there. On the remaining compact height interval it is uniformly bounded by (4). Fatou's lemma after adding a fixed lower-bound correction therefore gives
$$
\liminf \frac{D(C)}r R_d'(C)
\ge\int_0^1 (2-3(1-t))t\,dt=\frac12.
$$
Thus $R_d'(C)>0$ eventually, contradicting (2) since the zero plateau is present. This includes the narrow transition in which the first plateau width is small compared with $d$.

## 2. The nearly equal temperature limit $r\to1$

Put $\delta=1-r$, $\widehat P=P/\delta$, $\widehat w=w/\delta$, and $\widehat K_d=K_d/\delta$. The expansions needed on bounded spatial intervals, including the origin, are
$$
\widehat P(x,t)=t-\delta f_0(x)t(1-t)+O(\delta^2),
\qquad f_0(x)=\frac{x}{2}\coth(x/2), \quad f_0(0)=1,
\tag{6}
$$
$$
\widehat w(x)=x^2 A_\delta(x),\qquad
A_\delta(x)=\frac{x^2}{4\sinh^2(x/2)}+O(\delta).
\tag{7}
$$
The coefficients and remainders are smooth, with the same orders after any fixed finite number of spatial and height differentiations. Indeed $xn=(1-t)f(x)+tr f(x/r)$ with the smooth $f$ of Section 1, and $\log(1+x/(xn))/x$ has a smooth extension. The factors vanishing at $\delta=0$ may be divided by $\delta$ by integrating their $\delta$ derivatives. For example, writing $S=H(1+H)$ at positive $x$ gives $H-C=xS\delta+xS(1-f_0)\delta^2+O_x(\delta^3)$, and expanding $\ell(H-t(H-C))$ gives (6). Smoothness of the original extended expressions gives the uniform remainder bounds. In particular $A_\delta$ is bounded away from zero on any fixed compact interval for all sufficiently small $\delta$.

### 2.1. Near the origin

If $c\to0$ then $v=0$. As in the cold limit, pass to a subsequential limit of $C=c/d\ge1$. For bounded $C$ the mean $\widehat K_d(dC)$ converges in $C^1$ on compact $C$ intervals in $[1,\infty)$ to the mean of $t$ with density proportional to $(C-t)^2$, using (6)–(7). Its derivative is strictly positive by the covariance computation of Section 4 in the large-slope proof. This contradicts (2).

If $C\to\infty$, the density in $\widehat K_d(c)$ is uniform up to a relative $O(d/c)$ error by (7). Consequently
$$
\widehat K_d(c)=\tfrac12-\delta f_0(0)/6+o(\delta)+O(d/c).
$$
The upper bound (3) with $Y=1/2$, divided by $\delta$, gives
$$
\widehat K_d(b)\le\tfrac12-\delta f_0(1/2)/6+O(\delta^2+d).
$$
Since $f_0(1/2)>f_0(0)$, (1) forces $\delta=O(d/c)$. The derivative of the mean has the exact form
$$
\widehat K_d'(c)=
\mathbb E[\widehat P_x(c-dt,t)]
+\operatorname{Cov}(\widehat P(c-dt,t),k(c-dt)),
\quad k=(\log w)',
$$
under the actual normalized window density. The expectation is $O(\delta)$ by (6). The first function in the covariance has $t$-derivative at least $1/2$ eventually. The second has $t$-derivative at least $d/c^2$ since $k'(x)<-1/x^2$. By the double-integral covariance identity, the covariance is at least $d\,\operatorname{Var}(t)/(2c^2)$, with variance tending to $1/12$. It dominates $O(d/c)$ as $c\to0$, contradicting (2).

### 2.2. A positive limiting location excludes a positive valley

Now let $c_*>0$. The starting plateau has $s=c-d\to c_*>0$. By the necessary plateau condition (5) in Section 6 of the reduction,
$$
k(s)>w(s)/\int_s^\infty w .
$$
The right hand side is bounded below by a positive constant since $w(s)/\delta$ has a positive limit and $\int w/\delta$ stays bounded. The latter follows directly by rescaling the cold occupation in $\int x^3(H-C)$, which equals $(1-r^4)\int x^3H$. Thus the limiting score
$$
k_0(x)=4/x-\coth(x/2)
$$
is strictly positive at $c_*$, and $k$ stays bounded below by a positive constant nearby.

Suppose $v>0$ along a subsequence. The ascent begins immediately after the first descent, so all of its points converge to $c_*$. If $h<1$ the final ramp begins immediately as well and also lies near $c_*$. The comparison in Section 1 of the large-slope proof applies since the scores of both windows are positive. It contradicts equality of their means.

We may therefore assume $h=1$. Both initial descent and ascent cover the same heights $[v,1]$, with positions $x_D=c-dt$ and $x_A=c+d(t-2v)$. The mean of $\widehat P$ on the ascent is $(1+v)/2+O(d+\delta)$ uniformly in $v$, by (6) and the bounded score on this compact interval. Its equality to the final mean, at most $1/2+O(d+\delta)$ by (3) with $Y=0$, implies $v\to0$.

The ratio $w(x_A)/w(x_D)$ converges uniformly to one and has derivative in $t$ bounded below by a positive constant times $d$, since its logarithmic derivative is $d(k(x_A)+k(x_D))$. Reweighting the descending-window average of $\widehat P(x_D,t)$ by this ratio increases the mean by at least a positive constant times $d$, by covariance. Indeed $\partial_t[\widehat P(x_D,t)]\ge1/2$ along the window and the height variance tends to $1/12$. Replacing $x_D$ by $x_A$ then costs at most $O(\delta d)$ by (6). The ascending mean is strictly larger, a contradiction. This excludes $v>0$ along any subsequence, leaving (2) in force.

### 2.3. A positive limiting location with a zero valley

On any compact spatial subinterval of $(0,\infty)$ the full mean has expansion
$$
\widehat K_d(y)=\frac12-\frac{d}{12}k_0(y)-\frac{\delta}{6}f_0(y)
+O((d+\delta)^2)
\tag{8}
$$
in $C^2$. To see this, expand $w(y-dt)/w(y)=1-dt\,k_0(y)+O(d^2+d\delta)$ and use (6) in the normalized integral. Smoothness from (6)–(7) justifies the differentiated remainder. The relevant derivative signs at $x>0$ are
$$
k_0'(x)<0,\qquad k_0''(x)>0,\qquad f_0'(x)>0,\qquad f_0''(x)>0.
$$
For the second sign put $z=x/2$. Then
$k_0''(x)=8/x^3-\cosh(z)/(2\sinh^3 z)>0$ since $\sinh^3 z>z^3\cosh z$. For the latter inequality the derivative of $\log(\sinh^3 z/(z^3\cosh z))$ has the sign of $z(3+2\sinh^2z)-3\sinh z\cosh z$, whose derivative is $4\sinh z\,(z\cosh z-\sinh z)>0$. The other signs follow from $\sinh z>z$, $\sinh z\cosh z>z$, and $z\coth z>1$.

If $b$ stays bounded along a subsequence, $c$ and $b$ lie in a common compact interval where (8) is strictly concave for large indices. Then $b>c$ and $\widehat K_d'(c)\le0$ imply $\widehat K_d(b)<\widehat K_d(c)$, contradicting (1).

If $b\to\infty$, (8) and (2) first imply $d=O(\delta)$, since the $d$ term in the derivative has strictly positive coefficient near $c_*$. Therefore $\widehat K_d(c)\ge1/2-C_1\delta$ for some fixed constant $C_1$. For any fixed large $Y$, eventually $b-d\ge Y$, so (3) and (6) imply
$$
\widehat K_d(b)\le\tfrac12+d/12-\delta f_0(Y)/6+O_Y((d+\delta)^2).
$$
Here the linear tilt coefficient $1/12$ is independent of $Y$. Choose $Y$ so large that $f_0(Y)/6>C_1+\sup(d/\delta)/12+1$ on the retained sequence. With that fixed $Y$, (1) fails for all large indices.

All subsequential limits are excluded. Thus a finite temperature-independent slope threshold exists. The analysis leaves the range below that threshold open.

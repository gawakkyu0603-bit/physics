# The Kerr photon rocket has the circular-orbit infimum

**PC-91096.** In the [stated problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/9635), the answer is **yes**. With $a=15/16$, $T=59/16$ and the specified $s(E)$, put

$$
 g=2/r-1,\qquad D=\sqrt{\Delta},\qquad b(E,r)=\sqrt{E^2+g},
 \qquad I(E)=\int_1^E\frac{du}{b(u,s(u))}.
$$

Every allowed finite trajectory costs at least $I(T)$. Together with the upper construction of Zhang and Cui, this gives

$$
 C_\infty=I(T),\qquad 0\le C_n-I(T)=O(n^{-2}).
$$

The new step is the lower bound. We construct a function of the radius and velocity that can only decrease during free flight and whose increase at each impulse is at most its cost. The radius dependence and the distinction between inward and outward motion are essential to the argument. They avoid the obstruction for functions of $(E,L)$ alone in [Zhang and Cui, §8](https://github.com/DelicateNorman/kerr-photon-rocket/blob/4556832cf3b731e4f3cef3cf25331296ecfad53c/proof.tex). Sections 1 and 5 below recall and justify the relevant kinematics and upper bound from §§3–5 of that note.

## 1. Kinematics and the angular momentum at zero radial speed

In the orthonormal frame given by the three squared forms of the problem, write

$$
 X=E(r^2+a^2)-aL,\qquad
 P=X^2-D^2[r^2+(L-aE)^2],\qquad V=r^2 U^r .
$$

The components of $U$ are $(X/(rD),V/(rD),(L-aE)/r)$, with $X>0$ and $V^2=P$. The same frame gives $E_\gamma(r^2+a^2)-aL_\gamma>0$ for any future null pulse. Hence $E_\gamma<0$ implies $L_\gamma<0$. Conservation implies strict increase of both specific quantities from their positive initial values. In particular every coast has

$$
 1\le E\le T,\qquad L>0.
$$

If $d=\operatorname{arcosh}(-U\cdot\widetilde U)$, squaring the momentum balance gives $\widetilde m/m=e^{-d}$. The negative exhaust energy gives $\widetilde E>e^dE$. The cost is the sum of the distances $d$ on the hyperboloid of future unit velocities.

Until otherwise indicated let $r_+<r<2$. For fixed $E,r$ the largest admissible $L$ is

$$
 \ell(E,r)=aE+\frac{aE-Db}{g}.
$$

Indeed $P/r^2=g(L-aE)^2-2aE(L-aE)+r^2E^2-D^2$. Its lower root is $\ell$, and at $L-aE=r^2E/a$ one has $X=0$ and $P<0$. Thus the future sheet is exactly $L\le\ell$, with equality precisely at $U^r=0$. In particular $P_L(E,\ell,r)=-2r^2Db<0$.

We will need the strict monotonicity of $\ell$ on either side of its minimum. Put $s=x^2$ and

$$
 E=\frac{x^3-2x+a}{x^{3/2}\sqrt{x^3-3x+2a}},\qquad
 L_c=\frac{x^4-2ax+a^2}{x^{3/2}\sqrt{x^3-3x+2a}} .
$$

On $[6/5,5/4]$, $p=x^3-3x+2a$ is positive and increasing. The derivative of $E$ is $(x^4-6x^2+8ax-3a^2)/(x^{5/2}p^{3/2})$. Its numerator increases with derivative $4p$ and is negative at $5/4$. This gives a smooth decreasing $s(E)$ from $25/16$ to $36/25$. Substitution yields

$$
 P(E,L_c,r)=r(r-s)^2[(E^2-1)(r+2s)+2].
$$

Here $X>0$ throughout the exterior since it is positive for large $r$ and cannot vanish where $P\ge0$. Thus $\ell(E,r)\ge L_c$, with equality only at $s$.

There are no other stationary points of $\ell$. If $\ell_r(E,r_0)=0$, then for $L=\ell(E,r_0)$ the polynomial

$$
 Q(r)=P/r=(E^2-1)r^3+2r^2+[a^2(E^2-1)-L^2]r+2(L-aE)^2
$$

has a double zero at $r_0$. Since $Q''>0$ on $r>0$, this gives $P\ge0$ on the entire exterior. Again $X>0$ there, so at $r=s$ we have $L\le\ell(E,s)=L_c$. This forces $r_0=s$. Consequently

$$
 \operatorname{sign}\ell_r(E,r)=\operatorname{sign}(r-s(E)).
 \tag{1}
$$

## 2. A potential for inward motion

The velocity hyperboloid has a useful family of functions of unit gradient norm. For a fixed spacelike vector $Z$ of norm $W$, take $\operatorname{arsinh}((Z\cdot U)/W)$. Indeed the tangent projection $Z+(Z\cdot U)U$ has squared norm $W^2+(Z\cdot U)^2$. We choose a different $Z$ at each radius so that the radial derivative of the resulting potential vanishes at zero radial speed.

Define

$$
 \begin{aligned}
 A&=r^{3/2}-a,\qquad \alpha=a+r^{3/2}g,\qquad
 Z=-A\partial_t+\partial_\phi,\qquad Y=Z\cdot U=AE+L,\\
 W^2&=Z\cdot Z=3r^2-r^3+2ar^{3/2}>0,\qquad W>0,\\
 B(E,L,r)&=\operatorname{arsinh}(Y/W)+F(r),\qquad
 F'(r)=-\frac{A'D}{W^2}.
 \end{aligned}
$$

Choose the additive constant by $B(1,L_c(1),s(1))=0$. The metric gives

$$
 \alpha^2-D^2=gW^2,\qquad WW'=A'\alpha,\qquad
 B_r=\frac{A'}{W^2}
 \left(\frac{EW^2-\alpha Y}{\sqrt{W^2+Y^2}}-D\right),
 \tag{2}
$$

where $B_r$ holds $E,L$ fixed. At $L=\ell$, write $Y_*=AE+\ell$. Then

$$
 Y_*=\frac{\alpha E-Db}{g},\qquad
 \sqrt{W^2+Y_*^2}=\frac{\alpha b-DE}{g},\qquad
 EW^2-\alpha Y_*=D\sqrt{W^2+Y_*^2}.
$$

The square root has the indicated sign since $\alpha>D>0$ and $b>E$. This proves $B_r(E,\ell,r)=0$. Moreover

$$
 \partial_L B_r=-\frac{WW'+A'EY}{(W^2+Y^2)^{3/2}}<0
$$

throughout $0<L\le\ell$, since $A,A',\alpha,E,Y$ are positive. Thus **$B_r\ge0$ on the entire relevant domain**. It follows that $B$ is nonincreasing on each inward coast.

## 3. Outward motion and the switching rule

Define $H(E,r)=B(E,\ell(E,r),r)$. Differentiating the expressions at $Y_*$ and using $B_r(E,\ell,r)=0$ gives

$$
 H_E=\frac{1}{b(E,r)},\qquad
 H_r=\frac{\ell_r(E,r)}{\sqrt{W^2+Y_*^2}}.
$$

By (1), $H$ has its minimum at $s(E)$. At that minimum its total derivative with respect to $E$ is $1/b(E,s(E))$, so normalization gives

$$
 H(E,r)\ge H(E,s(E))=I(E).
$$

Also $B_L>0$, giving $B(E,L,r)\le H(E,r)$, with equality at every zero of the radial velocity.

The following function uses the sign of the radial velocity. Set $\Phi=I(E)$ at $r\ge2$. In the ergoregion use

$$
 \Phi=
 \begin{cases}
 B(E,L,r) & U^r<0,\quad r<s(E),\\
 \min\{B(E,L,r),I(E)\} & U^r<0,\quad r\ge s(E),\\
 H(E,r) & U^r\ge0,\quad r<s(E),\\
 I(E) & U^r\ge0,\quad r\ge s(E).
 \end{cases}
 \tag{3}
$$

At $r=s(E)$ the inward branches match because $B\le H=I$. The outward branches match by $H=I$. At $U^r=0$ we have $B=H\ge I$, so the two radial directions also match.

**Free flight.** On an inward coast $B$ cannot increase, and taking its minimum with the constant $I$ preserves that property. On an outward coast below $s(E)$ one has $H_r<0$. Above $s(E)$ the outward value is constant. The matches just proved cover all turns and constant-radius segments. At an inward crossing of $r=2$ the potential can only drop, since the inner value near the crossing is at most $I$. At an outward crossing it equals $I$ on both sides. At a tangency to $r=2$ from below the approach is outward, so the value already equals $I$ and the ensuing inward branch can only drop. For a tangency from above it is constant. The radial equation $\dot r^2=P/r^4$ with strictly convex $Q$ allows only isolated simple turns or constant motion at a double root on finite segments. Hence $\Phi$ is nonincreasing along every coast.

**Impulse.** Work at fixed $r$ on the future unit hyperboloid. The gradient norm of $B$ is one by construction. The gradient norm of $E=-\partial_t\cdot U$ is $b(E,r)$ by the same tangent projection. Thus $H$ has velocity gradient norm one, and $I$ has gradient norm

$$
 \frac{b(E,r)}{b(E,s(E))}\le1\qquad (r\ge s(E)).
$$

To apply the local bounds over a finite impulse of cost $d$, join the velocities by the unit-speed hyperbolic geodesic

$$
 U(t)=\frac{\sinh(d-t)U+\sinh t\,\widetilde U}{\sinh d},\qquad 0\le t\le d .
$$

This interpolation keeps $L>0$. It keeps $E$ between the endpoints because $E'(0)=(\widetilde E-E\cosh d)/\sinh d>0$ and $E''(t)=E(t)>0$. Thus $r=s(E(t))$ occurs at most once. The radial component changes sign at most once by the interpolation formula, or is identically zero. On each resulting interval the applicable functions in (3) are 1-Lipschitz along the geodesic, as is the minimum of two such functions. The matching values in (3) therefore imply

$$
 \Phi_{\rm after}-\Phi_{\rm before}\le d .
$$

## 4. The global bound

Start and end at points with $r>2$ on the specified incoming and escaping legs. The endpoint values of $\Phi$ are $0$ and $I(T)$. Summing the coast and impulse inequalities gives

$$
 I(T)\le\sum_j d_j=\log(m_{\rm in}/m_{\rm out}).
$$

This includes every admissible number and arrangement of intervening turns, without a bound on the flight times.

## 5. Matching upper bound

For completeness we give the argument of [Zhang and Cui, §§3–5](https://github.com/DelicateNorman/kerr-photon-rocket/blob/4556832cf3b731e4f3cef3cf25331296ecfad53c/proof.tex). On the velocity hyperboloid use the signed rapidity $\eta$ in the plane perpendicular to the spacelike $\partial_t$, measured from the future unit direction of zero radial speed in that plane. Projecting $U$ into that plane gives a vector of norm squared $-b^2/g$ with radial component $V/(rD)$. Consequently

$$
 \sinh\eta=\frac{\sqrt g\,V}{rDb},\qquad
 \cosh d=\frac{b(E,r)b(J,r)\cosh(\eta-\widetilde\eta)-EJ}{g}
$$

for two energies $E<J$. At equal angles the distance is $d_0=\int_E^J du/b(u,r)$.

Partition $[1,T]$ uniformly into $n$ intervals of length $h$. For each consecutive pair $E,J$ place its impulse at $R=(s(E)+s(J))/2$. First use the inward critical velocities on both sides for the local cost calculation. By the factorization of $P$,

$$
 \sinh\eta(E,r)=-|r-s(E)|
 \frac{\sqrt{g[(E^2-1)(r+2s(E))+2]}}{\sqrt r\,D\,b(E,r)}.
$$

The multiplier of the absolute value has bounded first derivatives on the compact energy and radius rectangle. At $R$ the offsets have equal magnitude $O(h)$, hence the angle difference is $O(h^2)$. It follows that $\cosh d-\cosh d_0=O(h^4)$ and $d-d_0=O(h^3)$ since $d_0\ge c h$ for some $c>0$. Midpoint quadrature and $R=s((E+J)/2)+O(h^2)$ give $d_0=I(J)-I(E)+O(h^3)$. Uniform positivity of $1/u-1/b(u,r)$ on this rectangle gives $d<\log(J/E)$ for all sufficiently large $n$.

For each such fixed $n$ replace $L_c$ on all legs except the last by $L_c-\delta$, and on the last by $L_c+\delta$. For small $\delta>0$ these inward states exist at the designated radii. All intervening descending coasts have $L<\ell$ and strictly positive $P$ throughout the corresponding closed intervals, hence take finite proper time. On the initial leg $Q=2r^2-L^2r+2(L-a)^2$ has negative discriminant for $L$ just below $5/2$, allowing arrival from infinity. On the last leg $P(T,L,s(T))<0$ by $P_L<0$ at the critical point, while $P$ at the last impulse remains positive. Strict convexity of $Q$ gives a simple outer zero between these radii, followed by escape after the inward leg turns. Positivity of $X$ persists along all allowed branches by continuity. There is no prescribed endpoint azimuth or time.

By continuity we may take $\delta$ small enough that all strict exhaust inequalities persist and the total cost changes by at most $h^2$. Choosing the mass ratio $e^{-d}$ produces a null pulse, future directed because its time component in the old rest frame is $m(1-e^{-d}\cosh d)>0$. To see that it falls through the horizon, put $q=L_\gamma/E_\gamma-a$. The future condition and the null radial inequality imply $aq-r^2\ge Dq>0$, thus $q\ge r^2/(a-D)$. The latter radius function is strictly increasing from the horizon to $2$. The null radial polynomial divided by $E_\gamma^2$ is $(aq-r^2)^2-D^2q^2$. It has only a simple outer turn on this branch and is strictly positive all the way inward from that turn to and including the horizon. Thus even an initially outgoing pulse reaches the future horizon in finite affine parameter.

Summation gives $C_n\le I(T)+O(nh^3+h^2)=I(T)+O(n^{-2})$, proving the asserted infimum.

## Scope and references

The conclusion concerns the specified equatorial, fixed-background, impulsive photon model. It does not require attaining the infimum with finitely many impulses. [Zhang and Cui](https://github.com/DelicateNorman/kerr-photon-rocket/tree/4556832cf3b731e4f3cef3cf25331296ecfad53c) supplied the candidate, critical-orbit identities and approximating trajectories. [A. T. Le, §VIII.4](https://arxiv.org/html/2601.19616v3#S8.SS4) studies allocation along a fixed worldline and explicitly leaves the global steering problem open. [G. Compère, Y. Liu and J. Long](https://arxiv.org/abs/2106.03141) give broader background on Kerr radial motion. The lower bound above uses only the metric and the stipulated impulse and orbit constraints.

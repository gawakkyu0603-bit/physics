# A finite diagram for isolated active-nematic bands

**Yohtaro Soga** (Independent researcher)

## 1. Results

Consider [PC-91041, proposed by Xinglang Zhang and Zhiqing Cui in #9310](https://github.com/OpenRSI-Foundation/physics-commons/issues/9310). Write
$$
 R=1/\sqrt8,\quad c=3/20,\quad q=(x,y),\quad r=|q|,\quad
 s=(-y-4cxy,x+c-4cy^2),\quad d=1+2|s|^2 .
$$
At activity $a>0$ count solutions on $t\ge0$ of
$$
 q''=(8r^2-1)q-a ys/d,\quad q(0)=(b,0),\quad q'(0)=(0,v)
$$
with $b>0$, $y(t)>0$ for $t>0$, $r\le1/2$ and $(q,q')\to((-R,0),0)$. The count $N(a)$ uses distinct $(b,v)$. Necessarily $v>0$ by the scalar linear equation for $y$ along any orbit.

[Zhang and Cui, §§4–10](https://github.com/DelicateNorman/nematic-bands/blob/d8a084bc0d19776c0db8fd305c4d4862682008ff/proof.md) give two profiles at all sufficiently small positive activities and exclude $a\ge84$. We use their small-activity result for the conclusions concerning the weak end. [Zhenlu Cui](https://arxiv.org/abs/2612.13780) studies the physical setting. The finite-cell fold estimates reported by the proposers motivate the question but play no role in the proof.

**Partial theorem.**

1. The solution set in $(a,b,v)$ is proper over $a>0$. On any compact positive activity interval the tails approach the prescribed state uniformly. The polar angle about $(-c,0)$ increases strictly for every admissible band.
2. Each $N(a)$ is finite. There are only finitely many exceptional activities. On every intervening interval the profiles form finitely many separate analytic graphs over activity, with **even** total count. In particular $N$ is uniformly bounded.
3. The two weak-activity branches are connected through admissible profiles. They lie in one component whose activity projection is $(0,A]$ for some $A>0$. Every other component is compact. There are finitely many, possibly none.
4. $N(a)=0$ for $a\ge7/2$. This last estimate uses a small rational certificate.

We do not prove that the only change is a single fold or rule out other components. The main issue for a finite diagram is possible escape of solutions in the infinite tail, even when their center data converge.

## 2. A shifted torque

For a shift $h$ define
$$
 W_h=(x+h)y'-yx',\quad
 Q_h=(x+h)(x+c)+(1-4ch)y^2,\quad
 H_h=h(1-8r^2)+aQ_h/d .
$$
Then $W_h'=-yH_h$. The unshifted torque can have the wrong sign in part of the allowed disk. We show $H_c$ has a uniform positive lower bound along all profiles with activity in any fixed compact interval $I\subset(0,\infty)$.

Indeed $d\le D=1+2(1/2+c)^2$, since $s=(-y,x)+c(e_2-4yq)$ and $|e_2-4yq|\le1$. At a maximum of $r>R$, using $q\cdot s=cy(1-4r^2)$,
$$
 8r^2-1\le ac(1-4r^2)y^2/(r^2 d)\le 3a/40 .
$$
The maximum exists if the radius ever exceeds $R$, and even reflection of $x$ and odd reflection of $y$ allow the same argument at zero. This gives the bound everywhere and excludes equality $r=1/2$ by the first inequality. For $r\ge R$ we have
$$
 Q_c-(r-c)^2=(x+r)(2c-4c^2(r-x))\ge0,\qquad
 H_c\ge a((R-c)^2/D-3c/40)>0 .
$$
For $r\le R$ both terms of $H_c$ are nonnegative and cannot vanish simultaneously. Compactness of this smaller disk and $I$ gives the claim. Thus $W_c$ decreases strictly to zero, so the shifted angle runs strictly from zero to $\pi$. In particular $x=-c$ occurs exactly once. For some $m_I>0$,
$$
 m_I\int_0^\infty y\,dt\le (b+c)v . \tag{1}
$$

## 3. Compactness

On $I$, $q''$ is bounded, hence so is $q'$ by unit differences. The equation gives smooth local subsequential convergence, including on translates going out the tail. We first record an exclusion for limits with $y\equiv0$.

Such limits satisfy $x''=(8x^2-1)x$. On the entire line $|x|\le R$ by taking a translated maximum of $|x|$ and testing its second derivative if it exceeds $R$. Limits at the center extend by reflection. By conservation of $x'^2/2+x^2/2-2x^4$ the only choices are constants $0,\pm R$, a periodic oscillation about zero, or a heteroclinic joining $\pm R$ in one direction or the other. Indeed the potential increases strictly in $|x|$ from zero to $R$; the turning points below the barrier are simple except at zero, and the barrier level yields the monotone connections and equilibria.

Divide each approximating $y$ by the norm of its initial position and derivative in the translated coordinates. The resulting nonzero limit is strictly positive in the interior (on the positive half-line for a center limit) and satisfies
$$
 w''+Vw=0,\qquad V=1-8x^2+\frac{a(x+c)}{1+2(x+c)^2}
$$
at the limiting activity. Thus $\int V\phi^2\le\int|\phi'|^2$ for compactly supported interior tests by integrating the square $w^2((\phi/w)')^2$. A strictly positive limiting potential at either infinite end is impossible by long plateau tests. So is a periodic potential of positive mean. A periodic oscillation has $x$ changing sign after half a period. The last term has positive mean because $z/(1+2z^2)$ is odd and strictly increasing on $[-R-c,R+c]$. This excludes all entire cases except $x=-R$. At the center $x'(0)=0$ precludes a heteroclinic, and $b\ge0$ excludes $-R$. Hence a center limit cannot have $v=0$.

For translates with $t_n\to\infty$, $y$ in the entire limit is integrable by (1) and nonnegative. It goes to zero at both ends by uniform continuity, and $y'$ goes to zero by bounded second derivative. Thus $W_c$ has zero limits at both ends, and $W_c'\le-m_I y$ forces $y\equiv0$. The preceding exclusion now gives the prescribed equilibrium. This proves uniform tail convergence by contradiction.

Every convergent center subsequence therefore gives a limit with the required tail, $v>0$ and strictly positive interior $y$ by uniqueness. It cannot have $b=0$. In that case $x''=(8r^2-1+4acy^2/d)x+ay^2/d$ gives $x>0$ immediately to the right ($x^{(4)}(0)=2av^2/d(0)$). As long as $x\ge0$, $W_0'=-ay(r^2+cx)/d<0$, starting at zero. A first subsequent zero of $x$ would give $W_0=-yx'\ge0$. This contradicts the tail. The solution set over $I$ is consequently compact.
## 4. One real analytic shooting coordinate

Fix a compact activity interval with positive lower end. We may enlarge it slightly while doing the construction. Near $(-R,0)$ the local stable manifold is an analytic graph of velocities over positions, also analytic in $a$. Its tangent graph is
$$
 (x',y')=(-\sqrt2(x+R),-\mu y),\qquad
 \mu=\sqrt{a(R-c)/(1+2(R-c)^2)} .
$$

Here are details justifying analyticity without requiring nonresonance. Diagonalize the linearized system into decaying and growing variables $u,z$ with rates $-B,B$, $B=\mathrm{diag}(\sqrt2,\mu)$. For the quadratic-order analytic remainders $f,g$ the integral equations are
$$
 u(t)=e^{-Bt}u_0+\int_0^t e^{-B(t-s)}f(u,z)\,ds,\qquad
 z(t)=-\int_t^\infty e^{B(t-s)}g(u,z)\,ds .
$$
In small complex neighborhoods of the activity interval the real parts of the rates have a positive lower bound. On a sufficiently small uniform ball of bounded continuous paths the map is contractive and preserves the ball for small $u_0$, since the integral kernels have bounded masses and the nonlinear Lipschitz constants tend to zero. Iteration from zero preserves decay at infinity and gives analytic dependence by locally uniform convergence. Every sufficiently small bounded forward orbit obeys these equations by variation of constants. At time zero projection onto positions has invertible linearization on the decaying space. This gives the graph, uniformly near the equilibrium. Reflection $y\mapsto-y$ and uniqueness give $y'=y(-\mu+O(|x+R|+|y|))$ on it. In particular positive small tail values decrease strictly and keep their sign.

By uniform tail convergence choose a common time after which all profiles are in the graph neighborhood, small enough to stay in the decay regime. At this time $y$ has a positive minimum by compactness if profiles exist. Choose a still smaller fixed $\eta>0$. Every profile crosses $y=\eta$ exactly once after this time, transversally. The coordinate $u_*=x$ at this late crossing, together with $a$, embeds the compact solution set continuously in a plane. Indeed equal coordinates give identical states on the graph. Going backwards, the first zero of $y$ recovers the center by strict positivity.

At each such image point start nearby graph states with $y=\eta$, integrate backwards to that first zero, and take the residual $G(a,u_*)=x'$ there. This is analytic by finite-time analytic dependence and $v>0$ at the zero. Positivity on the intervening arc persists by transversality and compactness; strict size and center inequalities persist too. On the forward tail, positivity follows from the graph equation, using sufficiently small initial states. The late crossing remains after the chosen common time by continuity. Consequently the image is locally **exactly** the zero set of $G$, subject to the activity interval. These coordinates also recover the center data analytically.

For fixed $a$ the compact fiber in the real $u_*$ line must be finite. At an accumulation point the analytic residual vanishes on an interval in that line. Thus the set of accumulation points would itself be open, as well as closed and bounded. This is impossible for a nonempty set.

## 5. Parity and continuation

We detail the local curve argument since individual shooting zeros need not be simple. Near any solution translate coordinates to $(s,z)=(a-a_0,u_*-u_{*,0})$. The function $G(0,z)$ has an isolated zero. On a small complex circle about zero with no other zeros inside or on it, the number of interior zeros with multiplicity stays constant for small complex $s$. Their power sums, given by contour integrals of $z^j G_z/G$ divided by $2\pi i$, depend holomorphically on $s$. Newton's identities give a monic polynomial in $z$ with exactly these roots. Its coefficients are real for real $s$.

Over the field of meromorphic germs in $s$ with real Laurent coefficients, divide this polynomial by its monic greatest common divisor with its $z$ derivative. The resulting square-free polynomial has some degree $m$ and nonzero discriminant. For sufficiently small $0<|s|$ the distinct root sets coincide and the new polynomial has simple roots. Indeed it divides the original and the original divides a power of it over the field, so one only avoids poles of finitely many coefficients and zeros of the discriminant. All roots tend to zero. On each punctured real side the real roots form separate analytic graphs by ordering and the implicit function theorem. Their number on **each** side is congruent to $m$ modulo two by complex conjugation. Thus the number of incident half-edges at the point is even, including the possibility of an isolated vertex.

These neighborhoods cover the full fiber at $a_0$ with disjoint small coordinate windows. Properness ensures no other solutions nearby in activity. Hence every activity has a neighborhood whose two punctured sides have only ordinary analytic graphs. On a compact interval only finitely many exceptional levels can occur, by finite subcover. Between them the graphs continue by ordering in the same late section and by compactness on closed subintervals. The preceding local description joins the graphs to their endpoints, giving a finite graph, allowing isolated vertices.

Truncate below at a sufficiently small positive activity inside the two-branch range of Zhang and Cui, choosing an ordinary level. Their §§7–9 give distinct continuous branches down to arbitrarily small positive activity, separated by their center limits. On this open weak end the graphs are also analytic locally for positive activity. Indeed on the high branch the stable sheet is parametrized by the incoming slow curve and its strong stable fiber. At zero perturbation its tangent in the fiber varies the radial speed with nonzero derivative (slope $-\sqrt2$ against radius), and the base angle varies the angle transversally to the center constraint $\theta=0$. Thus $(\theta,p)$, with $p=r'$, has invertible differential on that sheet for small perturbation in the proposers' scaled coordinates. On the low branch their matching equations (6) have invertible shooting Jacobian. At each fixed small positive activity these smooth stable patches are also local analytic stable sheets by finite-time transport from the tail graph. In fact, near either reference orbit one takes a sufficiently long fixed flight into the small tail chart. The nearby base points on the incoming curve then stay close to the saddle, and the tracking estimate of Zhang and Cui, §§6–9, keeps the nearby fibers in the chart. Their two-dimensional patch is consequently open in the transported stable surface. Transversality then gives analytic dependence locally. Alternatively only continuity and the constant count two are needed for the graph and parity conclusions.

Truncate above at an activity with no profiles or profiles beyond it (§6). Only the two bottom points have odd degree, each one. The handshaking lemma places them in the same component. Projection of this component, reinstating the weak end, gives the interval $(0,A]$. Each other component is compact. Across every interior vertex level the counts immediately below and above have the same parity by the local calculation. This proves the claimed even counts off the exceptional levels. In particular the connecting path must turn in activity somewhere, but this reasoning does not force a unique turning point.
## 6. A global activity cutoff

Use the following sign inequalities (rational verification below).
* If $a\ge8$, $x\ge0$, then $H_c>c+3x$ on the allowed disk.
* For $7/2\le a\le8$ put $h=27/100$. With $8r^2\le1+3a/40$,
$$
 H_h>
 \begin{cases}
 (9/25)(x+h)+273/1000,&x\ge0,\\
 (63/50)(x+h),&-h\le x\le0.
 \end{cases} \tag{2}
$$
For a test frequency $p>0$ set $T=\pi/(2p)$. The function
$$
 F=W_h\sin(pt)-p(x+h)y\cos(pt)
$$
satisfies $F(0)=0$, $F(T)=W_h(T)$ and
$$
 \frac{F'}{y\sin(pt)}=p^2(x+h)-H_h-2p x'\cot(pt)
 \quad(0<t<T). \tag{3}
$$

**Large activities.** For $a\ge8$ take $h=c$, $p=1$. As in the proposers' §10, $x''+x\ge0$ while $x\ge0$. In particular $(x'\cos t+x\sin t)'\ge0$ up to $\pi/2$ or a first zero. Thus $x\ge b\cos t$ up to $\pi/2$, and $-x'\cot t\le x$ there. The first sign inequality makes (3) negative, contradicting $W_c(T)>0$.

**Remaining cutoff range.** For $7/2\le a\le8$ take $h=27/100$, $p=3/5$, so $T=5\pi/6$. Write $\tau$ for the first hit of $x=-h$, which exists by the far field. Then $W_h(\tau)=-yx'\ge0$, and (2) gives $W_h>0$ before $\tau$.

For $-h\le x<0$ we have $x''>0$. This is immediate when $r\le R$. Otherwise
$$
 x''\ge a\left[(1/8-h^2)(1-4ch)/D-3h/40\right]>0 .
$$
For $x\ge0$, $x''\ge (8x^2-1)x\ge-1/(3\sqrt6)>-273/2000$. Also, on each decreasing arc in $x\ge0$ starting at rest, $x'^2/2+x^2/2-2x^4$ is nonincreasing and starts at most $1/32$. Hence downward crossings of zero have $x'\ge-1/4$: a strictly negative velocity there traces back to rest in $x>0$, possibly at time zero. The same velocity bound holds throughout $-h\le x<0$ before $\tau$ by convexity there. Thus whenever $x<0$ before or at the first hit,
$$
 x\ge-(t-\pi/2)/4.
$$
Since $\pi/12<h$, $\tau>T$.

For $x\ge0$ in $(0,T)$, $-x'\le(273/2000)t$ by the preceding acceleration bounds, so $-2p x'\cot(pt)\le273/1000$. For $x<0$ we have $T-t\le4(x+h)$ and $0\le p(T-t)\le\pi/5$. Therefore
$$
 -2p x'\cot(pt)\le (p/2)\tan(p(T-t))
 \le (5p^2/8)(T-t)\le(9/10)(x+h)
$$
using $\cos(\pi/5)>4/5$. In both cases (2) makes (3) strictly negative. Again $F(T)>0$ is impossible.

**Rational verification.** The accompanying check.py certifies the signs. In the first case it suffices to take $a=8$, since $Q_c\ge0$. For (2) use activity slabs $[7/2,4]$ and $[4,8]$, inflating the disk to the bound from the right endpoint. Check both endpoints by affinity in $a$. In variables $x$ and $z=y^2$, on rectangles of fixed sign of $x$ use
$$
 d=1+2[(x+c)^2+(1-8c^2+16c^2r^2)z] .
$$
Discard rectangles entirely beyond the radius bound and trim the upper $z$ endpoint by subtracting the minimum $x^2$ from the squared radius bound. Bound $Q_h$ below by interval multiplication and use the upper bound on $d$ if that numerator bound is nonnegative, the lower otherwise. Use the maximum permitted $r^2$ on the rectangle for the negative radial term. Compare with the right endpoint bound for each target and bisect if necessary. All sign tests terminate at depth at most 12. No trajectory is discretized.

## Scope and assistance

All statements concern spatial profiles. No assumption on monotonicity of the original angle or on temporal stability is used. The remaining questions include the number of components, the precise exceptional levels and the counts there. OpenAI Codex assisted with the search, derivation, drafting, verification and independent adversarial review.

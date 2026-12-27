# A negative second term for LTB reconstruction at the distance maximum

**Yohtaro Soga** (Independent researcher)

## 1. Result

For [PC-91053, proposed by Xinglang Zhang and Zhiqing Cui in #9305](https://github.com/OpenRSI-Foundation/physics-commons/issues/9305), my answer is
$$
 F(\delta)=C\delta^{1/3}
 -\frac{C^{4/3}}{6 H_c}\,R\,M_0\,\delta^{4/9}+o(\delta^{4/9}). \tag{1}
$$
Both factors $R,M_0$ are strictly positive. Sections 2 and 3 specify them by a single linear initial value problem with reference coefficients and two elementary integrals over the known contact profile.

I use the full class in the question. This is smooth expanding zero-$\Lambda$ Lemaître–Tolman–Bondi dust near the central past light cone with the required strict positivity, regular center and no common bang-time constraint. In $y=\log(1+z)$, write
$$
 c=2\log(3/2),\quad y_0=c/2,\quad
 u=H_*=e^{3y/2},\quad v=2(e^{y/2}-1),\quad d=D_*=v/u .
$$
The cone extends through $2c$ and we match Einstein–de Sitter through a neighborhood of $[0,y_0]$. The expansion perturbation $h=H/u-1$ satisfies $|h|\le1/2$, $|h'|\le1$. The metric factor and transverse velocity satisfy $1/2\le\omega\le2$, $U=\mathcal R_t\le4$. The distance and same-source drift errors $E=D-d$, $J=Z-(e^y-u)$ are each bounded in absolute value by $\delta$. We maximize $\|h\|_\infty$.

I rely on [Zhang and Cui, *How stable is the reconstruction of radial expansion?*](https://github.com/DelicateNorman/ltb-drift-stability/blob/6e982ce5a6a9b182b216e126db9641fd34d384be/proof.tex), denoted ZC, for their cone equations, leading theorem, localization, algebraic profile and two supporting tests. In particular
$$
 \alpha=3/2,\quad\gamma=2/3,\quad H_c=u(c)=27/8,\quad
 d_0=T/(2H_c)=C^{-3}.
$$
ZC §9 already suggests the exponent. The new point is to optimize the incoming mode at that precision, then compute and realize the resulting displacement of the local contacts. Setting the drift error to zero would generally change the coefficient.

## 2. The observer side

Use $q=1-v$, $B_*=1+v$, $Q=HD'=\omega-U$, $B=\omega+U$, $k=Z'-Z$. ZC §1 gives
$$
 B'=B+Dk,\qquad Q'=-Q+Dk+(QB-1)/(DH),\qquad k_*=-u/2.
$$
Put $X=B-B_*-DJ$, $w=Q-q-DJ$. On $y_0\le y<c$ set $r=c-y$ and
$$
 \lambda=1/v+v/q,\quad K=vu/q,\quad G(y)=\exp\left(-\int_{y_0}^y\lambda\right),
 \qquad g=\lim_{y\uparrow c}r^\gamma/G(y)>0 .
$$
Indeed $\lambda=\gamma/r+O(1)$. Define
$$
 X_0'=X_0+u/2+q/u,\qquad X_0(y_0)=0,
$$
$$
 M_0=g\left[K(y_0)+
 \int_{y_0}^c G\left(-u/2-(q^2+v^2)/(qu)+(q/v)X_0\right)dy\right]. \tag{2}
$$
This integral converges. Its bracket is strictly positive. With $r_0=c-y_0<0.41$, one has $1.35r\le q\le1.5r$ by concavity in $r$, $u>1.8$, and $\lambda=1/v-1+1/q\ge\gamma/r$. Hence $G\le(r/r_0)^\gamma$. The negative contribution in absolute value, using $q^2+v^2\le1$, is at most
$$
 \frac{H_c r_0}{2(1+\gamma)}+\frac1{1.35\cdot1.8\gamma}<1.04,
 \qquad K(y_0)>1.4 .
$$

**Uniform incoming estimate.** Let $A=\|h\|_\infty$ and consider a sequence with $\delta/A^3\to d_0$. At $Y=c+A a$ for any fixed $a<0$, and either sign $\xi=\pm1$, we claim
$$
 \xi w(Y)+K(Y)(\xi E(Y)+\delta)
 \ \ge\ \frac{\delta}{G(Y)}[M_0/g+o(1)]. \tag{3}
$$
The use of $\xi$ permits either sign at the peak. By ZC §§2–3, on $[y_0,Y]$ we have $X=O(\delta)$, $w=O(\delta/r)$, $D'-d'=O(A)$. In this range
$$
 X'=X-u E/2-(q/u)J+O(A\delta),
$$
$$
 w'=\lambda w-K E'+(u/2)E+(q^2+v^2)J/(qu)+(q/v)X+O(A\delta/r^2). \tag{4}
$$
In detail, $X'=X+k_*E-D'J$ exactly. To obtain the second line start with $w'=-w-(2D+D')J+k_*E+(QB-1)/(DH)+v^2/(du)$. Split its last two fractions as
$$
 \frac{B(w+DJ)+q(X+DJ)}{DH}
 +\frac{v^2E}{Ddu}+\frac{v^2}{Du}\frac h{1+h},
 \qquad
 \frac h{1+h}=\frac{(w+DJ)/(1+h)-uE'}q .
$$
Replacing coefficients by reference values gives the stated error, including $O(\delta |E'|/r)$ on the derivative term. No bound on $J'$ occurs.

Multiply (4) by $G$, integrate, and add $G(Y)K(Y)E(Y)$. Integration by parts is legitimate with zero matching data. The integrated remainder is $O(A\delta r(Y)^{\gamma-1})=o(\delta)$, including the smaller error from $X$. After substituting the integral for $X$, the coefficients of $E,J$ inside the integral against $G(y)dy$ are
$$
 \begin{aligned}
 L_E&=K'-\lambda K+u/2-(u/2)I
     =u(1/2+2vq)/q^2-(u/2)I,\\
 L_J&=(q^2+v^2)/(qu)-(q/u)I,\\
 I(y)&=\int_y^Y \frac{G(z)}{G(y)}e^{z-y}\frac{q(z)}{v(z)}\,dz .
 \end{aligned}
$$
Both are positive since $I\le(e^{r_0}-1)q(y_0)/v(y_0)<0.62$. Thus their joint minimum in the relaxed data box uses $\xi E=\xi J=-\delta$. Evaluating these constant inputs in the integrated expression and adding $G(Y)K(Y)\delta$ gives exactly $\delta$ times the bracket in (2) with endpoint $Y$. This proves (3). The term $K(y_0)$ accounts for the initial change from zero data. A shrinking smooth ramp will cost only $o(\delta)$ in this integrated comparison because both kernels are bounded at $y_0$.

## 3. Sensitivity at the peak

Use the five contact parameters $(s,d_{\rm p},\ell,m,b)$ of ZC §6, approximately
$$
 (-0.37735,0.53919,-1.50283,-0.25050,1.02881).
$$
Here $d_{\rm p}$ denotes the positive depth, $t=s-1-d_{\rm p}$, $a=t-d_{\rm p}$. For clarity, the unperturbed profile starts at $a$ with $P=W=f=0$, solves
$$
 W'=f,\qquad P'=W+\alpha x f \tag{5}
$$
in the scaled variable $x$, and has successive slopes $f'=-1,+1,-1$ with turns at $t,s$, ending at $b$. Thus $f(s)=1$. The stationary points of $P$ are $\ell,m,b$ with heights $T,0,T$. The certified local root and profile inequalities are those of ZC §§6 and 10.

Set
$$
 \theta=(b-m)/(b-\ell),\quad
 \rho=\frac{b-m}{-(a+t)/4-m},\quad L=b-m+\rho(m-a).
$$
For $g_\sigma(x)=1-|x-\sigma|$, define the ZC §7 tests
$$
 \begin{aligned}
 \mathcal A(\sigma)&=\int_\ell^b K_A g_\sigma,\qquad
 \mathcal B(\sigma)=\int_a^t (-x)K_B(x)\,dx+\int_t^b K_B g_\sigma,\\
 K_A(x)&=\begin{cases}-\theta(\ell+x/2)&\ell<x<m,\\
 (1-\theta)(b+x/2)&m<x<b,\end{cases}\\
 K_B(x)&=\begin{cases}b-m+\rho(m+x/2)&a<x<m,\\ b+x/2&m<x<b.\end{cases}
 \end{aligned}
$$
Put $A_1=\mathcal A'(s)$, $B_1=\mathcal B'(s)$. These are integrals of the respective kernels over the tent intervals against $\operatorname{sgn}(x-s)$. Both tests have value $T$ at $s$. Their concavity and the strict endpoint bounds in ZC §7 imply $A_1<0<B_1$. Define
$$
 R=\frac{-A_1}{B_1-A_1}\,L |a|^{-\gamma} . \tag{6}
$$

Let $\epsilon=A^{1/3}$, $S=2 H_c\delta/A^3$. We prove
$$
 S\ \ge\ T+R\,d_0 M_0\,\epsilon+o(\epsilon) \tag{7}
$$
on all sequences with $S\to T$. For $x=(y-c)/A$, scale
$$
 W=\xi w/A^2,\qquad f=\xi h/A,\qquad P=H_c(\xi E+\delta)/A^3,
$$
with sign chosen at an absolute peak $\sigma$ so $f(\sigma)=1$. Then $\sigma\to s$ by ZC §§3, 6–8, $0\le P\le S$, and (5) holds up to uniform additive $O(A)$ errors on bounded intervals by the cone equations and ZC §2. Since $K(c+Aa)=H_c\gamma/(A|a|)+O(1)$, (3) gives
$$
 W(a)\ge\gamma P(a)/a+|a|^{-\gamma} d_0 M_0\epsilon+o(\epsilon).
$$
The chord $\theta P(\ell)+(1-\theta)P(b)-P(m)$ is bounded above by $S$ and equals $\int_\ell^b K_A f+O(A)$. The other combination satisfies
$$
 S\ge P(b)-(1-\rho)P(m)
 =\rho P(a)+L W(a)+\int_a^b K_B f+O(A).
$$
Use $K_A\ge0$, $K_B\ge0$ on $[t,b]$, and $f\ge g_\sigma$. On $[a,t]$, $K_B$ is increasing of mean zero, while $f+x$ is nondecreasing. Also $\rho+\gamma L/a>0$. This gives
$$
 S\ge\mathcal A(\sigma)-O(A),\qquad
 S\ge\mathcal B(\sigma)+ L |a|^{-\gamma}d_0M_0\epsilon+o(\epsilon).
$$
It suffices to handle $S\le T+O(\epsilon)$, since any violation of (7) has this property along a subsequence. The strict slopes first force $\sigma-s=O(\epsilon)$. Taking the weighted average with weights $B_1/(B_1-A_1)$ and $-A_1/(B_1-A_1)$ cancels the linear displacement, proving (7).

## 4. Realizing the two tests simultaneously

For small $\mu\ge0$, take incoming $P=0$, $W=\mu|x|^{-\gamma}$ and $f=W'$ up to a moving point $a'$. Use the same three slopes from $a'$ through a peak $s'$ of height one. The first turn is
$$
 t'=(a'+s'-1+f(a'))/2 .
$$
Use the last descending line through the stationary point $b'$ of $P$ near $b$. The stationary points $\ell',m',b'$ vary smoothly with $(a',s',\mu)$ by simplicity at the original profile. Extend by $P=P(b')$, $W=W(b')(b'/x)^\gamma$, $f=W'$ to the right. This is continuous in $f$ by stationarity. Write
$$
 S'=P(b'),\qquad e=P(m'),\qquad j=P(\ell')-P(b').
$$
These primes label perturbed quantities. To first order at the original profile,
$$
 \begin{aligned}
 dS'+\theta\,dj-de&=A_1\,ds',\\
 dS'-(1-\rho)\,de&=B_1\,ds'+L |a|^{-\gamma}d\mu .
 \end{aligned} \tag{8}
$$
Indeed, evaluation shifts at stationary points contribute zero to first order, so one may use the old tests with fixed endpoints. On $[\ell,b]$ the profile is the shifted tent except for a possible short interval caused by the shift of $b'$. On $[a,t]$ the change from the old descending line is constant except near the shifted endpoints. On $[t,b]$ use the shifted tent, again up to short endpoint intervals. Each such exception has width and pointwise discrepancy of first order, hence contributes only quadratically. The initial values have $dP(a)=0$ and $dW(a)=|a|^{-\gamma}d\mu$ by continuity of $f$ at the moving start and zero initial unperturbed slope of $P$. The zero mean on $[a,t]$ removes the constant change there. These observations prove (8).

The Jacobian of $(e,j)$ in $(a',s')$ is invertible. In its kernel at $d\mu=0$, (8) forces $ds'=0$. Varying only $a'$ changes $f$ at rate one on $(a,t)$ and zero elsewhere before $m$, giving
$$
 \partial_{a'}e=\int_a^t(m+x/2)\,dx<0 .
$$
Thus by the implicit function theorem we can impose $e=j=0$ smoothly, and (8) yields
$$
 S'=T+R\mu+O(\mu^2).
$$
Throughout, $0\le P\le S'$. Indeed the first descending piece starts at zero derivative of $P$, with positive second derivative there and positive derivative at the first turn, and its derivative is concave. The next two pieces retain their simple extrema and signs by continuity. The outgoing tail retains strict slope slack in $f$ by ZC §6, and the incoming tail has slope $O(\mu)$. Thus the perturbed $f$ is globally 1-Lipschitz, with absolute maximum one.

## 5. Recovery on a smooth physical cone

Now $A$ is a small design parameter. Set $\epsilon=A^{1/3}$, $\mu=d_0 M_0\epsilon$ and
$$
 \Delta=A^3 S'/(2H_c).
$$
Take positive peak orientation. We realize a peak at least $A(1-o(\epsilon))$ using data errors at most $\Delta+o(A^3\epsilon)$.

**Incoming segment.** Prescribe $E=J=-\Delta\,\chi((y-y_0)/A)$, where the smooth nondecreasing step $\chi$ is zero through 1 and one from 2 on. Solve the cone equations using
$$
 k=k_*+J'-J,\qquad h=(w+DJ-uE')/(q+uE')
$$
to $x=-4$, where $x=(y-c)/A$. This enforces the assigned distance exactly. The denominator is comparable to $r$ since $|E'|=O(A^2)$ and its support stays away from $c$.

Here are continuation details so no admissibility is assumed in using the transport estimate. We have $X=O(\Delta)$ directly. Bootstrap $|h|\le A$, starting from zero. The exact split preceding (4) gives
$$
 |w'-\lambda w+K E'|\le K_0(\Delta/r+A|w|/r)
$$
for an absolute constant $K_0$ on this segment, since $D'=d'+E'$ and $K|E'|$ is confined to the ramp. After multiplying by $G$ the ramp contributes $O(\Delta)$, $\int G/r$ is bounded, and $\int A/r=O(A|\log A|)$. Hence $w=O(\Delta r^{-\gamma})$. Thus
$$
 |h|=O(A^2+\Delta r^{-1-\gamma})=o(A),\qquad
 |h'|=O(A+\Delta r^{-2-\gamma})=O(\epsilon),
$$
using $E'',J''=O(A)$ and the equation for $w$. This closes the bootstrap. Formula (4) and its integration now apply with the same remainder bound. The step loses $O(A\Delta)$ in the integrated kernels compared with constant negative inputs. Consequently at $x=-4$,
$$
 w/A^2= \mu\,4^{-\gamma}+o(\epsilon),\qquad
 H_c(E+\Delta)/A^3=0 .
$$
Indeed the endpoint term in (3) vanishes, and the comparison there is an equality to the indicated precision. This derivation used only the just-proved incoming estimates and $\Delta/A^3\to d_0$.

**Local matching.** Retain $J=-\Delta$ throughout the rest of the cone. Smooth the profile $f$ of §4 by convolution with a smooth nonnegative unit-mass kernel supported in $[-A,A]$ in $x$, obtaining $\bar f$. This changes values by at most $A$, preserves the Lipschitz bound and changes first derivatives by $O(A)$ on the two smooth switch intervals below. Use $h=A\bar f$ on $[-3,3]$ in $x$. On $[-4,-3]$ switch smoothly from $h=(w+DJ)/q$ to $A\bar f$, and on $[3,4]$ switch back to the same feedback, each by fixed smooth convex weights constant near the endpoints. Continue with feedback thereafter.

On the fixed interval $[-4,4]$, write $\widehat W=w/A^2$, $\widehat P=H_c(E+\Delta)/A^3$, $\widehat f=h/A$. The scaled equations are
$$
 \widehat W'=\widehat f+O(A),\qquad
 \widehat P'=\widehat W+\alpha x\widehat f+O(A).
$$
Here $X=O(A^3)$ by its equation for bounded scaled states. The remainders are uniform on bounded sets and feedback there is $-\widehat W/(\alpha x)+O(A)$ on either switch, with smooth coefficients and bounded derivatives in the scaled equations since $|x|\ge3$. The target profile solves the limiting system with both switches exactly because its tails have constant $P$. Integrating the difference and applying Gronwall from $-4$ gives uniform errors $o(\epsilon)$ in both states and the control, closing the bounded-set restriction by continuity. The control derivatives on the switches differ from the target by $o(\epsilon)$ as well, by differentiating the feedback there. Thus $|h'|\le1$ everywhere so far by strict switch slack and the convolution bound. The peak loss relative to $A$ is at most $A$ in scaled units.

**Right tail and realization.** Feedback gives $E'=0$ identically. For $r=y-c\ge4A$ we have $E,J,X=O(A^3)$, using $D'=d'$ in the equation for $X$. Under a small fixed bound on $|h|$, the exact cone equations give
$$
 w'=\left(-1+B/(DH)+v^2/(DHq)\right)w+O(A^3/r).
$$
The coefficient is $\le -1/(2r)+O(1)$ by $\gamma>1/2$ and smallness of the fixed bound. Therefore
$$
 |w|=O(A^2(4A/r)^{1/2}+A^3),\qquad
 |h'|=O((A/r)^{5/2}+A^3/r^2).
$$
Here the feedback gives $h=O(A)$, closing continuation. These estimates control the slope for $r/A$ sufficiently large. On any remaining fixed scaled interval beyond 4 the equations converge as on the switches, with first derivatives of the feedback converging to those of the strictly slack tail. This supplies the derivative constraint on the entire window.

Finally $k-k_*=O(A^2)$ and $D,B,Q,H$ are uniformly close to their reference values off the matched center. The realization argument of ZC §1 applies with this perturbed $k$. In particular the mass derivative $\omega[(1-QB)/H-D^2 k]$ remains strictly positive on the compact segment from $y_0$ on. The shell energy equation initialized on the cone gives the required positive derivatives and smooth extension to a neighborhood. The drift is the prescribed one since its first-order equation and central data agree. The metric and velocity bounds retain slack. This proves the claimed smooth recovery, including both data errors.

## 6. Inversion

Inequality (7) gives
$$
 \delta\ge d_0 A^3\left(1+\frac{R M_0}{2H_c}A^{1/3}
 +o(A^{1/3})\right)
$$
on sequences approaching the leading bound. Recovery gives the reverse cost estimate to this order. For an upper bound take models within $o(\delta^{4/9})$ of the supremum and use the ZC leading theorem. For a lower bound choose $A$ by equality with the displayed coefficient increased by any fixed positive number and the remainder omitted, then send that increase to zero. Expanding the inverse gives (1).

OpenAI Codex assisted with derivation, literature screening, drafting, numerical checks and independent review. The numerical diagnostics are unnecessary for the sign and the exact integral expression.

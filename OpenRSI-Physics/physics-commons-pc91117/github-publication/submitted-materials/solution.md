# A freely bending neck has a single onset of a cylindrical sleeve

We use the notation and admissible class of [PC-91117, Issue 9834](https://github.com/OpenRSI-Foundation/physics-commons/issues/9834). Write
$$
 V(u)=\frac14(1-u^2)^2,\quad g(u)=\sqrt{2V(u)}=\frac{1-u^2}{\sqrt2},\qquad
 K=\frac{4\log 2-1}{6}.
$$

**Result.** Both parts of the proposed phase diagram hold. At each positive waist radius $a$ and stiffness $\kappa$ the global minimizer is unique, up to the irrelevant choice of height origin. At every finite $a$ and every $\kappa\ge K$ its initial angular derivative is strictly positive. For $0<\kappa<K$ there is exactly one critical radius $a_c$. The initial angular derivative is strictly positive below $a_c$, and the sleeve has positive length above $a_c$. At $a_c$ both the initial derivative and the sleeve length vanish.

The [proposers' note by Zhang and Cui](https://github.com/DelicateNorman/membrane-sleeve/blob/688e33cfb566bdd72997f938273eac84ad0c3d87/proof.md) proves existence, derives the release criterion, and supplies the small- and large-radius results. Their all-radius exclusion bound is $\kappa\ge1/4+K/2$. Below we recall their necessary facts, derive the sharp comparison in Section 2, and use convexity in inverse variables in Section 3. Sections 4–10 prove that each crossing has the same orientation. The calculation uses a linearized system at a critical solution, with an exact integer certificate for one comparison inequality in Section 8.

## 1. Preliminaries and the release condition

Use conformal time $dt=ds/r$ and dots for its derivatives. This variable covers the entire half-line because $a\le r\le a+s$. Conversely,
$$
 X(t)=\int_0^t\sin\theta(y)\,dy,\qquad r(t)=a e^{X(t)},\qquad
 s(t)=\int_0^t r(y)\,dy
$$
gives the arclength representation. With $d=\dot\theta$ the half-energy plus $\kappa$ is
$$
 \mathcal F+\kappa=
 \int_0^\infty\left[\frac{\kappa}2(d^2+\cos^2\theta)
                  +\frac12\dot u^2+r^2V(u)\right]dt. \tag{1}
$$
The boundary term is fixed by the prescribed angles.

For completeness, the arguments of Sections 3–6 of the note can be summarized as follows.

* The solution of $\dot\theta=\cos\theta$ with a composition reaching one in finite time is a finite trial. Equation (1) bounds both derivatives in $L^2$. A subsequence of a minimizing sequence converges locally uniformly and weakly in local $H^1$. Lower semicontinuity and Fatou apply. Global square-root continuity and integrability of $\cos^2\theta$ and $V(u)$ force the endpoint limits. This proves existence.
* Extend $V$ evenly and set it to zero outside $[-1,1]$. Taking absolute values and truncating at one never increases the functional. Compact variations for this extension give $\ddot u=r^2 V'(u)$. ODE uniqueness excludes internal contacts with zero or one, so $\ddot u<0$ for $t>0$ and $\dot u>0$ everywhere at finite times.
* The angle is nondecreasing. An inversion at $b<c$ can be removed by pairing points of $[0,b+c]$ reflected about its midpoint and putting the smaller angle first in each pair. This preserves the derivative and angle terms in (1), as well as both endpoint values. Every prefix integral of $\sin\theta$ weakly decreases, with a strict decrease on some interval by continuity. Keeping $u(t)$ fixed strictly lowers the potential term. This excludes the inversion.
* Write $t_e=\max\{t:\theta(t)=0\}$, so $\ell=a t_e$. On the positive interval the angle equation is
$$
 \kappa\dot d=\cos\theta\,(Q-\kappa\sin\theta),\qquad
 Q(t)=\int_t^\infty r^2g(u)^2\,dy. \tag{2}
$$
Indeed differentiating $X$ and applying Fubini gives $Q\cos\theta$ as the potential derivative. Compact variations are legitimate by the bounded change of $X$ and finiteness of (1). Reflection of a varied angle above $\pi/2$ preserves (1), so the equation holds also at a possible upper contact. ODE uniqueness there precludes such a contact. On the positive interval $d>0$, since at an interior zero the nonnegative $d$ has $\dot d=0$ and then $\kappa\ddot d=\cos\theta\,\dot Q<0$. The right limit of $d$ at $t_e$ exists by (2). At $t_e>0$ it is zero since a positive jump would give a negative atom in the first variation against nonnegative angle tests.
* On $t>t_e$ one has
$$
 \frac{d}{dt}\frac{\cos\theta-d}{r}
 =-\frac{Q\cos\theta}{\kappa r}.
$$
The quotient tends to zero by monotonicity and $d\in L^2$, $r\to\infty$. Hence $0\le d\le\cos\theta$ and
$$
 J(t):=\int_t^\infty \frac{a\cos\theta}{r}Q\,dy
 \quad\text{satisfies}\quad
 J(t_e)=\kappa(1-d(t_e+)). \tag{3}
$$
Since $Q>0$ and $\cos\theta>0$, $J$ is strictly decreasing. In particular $\ell>0$ is equivalent to $J(0)>\kappa$. At equality the sleeve vanishes and $d(0+)=0$.

## 2. A comparison at fixed composition

Let $p=u_s$ and $A=\dot u=rp$. In arclength
$$
 p_s=V'(u)-\frac{r_s}r p,\qquad
 \left(\frac{p^2}2-V(u)\right)_s=-\frac{r_s}r p^2 .
$$
The positive decreasing $p$ has limit zero since its integral is one. Thus $p\ge g(u)$. The conformal velocity $A$ also decreases to zero. We may use the composition $u\in(0,1)$ as coordinate.

The useful ratio is $D=Q/A$. Define
$$
 b(u)=-\frac{g'(u)}{g(u)}=\frac{2u}{1-u^2},\qquad
 \alpha(u)=\frac{g(u)^2}{p^2}\le1.
$$
Here and throughout this section primes denote derivatives in $u$. Since $\dot Q=-r^2g^2$ and $\dot A=b\dot Q$, we have $A\ge b(u)Q$ by integration to infinity and monotonicity of $b$. In particular $D\to0$ at $u=1$. Dividing by $A$ to change variable gives
$$
 D'=-\alpha(1-bD). \tag{4}
$$
The planar comparison is
$$
 D_0(u)=\frac{\int_u^1g(w)\,dw}{g(u)}
 =\frac{(1-u)(2+u)}{3(1+u)},\qquad
 D_0'=-(1-bD_0)<0 .
$$
Indeed $bD_0=2u(2+u)/(3(1+u)^2)<1$. Subtracting (4) and integrating towards the terminal endpoint yields
$$
 D_0(u)-D(u)=
 \int_u^1 (1-\alpha(y))(1-b(y)D_0(y))
 \exp\left(-\int_u^y b(w)\alpha(w)\,dw\right)dy\ge0. \tag{5}
$$
The boundary term vanishes because both ratios tend to zero and the exponential is at most one.

Now (3) at the waist gives the strict comparison
$$
 J(0)=\int_0^1 \frac{a\cos\theta}r D(u)\,du
 <\int_0^1 D_0(u)\,du
 =\frac{4\log2-1}{6}=K. \tag{6}
$$
Strictness holds already because the geometric factor is less than one throughout the free interval, where $D_0>0$. This proves part 1, including the borderline, with $d(0+)>1-K/\kappa$ for $\kappa\ge K$. It uses no large-radius limit.

## 3. Joint convexity after inverting both fields

Put $v=\sin\theta$. For $0<v<1$ let $\tau(v)$ be the time at which this value of $v$ is reached, and let $T(y)$ be the analogous time for the composition $y\in(0,1)$. Both inverses are strictly increasing with positive derivatives on the open interval. They extend at the lower endpoint by $\tau(0)=t_e$, $T(0)=0$, and diverge at the upper endpoint. A constant segment of the angle at the waist is therefore allowed in this description.

Layer integration gives
$$
 X(t)=\int_0^1(t-\tau(v))_+\,dv.
$$
Since $1-\sin^2\theta=\int_{\sin\theta}^1 2v\,dv$, the bending part of (1) becomes
$$
 \frac{\kappa}2\int_0^1\frac{dv}{(1-v^2)\tau'(v)}
 +\kappa\int_0^1 v\,\tau(v)\,dv .
$$
The composition kinetic term is $\frac12\int_0^1dy/T'(y)$. Finally $f(y)=-V'(y)=y(1-y^2)>0$ on $(0,1)$ gives the potential as
$$
 a^2\int_0^1 f(y)\,\mathcal P(T(y),\tau)\,dy
$$
with
$$
 \begin{aligned}
 \mathcal P(T,\tau)&=\int_0^T e^{2X(t)}\,dt\\
 &=T+\int_0^\infty\left[
 \exp\left(2\int_0^1(T-z-\tau(v))_+\,dv\right)-1\right]dz . \tag{7}
 \end{aligned}
$$
The second line follows by subtracting one from the integrand, putting $z=T-t$ and using $\tau\ge0$ to extend by zero. All layer integrations use nonnegative integrands.

The positive part of an affine function is convex, and the exponential is convex and increasing. Thus (7) is jointly convex in $T,\tau$. The other terms are convex, with strict convexity in the two derivatives separately. Given two putative minimizers, interpolate their inverse functions linearly. The interpolants have the same endpoint properties with a nonnegative interpolated release time. Their inverses on the positive portions are locally smooth with positive derivative. Continuing the angle by zero through the release gives admissible locally absolutely continuous functions. Indeed the inverse energy formulas on open intervals and convexity bound the squared derivatives up to both finite starting endpoints. Integrating the derivatives up to these endpoints by Cauchy–Schwarz and continuity proves absolute continuity there. The reconstructed arclength is admissible by Section 1. Convexity therefore compares genuine competitors.

Equality of both derivative terms at a midpoint forces the two $T$ functions to agree by $T(0)=0$, and the two $\tau$ functions to differ at most by a constant. If this constant is positive, choose $y$ near one with $T(y)$ larger than both release times. For a positive measure of $z>0$, the inner integrals in (7) then differ strictly. Strict convexity of the exponential gives strict inequality in the potential, a contradiction. Reversing the two functions rules out a negative constant. This proves uniqueness.

## 4. Continuity and the remaining crossing question

On compact positive parameter ranges the existence argument is uniform. A limiting minimizer is identified by the same lower semicontinuity and by testing the minimizer at the limit parameters in (1) for every nearby pair. For a fixed competitor only the positive coefficients $\kappa$ and $a^2$ change. Uniqueness gives convergence locally uniformly of both fields. Equality of the limiting energy and the sum of lower bounds for its nonnegative parts implies convergence of the potential integral separately. Hence the tails $Q(t)$ converge uniformly, by local uniform convergence and uniform control of the integrated tails.

For convergence of (3), use
$$
 X(t)\ge t-\int_0^\infty\cos^2\theta\,dy
$$
from $1-\sin\theta\le\cos^2\theta$. The right-hand integral is bounded uniformly, so the integrands in $J$ have a common integrable exponential majorant. Thus $J$ converges uniformly on the half-line. The initial derivative is $(1-J(0)/\kappa)_+$, and the sleeve time is zero when $J(0)\le\kappa$ and otherwise the unique root of $J(t_e)=\kappa$. Strict decrease and continuity give continuity of both, including at equality. The same holds for $\ell=a t_e$.

For each fixed $0<\kappa<K$ we recover the endpoint signs of Zhang and Cui as follows.

* For small $a$ use their zero-bending trial $r=a\cosh t$ and $u=\min(1,t/L)$ with $L=\tfrac12\log(1/a)$. Its energy is at most $1/(2L)+a^2\int_0^L\cosh^2 t\,dt/4=o(1)$. Thus $Q(0)\le2\mathcal F\to0$ on the minimizer and (1) bounds $\int\cos^2\theta\,dt$ uniformly. The lower bound on $X(t)$ above then gives $J(0)\to0$.
* For large $a$, integration of the arclength identity in Section 2 and monotonicity of $p$ give $0\le p^2-g^2\le 2p(1-u)/a$. Thus $\alpha\to1$ at fixed $u<1$. By (5) and dominated convergence, $D\to D_0$. At fixed $u<1$ the arclength is bounded by $\int_0^u dy/g(y)$, so $r/a\to1$ and $\theta\to0$ by $0\le\theta_s\le1/a$. Applying dominated convergence in (6) gives $J(0)\to K$.

Consequently the zero set of $J(0)-\kappa$ is nonempty, closed and bounded away from both endpoints. At every boundary point between the sleeve and no-sleeve regions, $\ell=d(0+)=0$.

The remaining task is to prove that every zero of $J(0)-\kappa$ is crossed in the same direction. The next sections do this by considering variations at a zero. An exact finite inequality in Section 8 is part of the proof.

## 5. Data on a critical free solution

Fix a zero, so $t_e=d(0)=0$. Use the following notation in conformal time. To avoid conflicting symbols we write $x=\log r$ and now use $X$ for a squared velocity. The letter $P$ below denotes a rate.
$$
 \begin{gathered}
 v=\sin\theta,\quad c=\cos\theta,\quad S=c^2,\quad F=d/c,\quad
 P=\dot v=c d=SF,\quad B=\kappa d^2,\\
 A=\dot u,\quad X=A^2,\qquad q=r^2g(u)^2=-\dot Q.
 \end{gathered}
$$
Dots always denote derivatives in conformal time. The first integral is
$$
 X=q+\kappa S(1-F^2)+2vQ. \tag{8}
$$
Indeed $\dot X=-2Ab(u)q$, $\dot q=2vq+\dot X$, and (2) gives constancy of the difference. All terms go to zero since $A\downarrow0$, $d\le c\to0$, $Q\to0$ and $q\le X$. The same identity holds on any free part after shifting its starting time to zero.

Since $d>0$ and $d\to0$, (2) also gives
$$
 d^2=2\int_0^v Q(w)/\kappa\,dw-v^2,\qquad
 \int_0^1 Q(w)/\kappa\,dw=\tfrac12, \tag{9}
$$
where $Q$ in these two integrals is expressed as a function of $v$. Monotonicity of $Q$ yields
$$
 v(1-v)\le d^2\le 2\beta v,\qquad \beta=Q(0)/\kappa .
$$
In particular $F\ge\sqrt{v/(1+v)}$. Also $F\le1$ by Section 1. At the starting endpoint $d(t)=\beta t+O(t^2)$ and $v(t)=\beta t^2/2+O(t^3)$.

We will use the following ranges for $0<t<\infty$, with
$$
 \sigma=\sqrt v,\qquad h=\sigma/F,\qquad j=q/Q .
$$
Always $\sigma\le h\le\sqrt{1+\sigma^2}$.

| Range | Additional lower bound on $h$ | Lower bound $j_*$ on $j$ |
|---|---:|---:|
| $\beta\le4$ | $17/50$ | $0$ |
| $4\le\beta\le24$ | $1/8$ | $1/2$ |
| $\beta\ge24$ | $0$ | $4$ |

The bounds on $h$ follow from $h^2\ge S/(2\beta)$ when $\sigma$ is smaller than the stated bound. Here are details for $j$. Put $G(u)=\int_u^1 g(y)\,dy$. Then $g(u)^2/G(u)\ge1$ on $[0,1)$, since the ratio is $3(1+u)^2/(\sqrt2(2+u))$. From a given point in arclength, $r$ increases by at most the additional arclength and $u_s\ge g(u)$. Consequently
$$
 Q\le rG(u)+\int_u^1 G(y)/g(y)\,dy\le(r+1)G(u),\qquad
 j\ge r^2/(r+1). \tag{10}
$$
The first inequality follows by writing $Q=\int_s^\infty r(z)g(u(z))^2\,dz$, substituting $u(z)$ and using $z-s\le\int_{u(s)}^{u(z)}dy/g(y)$. The last bound on the integral uses $G/g\le g$.

For $\beta\ge4$ one has $a\ge\beta/4$. To see this, $\dot d\le\beta$, so $v(t)\le\beta t^2/2$ and $q(t)\le q(0)\exp(\beta t^3/3)$. The identity
$$
 \dot F=Q/\kappa-v(1-F^2)
$$
then gives
$$
 1\ge F(2/\beta)\ge 2-\frac{2j(0)}{\beta}\exp(8/(3\beta^2))-\frac{4}{3\beta^2}.
$$
Thus $j(0)\ge3\beta/8$ using $\exp(-z)\ge1-z$. On the other hand $Q(0)=\int_0^1 r^2g^2/A\,du\ge4a^2/(15A(0))$, and by (8),
$$
 A(0)^2=q(0)(1+1/(\beta j(0)))\le(7/6)q(0).
$$
Combining $A(0)\ge 8j(0)/15$ with $q(0)=a^2/2$ gives $a\ge2j(0)/3$. Now (10) proves the two positive lower bounds in the table.

## 6. Linearized equations and a quadratic form

Consider a solution of the linearized free equations along the critical solution. Denote variations by $\delta$ and assume they also satisfy the linearization of (8). We will only need fields with $\delta\theta(0)=0$ and with the boundedness properties proved in Section 9. Introduce variations at fixed levels of the angle and composition by setting
$$
 z=-\delta\theta/d,\quad w=-\delta u/A,\quad U=\dot z,\quad W=\dot w,\quad
 R=\delta x+v w,\quad Y=z-w .
$$
These definitions are used for $t>0$. At zero, $z$ extends smoothly because its numerator vanishes and $d$ has a simple zero. Define the two states $y=(R,Y)^t$ and two further quantities $\lambda=(\lambda_1,\lambda_2)^t$ by
$$
 \lambda_1=\delta Q-q w,\qquad \lambda_2=-B U .
$$
Then
$$
 \begin{aligned}
 \dot R&=-P Y+vW,&\qquad\dot Y&=U-W,\\
 \dot\lambda_1&=-2qR-q W,&
 \dot\lambda_2&=P(\lambda_1-qY),\\
 BU&=-\lambda_2,&
 XW&=-qR-v\lambda_1+\lambda_2 . \tag{11}
 \end{aligned}
$$
The state equations use $\delta\dot x=c\,\delta\theta$. Differentiating $\dot Q=-q$ gives the first equation for $\dot\lambda$. To obtain the second, differentiate (2) in the variation and in time, and use $\delta\theta=-d z$. The result is $\kappa(d^2\dot z)^{\cdot}=-P(\delta Q-q z)$. For the last identity in (11), use the variation $\delta+w\,d/dt$ in (8). It sends $X,q,v,d,Q$ respectively to $-2XW,2qR,-P Y,-\dot d Y-d U,\lambda_1$. The terms proportional to $Y$ cancel by (2).

These equations have the identity
$$
 -(\lambda^t y)^{\cdot}=
 BU^2+XW^2+2q R W+2qR^2+qP Y^2. \tag{12}
$$
The right side is positive definite for $t>0$, since $0<q\le X$. The mixed term $2q R W$ is essential.

To control the sign of the initial angular response, we will exhibit a symmetric matrix
$$
 M(t)=\begin{pmatrix}m&-l\\-l&n\end{pmatrix}
$$
such that the bounded fields of interest satisfy $\lambda=M y$. The differential equation for invariance of this relation under (11) is
$$
\begin{aligned}
 -\dot m&=2q-l^2/B-(q+vm+l)^2/X,\\
 -\dot l&=Pm-ln/B-(q+vm+l)(vl+n)/X,\\
 -\dot n&=qP+2Pl-n^2/B-(vl+n)^2/X. \tag{13}
\end{aligned}
$$
This follows by differentiating $My$ in (11). Equivalently, the right side in matrix coordinates is the quadratic form in $R,Y$ obtained by minimizing the right side of (12) plus $2(My)^t\dot y$ over $U,W$, using the state equations in (11).

## 7. Lower and upper matrices

Write $\mathcal R(M)$ for the right side of $-\dot M=\mathcal R(M)$ in (13), including the minus sign for the off-diagonal entry. A lower matrix has $\dot M+\mathcal R(M)\ge0$ in the order of quadratic forms. An upper matrix has the reverse inequality. Comparison holds backwards on every compact subinterval of $t>0$. Indeed, for two matrices the difference of the two quadratic Riccati right sides is the derivative at their average applied to their difference $D$. That derivative is of the form $C^tD+DC$, since the quadratic term is $-MGM$ for a symmetric $G$ and the linear term is a sum of a matrix product and its transpose. Positivity is preserved backwards by variation of constants, or by evaluating the difference on vectors obeying $\dot y=Cy$. The same argument applies to continuous piecewise smooth bounds.

A lower matrix is
$$
 \underline M=\operatorname{diag}(m_0,0),\qquad
 m_0=\nu Q,\qquad \nu=\frac{q}{X-vQ}.
$$
Indeed $0<\nu<1$ by (8), and $q+vm_0=\nu X$. Its residual on $(R,Y)$ is
$$
 qP\left(Y-\frac{m_0}q R\right)^2+
 2(1-\nu)\nu X(1-b(u)Q/A)R^2. \tag{14}
$$
To check, use $\dot q=2vq+\dot X$ and $\dot X=-2Ab(u)q$ in
$\dot m_0+2q-(q+vm_0)^2/X-Pm_0^2/q$.
The residual is positive definite by (5) and $bD_0<1$.

An upper matrix has the form
$$
 \overline M=\operatorname{diag}(Q/\rho,PQ) \tag{15}
$$
with $0<\rho<1$ a piecewise affine function of $\sigma=\sqrt v$ from Section 8. For clarity put
$$
 L=\frac{v(1+F^2)}{S F^2}=\frac{h^2+v}{S},\qquad
 H=X/Q,\qquad j=q/Q.
$$
Here $H\le j+2$, since $X-q=2\int_t^\infty v q\,dy\le 2Q$, by differentiating $X-q$. The lower right entry of $\dot{\overline M}+\mathcal R(\overline M)$ is
$$
 -(PQ)^2(1/X+L/Q)<0,
$$
using $\dot P/P=Q/(\kappa F)-v(1+F^2)/F$. The off-diagonal entry is $-P Q/\rho+(q+vQ/\rho)P Q/X$. Completing the square, the upper matrix inequality is equivalent to
$$
 \dot\rho\ \ge\
 j\rho(2\rho-1)+
 \frac{H-2(\rho j+v)-L(\rho j+v)^2}{1+LH}. \tag{16}
$$
For example, after completing the square the last fraction is
$-(\rho j+v)^2/H+[1-(\rho j+v)/H]^2/(1/H+L)$.

For any real $k$ the fraction in (16) is at most
$$
 (1-k)^2/L+H k^2-2k(\rho j+v),
$$
as is seen by minimizing this quadratic in $k$. Thus, if $(k-\rho)^2\le\rho(1-\rho)$, the right side of (16) is bounded by
$$
 (1-k)^2/L+2k(k-v)+j_*\big[(k-\rho)^2-\rho(1-\rho)\big]. \tag{17}
$$
Here the last term uses $j\ge j_*$ and the nonpositive bracket. The verification in Section 8 supplies such a $k$ and proves (16) for every relevant point.

For any terminal time $T>0$, solve (13) backwards from $\underline M(T)$. Comparison traps the solution between the two matrices and gives continuation to every positive earlier time. Taking a sequence $T\to\infty$ and using local compactness of these bounded solutions gives a solution of (13) throughout $(0,\infty)$ with
$$
 \underline M\le M\le\overline M .
$$
In fact $m>m_0$ throughout by the strict residual in (14) and the same comparison on a slightly longer interval. For the finite-terminal solutions the second line of (13) gives
$$
 -\dot l
 = Pm-(q+vm)n/X
 -\left[n/B+\{v(q+vm+l)+n\}/X\right]l. \tag{18}
$$
The source is at least $P(1-vQ/X)(m-m_0)>0$ before the terminal time. Starting from zero gives $l>0$ by the scalar integrating factor. The limit has $l\ge0$, and applying the same argument on a slightly longer interval again gives $l>0$.

Near $t=0$, $m$ is bounded, $0\le n\le PQ=O(t)$, and $l$ is bounded. The coefficient in square brackets in (18) is at most $1/t+O(1)$ because $n/B\le Q/(\kappa F)$ and $F=\beta t+O(t^2)$. Keeping just the propagated positive value at a fixed small time and using the nonnegative source proves
$$
 l(t)\ge c_1 t,\qquad 0\le n(t)\le c_2 t \tag{19}
$$
near zero, with positive constants depending on the critical solution.

## 8. Exact comparison certificate

The only computer-assisted step is the bound (16). Run `python -B check.py` with Python 3.10 or later. No package installation is needed. The three entries of `CASES` give, in the order of Section 5, the lower bound on $h$ in millionths, $2j_*$, the initial value of $\rho$ in millionths, and successive nonnegative increments of $\rho$ in millionths across panels $[i/100,(i+1)/100]$. Missing increments are zero. Interpolate affinely. Each increment divided by $10^4$ is the panel slope. The checker verifies $0<\rho<1$ and covers all panels.

Since $\dot\sigma=S/(2h)$, the inequality tested on each box is
$$
 \left[\frac{d\rho}{d\sigma}-\frac{2h(1-k)^2}{h^2+\sigma^2}\right](1-\sigma^4)
 \ \ge\ 2h\left[2k(k-\sigma^2)+j_*\big((k-\rho)^2-\rho(1-\rho)\big)\right].
 \tag{20}
$$
This is precisely dominance of (17). The box coordinates use the integer denominator $10^6\,2^{28}$. The range $\sigma\le h\le\sqrt{1+\sigma^2}$ lies below $3/2$. Only boxes disjoint from the allowed range are skipped, and the lower $h$ endpoint may be raised to the lower $\sigma$ endpoint. Affine endpoint evaluation encloses $\rho$ by rounding outwards. A single $k\in[0,1]$ is used on each accepted box. The quadratic bracket is convex in $\rho$, so testing its two endpoints suffices to obtain its upper bound and verify its sign. The midpoint formula only suggests $k$.

In (20) the subtracted fraction is largest at the lower endpoints used in the test, since $h/(h^2+\sigma^2)$ decreases in $\sigma$ and decreases in $h$ for $h\ge\sigma$. When $k=1$ that fraction is identically zero for the required $\sigma>0$. The factor $1-\sigma^4$ is bounded on the appropriate side according to the sign of the first bracket. For the right side use the lower $\sigma$ endpoint, the upper bound on the quadratic bracket, and the appropriate $h$ endpoint for the resulting sign. All these comparisons are by integer multiplication. Failed boxes are bisected with a common endpoint or raise an error at the depth limit.

| Case | Terminal $\rho$ | Leaves including exclusions | Maximum depth |
|---|---:|---:|---:|
| 1 | 0.871651 | 855 | 7 |
| 2 | 0.900689 | 1086 | 9 |
| 3 | 0.678641 | 342 | 7 |

## 9. Obtaining the linearized fields without assuming smooth dependence

Fix $\kappa$ and a radius $a_*$ with $J(0)=\kappa$. Consider any sequence of distinct radii tending to $a_*$, with their minimizers. Shift each solution in conformal time so its free interval starts at zero. The new initial data satisfy
$$
 x(0)=\log a,\qquad \theta(0)=0,\qquad
 u(0)=\eta\ge0,\qquad d(0)=\delta_0\ge0,\qquad
 \eta\delta_0=0 .
$$
Here $\eta>0$ exactly for a sleeve. At the reference solution both $\eta$ and $\delta_0$ are zero. Section 4 gives convergence of the release times to zero, the fields locally uniformly, and the initial data for $(x,\theta,d,u,A,Q)$ to those at $a_*$. For $A(0)$ this follows from (8), positivity and convergence of $d(0)$ on the shifted intervals.

Let $\varepsilon$ be the Euclidean distance between the shifted initial six-vector and the reference initial data. It is positive and tends to zero. Pass to a subsequence on which the normalized difference of the six-vectors converges to a unit vector. The free system is a smooth first-order ODE in the six variables, using $\dot x=v$, $\dot\theta=d$, $\dot u=A$, $\dot A=r^2V'(u)$ and (2). Hence the differences of the solutions divided by $\varepsilon$ converge on every compact time interval, with their derivatives, to a solution of its linearization. This follows also by integrating the linear equations for the differences with coefficients averaged along the joining segments. The limiting field satisfies the linearization of (8).

We need a bound on this field at infinity. We supply the details because compact-time convergence alone would permit spurious growing modes. Uniformly for all the shifted solutions, $c_3 e^t\le r(t)\le c_4 e^t$ by Section 4. Since $u_s\ge g(u)$ and the starting composition is nonnegative,
$$
 0<1-u(t)\le C\exp(-\gamma e^t)
$$
for fixed positive constants. Thus $q,Q$ have the same type of decay, decreasing $\gamma$ if necessary. The angles are uniformly close to $\pi/2$ on a sufficiently late tail by local convergence and monotonicity. In fact $c=\cos\theta$ decays at least exponentially there. For $b_*=\pi/2-\theta$ we have $\ddot b_*=\sin b_*(v-Q/\kappa)\ge b_*/2$ on such a tail. Comparison with a decreasing exponential uses $b_*(\infty)=0$.

For the normalized differences before taking limits, write $H,\Theta,D_u,D_Q$ for those of $x,\theta,u,Q$. Each is bounded on the half-line for each fixed pair, using the common bounds on $x-t$ and the fields. On $t\ge T$ with $T$ sufficiently large, denote the supremum norm on that tail by $\|\cdot\|$. We have
$$
\begin{aligned}
 \|H\|&\le |H(T)|+o_T(1)\|\Theta\|,\\
 \|D_Q\|&\le o_T(1)(\|H\|+\|D_u\|),\\
 \|\Theta\|&\le |\Theta(T)|+C\|D_Q\|,\\
 \|D_u\|&\le |D_u(T)|+o_T(1)\|H\| .
\end{aligned} \tag{21}
$$
The small constants tend to zero uniformly. For the first estimate, differentiate $x$ and use the integrable tail bound for $\cos\theta$ between the two angles. For the second, integrate the difference of $q$ using the bounds on $e^{2x}$, $g(u)$ and $g'(u)$ between solutions. For the third, the derivative with respect to $\theta$ of $c(Q/\kappa-v)$ is $v^2-c^2-vQ/\kappa\ge1/2$ on this tail. Thus the normalized angle difference satisfies a scalar equation with positive zeroth-order coefficient when written with leading term $-\partial_t^2$, and forcing bounded by $C|D_Q|$. For the fourth, $V''(u)\ge1$ there. The corresponding coefficient is at least $c_3^2 e^{2t}$, while the source from varying $x$ is at most $C e^{2t}\exp(-\gamma e^t)|H|$. Comparing against constants gives both estimates since the two normalized differences of fields vanish at infinity. These comparisons can be made at any positive interior maximum exceeding the proposed bound and likewise for a negative minimum.

Take $T$ fixed large enough to absorb the small terms in (21). Compact-time convergence bounds the endpoint terms. We obtain bounded limiting fields $\delta x,\delta\theta,\delta u,\delta Q$ on the whole tail. Moreover $\delta Q$ decays as $O(\exp(-\gamma' e^t))$ by the second estimate with the explicit tail integral. The limiting $\delta\theta,\delta u$ tend to zero. For example apply the last two scalar comparisons on $[T_1,\infty)$ before taking limits with a barrier consisting of the absolute boundary difference at $T_1$ times $e^{-(t-T_1)/2}$ plus the supremum of the forcing divided by its positive coefficient on that tail. The latter term tends to zero as $T_1\to\infty$ uniformly by the established bounds. Boundedness of $\delta\dot\theta$ follows from boundedness of $\delta\theta$ and its second derivative on the tail.

Finally $w=-\delta u/A$ stays bounded. With $L_*=-\partial_t^2+r^2V''(u)$, differentiation in time and in the variation gives
$$
 L_* A=-2r^2 V'(u)v,\qquad L_*\delta u=-2r^2V'(u)\delta x.
$$
Since $v\ge1/2$ eventually, choose a constant multiple of $A$ dominating both the boundary value and the source term in absolute value. Both functions tend to zero, so comparison gives the assertion.

## 10. Initial sign and a single onset

For the field just obtained, $\lambda=M y$ indeed holds. To verify this, first $R$ is bounded and $Y=O(e^t)$ at infinity, since $c\ge e^{-t}$ by $\dot c=-v d\ge-c$ and $d\ge c/2$ eventually by (9). Thus $\lambda_1$ decays as $O(\exp(-\gamma' e^t))$. Also $\dot d=O(c)$ and
$$
 \lambda_2=\kappa(d\,\delta\dot\theta-\dot d\,\delta\theta)\to0 .
$$
Integrating $\dot\lambda_2$ from (11) from infinity now gives the same rapid decay for $\lambda_2$, with a possibly smaller exponent. The bound $0\le M\le\overline M$ gives $\|M\|=O(Q)$ on the tail. Hence $\lambda-My$ also decays faster than every exponential in $t$.

By substitution of (11) and (13) the difference $\lambda-My$ satisfies a homogeneous linear ODE. Explicitly write the state equation with the controls eliminated as $\dot y=C_0 y-G_0\lambda$, where
$$
 C_0=\begin{pmatrix}-vq/X&-P\\ q/X&0\end{pmatrix},\qquad
 G_0=\begin{pmatrix}v^2/X&-v/X\\-v/X&1/B+1/X\end{pmatrix}.
$$
The difference has derivative $-(C_0-G_0 M)^t(\lambda-My)$. The coefficient is bounded on the tail, since $q\le X$, $Q/X\le Q/q$ is bounded there by (10), and $Q/B$ is bounded by the rapid decay of $Q$ and $d\ge e^{-t}/2$. A solution of a bounded-coefficient system decaying faster than every exponential is zero, by integrating the norm bound backwards from arbitrarily large times. This proves the asserted relation.

Put $r_0=\delta x(0)$, $e_0=\delta u(0)$ and $d_0=\delta d(0)$ for the normalized limiting field. The subscript here denotes an endpoint variation. At zero
$$
 R(0)=r_0,\qquad Y(0)=-d_0/\beta+e_0/A(0),\qquad
 \lambda_2=-B\dot z=O(t^2).
$$
If $r_0>0$, the second row $\lambda_2=-l R+nY$ together with (19) forces $Y(0)>0$. Indeed $nY\ge c t$ for all sufficiently small positive times, while $n\le c_2t$. Likewise $r_0<0$ forces $Y(0)<0$.

If $r_0=0$, integrate (12). The boundary terms vanish at infinity by the estimates above and at zero by $R(0)=\lambda_2(0)=0$. Positivity gives $R=Y=U=W=0$. The variation is then a time translation, with $d_0=\beta e_0/A(0)$. But $d_0,e_0\ge0$ and $d_0 e_0=0$ by the shifted initial data. Hence both are zero and $z=w=0$. Equations (11) and the definitions give a zero initial six-vector, contradicting the unit normalization. This excludes $r_0=0$.

For any sequence with $a>a_*$ tending down to $a_*$, the limiting $r_0$ is therefore strictly positive. Then $Y(0)>0$ forces $e_0>0$. In particular a sequence of no-sleeve solutions from this side is impossible. From the side $a<a_*$ the limiting $r_0$ is strictly negative, so $d_0>0$ and a sequence of solutions with vanishing initial slope is impossible. The argument applies to every subsequential normalized limit. Consequently in a left neighborhood of every zero of $J(0)-\kappa$ we have strictly positive initial slope and $J(0)<\kappa$. In a right neighborhood we have a sleeve and $J(0)>\kappa$.

For $0<\kappa<K$ at least one zero exists by Section 4. A continuous function whose every zero has strictly negative sign immediately to the left and strictly positive sign immediately to the right has at most one zero. Otherwise the first later zero after a right-hand positive interval contradicts the required left-hand sign. This proves part 2. At the critical radius itself there is no sleeve and the initial slope is zero.

## 11. Scope and reproduction

This is a computer-assisted proof for the unloaded, fixed-waist variational problem of the issue. Its only numerical certificate is the finite integer comparison in Section 8. In particular no continuation of a stationary branch, truncation of the original domain or numerical minimization is used to assert the transition. For the analytic endpoint results one can use Sections 7 and 10 of the linked note. The fixed-catenoid problem [PC-90278](https://github.com/OpenRSI-Foundation/physics-commons/issues/2700) and [Qian's solution](https://github.com/OpenRSI-Foundation/physics-commons/issues/2779) prescribe the entire shape. [Xie and Ma](https://arxiv.org/abs/2612.26022) study budding under different constraints. The present result makes no assertion about those physical settings.

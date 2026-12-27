# A Liouville tank with a power bound for every local source

[PC-91136, issue 10028](https://github.com/OpenRSI-Foundation/physics-commons/issues/10028)

## 1. Result

**The answer is negative.** Fix any $0<\lambda<1$. There exists a smooth bounded convex tank with strictly positive boundary curvature and Liouville rotation number for which, for every real $f\in C_c^\infty(\Omega)$, the solution from rest satisfies
$$
 \|\nabla u(t)\|_{L^2(\Omega)}
 \le C_\Omega \|f\|_\infty(2+t)^{40/41}\sqrt{\log(2+t)} .
 \tag{1}
$$
Here the constant can depend on the fixed frequency. Thus any open disk with closure in this tank gives a counterexample. The exponent in (1) is only an upper bound. The optional [sharper estimate](stronger.md) uses the freedom to choose even larger denominators in the same construction to reduce the upper exponent to $4/5$. The proof of (1) is independent of that refinement.

The question and several key ingredients are due to Zhang and Cui. In their [pinned note](https://github.com/DelicateNorman/liouville-tank/blob/c1e33c073afb6e3ec48d7bf3574922d890fca2b5/proof.md), §§3–6 develop the operator and chord formulation, §§7–10 prove exponent one under rapid uniform returns, §§11–12 show the existence of unbounded responses even without those returns, and §§13–18 construct tanks with slow maximum returns. Their slow-return conclusion alone gives no upper bound like (1).

The extra ingredient here is a sequence of **one-sided rational approximations with a quantitative lower bound on displacement away from a single reflection-symmetric periodic orbit**. This gives cancellation of odd observables along the rays. For the wave equation we only need such observables. We first prove the estimate from the dynamical properties, then construct the diffeomorphism with those properties.

## 2. The dynamical properties

Use lifts to $\mathbb R$ and write $T_c x=x+c$, $Sx=-x$. A circle map and its lift are denoted by the same letter when the meaning is clear. Displacements use the specified lifts. We construct a smooth increasing degree-one diffeomorphism $B$ arbitrarily close to $T_{1/3}$ in $C^2$, with $SBS=B^{-1}$. Its translation number $\alpha$ is irrational. There are increasing denominators $q=q_n$, $b=q_{n+1}>q_n^{n+3}$, reduced fractions $p/q=p_n/q_n$ and smooth increasing degree-one diffeomorphisms $G=G_n$ such that for all sufficiently large $n$
$$
 \begin{gathered}
 0<q\alpha-p<2/b,\qquad G\le B,\\
 G^q z=z+p\quad(z\in O_q),\qquad
 G^q x-x-p\ \ge\ q^{-3}\operatorname{dist}(x,O_q)^2 .
 \end{gathered}                                                     \tag{2}
$$
Here $O_q$ consists of the integer translates of one periodic orbit of $q$ points on the circle, and $SO_q=O_q$. In particular $\alpha$ is Liouville.

By [Watanabe, Theorem 1](https://arxiv.org/pdf/math/0602447), a $C^2$ circle diffeomorphism with no periodic points satisfies
$$
 \sup_x |(B^j)'(x)|\le C(1+|j|)^2 \quad(j\in\mathbb Z).
 \tag{3}
$$
This is the same theorem used in the pinned note. We need both directions in (3).

## 3. A power estimate for odd functions

For every sufficiently large integer $N$ there is a length $\ell\le N$, independent of the observable, such that for every smooth real periodic $\psi$ with $\psi\circ S=-\psi$,
$$
 \sup_x\left|\frac1\ell\sum_{j=0}^{\ell-1}\psi(B^j x)\right|
 \le C\|\psi\|_{C^1} N^{-1/10}.
 \tag{4}
$$

Choose $q\le N<b$ in (2). First suppose $N\le q^{10}$. Use $\ell=q$. By the Denjoy theorem the circle map is topologically conjugate to the rotation by $\alpha$. Its unique invariant probability is $S$-invariant by reversibility, so $\psi$ has mean zero. In the rotation coordinate the total variation of $\psi$ is unchanged. The first $q$ rotation points differ from the equally spaced $p/q$ orbit by at most $2/b<1/q$ on the circle. For any arc their counting discrepancy from $q$ times arc length is bounded by an absolute constant, since only grid points within $1/q$ of an endpoint can change membership. Integration against a function of bounded variation gives the average bound $C\operatorname{Var}(\psi)/q$ by integration by parts. This proves (4) at these scales.

Suppose $N>q^{10}$. Set
$$
 R=B^q-p,\qquad h(x)=R(x)-x,\qquad m=\lfloor N/q\rfloor,
 \qquad \ell=mq.
$$
For each $x$ take a nearest $z\in O_q$, with $d=|x-z|$. Positivity and (2) give $d\le q^{3/2}\sqrt{h(x)}$. For $0\le j<q$ we have
$$
 -Cq^2d\ \le\ B^j x-G^j z\ \le\ Cq^2(d+h(x)).
 \tag{5}
$$
Indeed $B^j z\ge G^j z$ gives the first inequality by (3). For the second, $B^{q-j}(G^j z)\ge G^q z=z+p$ and $B^{q-j}(B^j x)=x+p+h(x)$. Apply the increasing inverse and (3).

The orbit sum of $\psi$ on $G^j z$, $0\le j<q$, vanishes by its reflection symmetry. Since $0\le h\le 1+2/b$, (5) bounds the absolute $q$-term average along $B$ by $C\|\psi\|_{C^1}q^{7/2}\sqrt{h(x)}$. Moreover
$$
 \sum_{i=0}^{m-1}h(R^i x)=R^m x-x\le 1+m(q\alpha-p)\le 3.
$$
Here we used that any iterate of an increasing degree-one lift has displacement oscillation at most one and its translation number lies between the extreme displacements. Cauchy–Schwarz applied to the $m$ blocks gives a bound $C\|\psi\|_{C^1}q^{7/2}/\sqrt m\le C'\|\psi\|_{C^1}q^4/\sqrt N$. This proves (4) also in the long gaps.

## 4. Boundary decomposition and wave estimate

Realize $S$ and $J=BS$ as the two chord exchanges $\gamma_-,\gamma_+$ in a smooth boundary coordinate, as detailed in §8. We use the usual norms on the period-one circle in that coordinate. Given smooth boundary values $g$, let $\psi=g-g\circ S$. With the length from (4) put
$$
 U=\sum_{j=0}^{\ell-1}(1-j/\ell)\psi\circ B^j,\qquad
 A_+=\tfrac12(U+U\circ J),\qquad
 A_-=\tfrac12\big[(g-A_+)+(g-A_+)\circ S\big].
$$
These last two functions have the indicated chord invariances. Write $\rho=g-A_+-A_-$. Since $JS=B$ and $J=BS$,
$$
 U-U\circ B=\psi-E,\qquad E=\ell^{-1}\sum_{j=1}^{\ell}\psi\circ B^j,\qquad
 \rho=\tfrac14(E-E\circ S).
$$
In particular (4), applied from the starting point $Bx$, gives $\|\rho\|_\infty\le C\|g\|_{C^1}N^{-1/10}$. Variation is subadditive and invariant under composition with a circle diffeomorphism. Thus $\operatorname{Var}(\rho)\le C\|g\|_{C^1}$ and (3) gives $\|\rho'\|_\infty\le C\|g\|_{C^1}N^2$.

These estimates imply
$$
 \|\rho\|_{H^{1/2}}\le C\|g\|_{C^1}N^{-1/20}\sqrt{\log N},\qquad
 \|A_+\|_{H^1}+\|A_-\|_{H^1}\le C\|g\|_{C^1}N^2 .
 \tag{6}
$$
For the first inequality integrate $\|\rho(\cdot+r)-\rho\|_2^2/r^2$ over $0<r<1/2$. Up to $N^{-6}$ use the derivative supremum times $r$ for the difference. For larger $r$ its squared norm is bounded by $2\|\rho\|_\infty r\operatorname{Var}(\rho)$. For the second inequality use $\|(B^j)'\|_2^2\le\|(B^j)'\|_\infty$ since the derivative integrates to one. Each term of $U$ costs at most $C(1+j)\|g\|_{C^1}$ in $H^1$. The two fixed involutions act boundedly there.

Use the coordinates $r_\pm=\pm x_1/\lambda+x_2/\sqrt{1-\lambda^2}$. Write $a=\lambda^2$ and $L=\partial_2^2-a\Delta=4\partial_{r_+}\partial_{r_-}$. Extend $f$ by zero and integrate in both coordinates from fixed lower limits below the coordinate ranges of the tank, with a factor $1/4$, to obtain a smooth function $w$ satisfying $Lw=f$. Its first partial derivatives in the new coordinates are single integrals of $f$ with the same factor. Thus its $C^1$ norm on the tank and that of its boundary trace $g$ are bounded by $C_\Omega\|f\|_\infty$.

Extend $A_\pm$ constantly on their respective chords to homogeneous solutions $V_\pm$. As in §6 of the pinned note, $\|V_\pm\|_{H^1(\Omega)}\le C\|A_\pm\|_{H^1}$. In fact along either endpoint branch the chord length is comparable to $|dr_\pm/ds|$, both vanishing linearly at a tangency by strict curvature. Changing variable in the one-dimensional derivative integral weighted by the chord length proves the gradient estimate. The value term follows by the trace supremum. Take a trace lifting $e$ of $\rho$ with $H^1$ norm bounded by $C\|\rho\|_{H^{1/2}}$. Then
$$
 v=w-V_+-V_--e\in H=H_0^1(\Omega),\qquad
 \|v\|_H\le C\|f\|_\infty N^2,\qquad
 \|Lv-f\|_{H^{-1}}\le C\|f\|_\infty N^{-1/20}\sqrt{\log N}.
$$
The last estimate uses $Lv-f=-Le$ in the domain, tested against zero-trace functions.

In the gradient norm on $H$ let $\mathcal A=\Delta_D^{-1}\partial_2^2$ and $F=\Delta_D^{-1}f$. The operator is self-adjoint with $0\le\mathcal A\le I$ by integration by parts. The forced solution from rest is
$$
 u(t)=d_t(\mathcal A)F,\qquad
 d_t(s)=\frac{\cos(\lambda t)-\cos(t\sqrt{s})}{s-a}
$$
with the continuous value at $a$. On $[0,1]$ we have $|(s-a)d_t|\le 2$ and $|d_t|\le t/\lambda$. Decompose $F=(\mathcal A-a)v+\Delta_D^{-1}(f-Lv)$. The spectral theorem gives
$$
 \|u(t)\|_H\le 2\|v\|_H+(t/\lambda)\|\Delta_D^{-1}(f-Lv)\|_H
 \le C\|f\|_\infty\big(N^2+tN^{-1/20}\sqrt{\log N}\big).
$$
Taking $N=\lceil(2+t)^{20/41}\rceil$ at large times proves (1). Bounded times follow from $|d_t|\le t/\lambda$.

## 5. A smooth rational stage and its perturbation to a finite rotation

We construct (2). Write $\Phi_v^t$ for the time-$t$ flow of the real vector field $v$ in the indicated coordinate, and put
$$
 v_q(x)=\frac{1-\cos(2\pi q x)}{q}.
$$
A stage of rotation number $p/q$ has the form
$$
 G=\chi T_{p/q}\Phi_{v_q}^{\eta/q}\chi^{-1},
 \qquad \eta>0,
 \tag{7}
$$
where $\chi$ is a smooth odd increasing degree-one diffeomorphism. The translation commutes with the flow by periodicity. The vector field is even, so reflection reverses time and $SGS=G^{-1}$. The set $\chi(q^{-1}\mathbb Z)$ is one orbit modulo integers and is preserved by reflection. The $q$th iterate of $G$ minus $p$ is conjugate to $\Phi_{v_q}^{\eta}$.

Fix this stage, a finite derivative order $r\ge2$ and an arbitrarily small tolerance. We show how to pass to a new stage of the same form, pointwise above $G$ and within the tolerance in $C^r$, satisfying the displacement lower bound in (2) with the **new** denominator. All constants in the step may depend on the old stage and $r$.

Choose integers $a,b$ with $qa-pb=1$ and $b$ arbitrarily large in the resulting progression. In particular $a/b$ is reduced. First replace $v_q$ by $w=v_q+\tau$, choosing $\tau>0$ by
$$
 \int_0^1\frac{dx}{w(x)}
 =\frac{1}{\sqrt{\tau(\tau+2/q)}}=\eta b.
$$
The integral follows by the tangent half-angle substitution. Thus $\tau\asymp b^{-2}$ as $b\to\infty$ with the stage fixed. Define
$$
 K(x)=\frac{1}{\eta b}\int_0^x\frac{du}{w(u)},\qquad
 M=\chi K^{-1},\qquad
 P=M T_{a/b} M^{-1}.
$$
The lift $K$ is odd of degree one and commutes with translation by $1/q$. It sends the time-$\eta/q$ map of $w$ to translation by $1/(qb)$. Hence $P=\chi T_{p/q}\Phi_w^{\eta/q}\chi^{-1}>G$ by strict comparison of the flows. Also $P\to G$ in every fixed smooth norm by smooth dependence on $\tau$.

Two estimates on $M$ will matter. First
$$
 c/b\le M'\le Cb                                                    \tag{8}
$$
globally, since $(K^{-1})'=\eta b\,w\circ K^{-1}$. Second, for every midpoint $\xi=(j+1/2)/q$ and any fixed $C_0$, the maps
$$
 s\longmapsto M(\xi+s/b)=\chi\big(\Phi_w^{\eta s}(\xi)\big)
 \qquad (|s|\le C_0)
 \tag{9}
$$
have uniformly bounded derivatives through any fixed order and first derivative bounded away from zero. Here $K(\xi)=\xi$ by symmetry and periodicity. At $\tau=0$ the trajectory from a midpoint stays strictly between consecutive zeros of $v_q$ for all finite time. Smooth dependence and compactness give the stated uniform bounds, including bounds on inverse derivatives in the image. Values are taken modulo integer shifts when needed.

A direct perturbation of the rotation at every point could lose arbitrarily many derivatives under $M$. We will confine the change to intervals of the form (9).

## 6. Localizing the new parabolic motion

In the rotation coordinate $\theta$ set
$$
 Q=T_{a/b}\Phi_{v_b}^{\delta/b},\qquad 0<\delta<1/16.
$$
The parameter $\delta$ will be small but independent of $b$. We construct a smooth odd increasing degree-one diffeomorphism $H$ such that $H Q H^{-1}\ge T_{a/b}$, with equality except in a few intervals of width $O(1/b)$.

Let $\xi=1/(2q)$. Choose a smooth periodic cutoff $\rho_b$ equal to one at circle distance at most $1/b$ from $\xi$, zero at distance at least $2/b$, with $0\le\rho_b\le1$ and $\|\rho_b^{(k)}\|_\infty\le C_k b^k$. It is obtained by rescaling one fixed cutoff. For $|j|\le b$,
$$
 Q^j\theta=\theta+ja/b+
 \frac{\Phi_{v_1}^{j\delta/b}(b\theta)-b\theta}{b}.
 \tag{10}
$$
The last term has size at most $2\delta/b$. Thus every list of $b$ backward iterates starting with $\theta$ contains a point where $\rho_b=1$, since the unperturbed points form a full equally spaced grid. At most a fixed number of the points can be within the closed support of the cutoff, by the same grid comparison.

Define a smooth periodic function
$$
 A(\theta)=\sum_{k=1}^{b}\prod_{j=0}^{k-1}
            (1-\rho_b(Q^{-j}\theta)).
$$
The last product vanishes identically. Shifting the finite sum gives
$$
 A(Q\theta)=(1-\rho_b(Q\theta))(1+A(\theta)).
$$
Set
$$
 h_0=-\delta A/b,\qquad h(\theta)=\tfrac12(h_0(\theta)-h_0(-\theta)),
 \qquad H(\theta)=\Phi_{v_b}^{h(\theta)}(\theta).
$$
For $D_0(\theta)=\delta/b+h_0(Q\theta)-h_0(\theta)$ the recurrence gives
$$
 D_0(\theta)=\frac{\delta}{b}\rho_b(Q\theta)(1+A(\theta))\ge0.
$$
As $QSQ=S$,
$$
 D(\theta):=\delta/b+h(Q\theta)-h(\theta)
       =\tfrac12(D_0(\theta)+D_0(SQ\theta))\ge0 .
 \tag{11}
$$
In particular $D$ vanishes unless $Q\theta$ or $-\theta$ lies in the cutoff support. This averaging preserves the direction of the perturbation and makes $H$ odd.

Here are the smooth bounds needed for this construction. In the rescaled coordinate $\theta=\theta_0+s/b$, all $s$-derivatives up to order $r$ of each cutoff factor are bounded independently of $b,\delta,\theta_0$ by (10) and the fixed cutoff. At each point all but a bounded number of factors are identically one in some neighborhood of that point, by the closed-support count above. Hence the derivatives of each product are uniformly bounded, and those of $A/b$ are uniformly bounded as well. Consequently
$$
 \|h(\theta_0+\cdot/b)\|_{C^r([-C_0,C_0])}\le C_r\delta,\qquad
 \big\|b\big(H(\theta_0+\cdot/b)-\theta_0\big)-\mathrm{id}\big\|_{C^r([-C_0,C_0])}
 \le C_r'\delta .
 \tag{12}
$$
The second bound follows by the same flow scaling as in (10), using smooth dependence and the identity at time zero. Choose $\delta$ small enough that $1/2\le H'\le2$. The inverse has the same rescaled closeness to the identity, by differentiation of the inverse relation. Also $|H(\theta)-\theta|\le 2\delta/b$ directly.

Set $V=H Q H^{-1}$. Since translations by $a/b$ commute with the model flow,
$$
 V(H\theta)=H(Q\theta)=T_{a/b}\Phi_{v_b}^{D(\theta)}(H\theta).
$$
Nonnegativity of the vector field gives $V\ge T_{a/b}$. Equality holds off the intervals specified by (11), transported by $H$. In the input coordinate of $V$, the support of the difference is contained in intervals of radius $4/b$ about the following old midpoints, which may coincide,
$$
 \xi-p/q,\qquad -\xi .
$$
Indeed $a/b-p/q=1/(qb)$ and the shifts in (10) and (12) are at most $2\delta/b$ each. At either such midpoint $\xi'$ the corresponding output is within $O(1/b)$ of $\xi'+p/q$, again an old midpoint. In the input and output charts scaled by $b$, the map $V$ differs from $T_{a/b}$ by $O_r(\delta)$ in $C^r$. This follows by composing (12), its inverse estimate and (10) with $j=1$. In these charts the translation is $s\mapsto s+1/q$. All arguments can be taken in fixed bounded chart intervals, for instance $|s|\le 20$ for the input radius $4$.

Now define the new stage
$$
 G_{\rm new}=M V M^{-1}=(M H) T_{a/b}\Phi_{v_b}^{\delta/b}(M H)^{-1}.
 \tag{13}
$$
Both $M$ and $H$ are odd. We have $G_{\rm new}\ge P>G$. By (9) the scaled charts on the two sides and their inverses have bounded derivatives, uniformly also through order $r+1$. The chain rule applied to the preceding $O_r(\delta)$ difference therefore gives
$$
 \|G_{\rm new}-P\|_{C^r}\le C_{G,r}\delta .
$$
The maps coincide outside the indicated charts. This estimate is independent of how large $b$ is. First choose a sufficiently small fixed $\delta>0$, then choose $b$ as large as necessary to get the required tolerance relative to $G$.

## 7. Quantitative displacement and the limit

Let $Z=M H$. By (8) and (12), $c/b\le Z'\le Cb$. By (13)
$$
 G_{\rm new}^{\,b}(Z\theta)-Z\theta-a
     = Z(\Phi_{v_b}^{\delta}\theta)-Z\theta .
$$
The velocity at time $t$ along a trajectory has derivative $v_b'$ times itself. Since $|v_b'|\le2\pi$ and $v_b(\theta)\ge 8b\,\operatorname{dist}(\theta,b^{-1}\mathbb Z)^2$, integration gives
$$
 \Phi_{v_b}^{\delta}\theta-\theta
 \ \ge\ 8e^{-2\pi\delta}\delta b\,
                  \operatorname{dist}(\theta,b^{-1}\mathbb Z)^2.
$$
Using first the lower and then the upper derivative bound on $Z$, we obtain
$$
 G_{\rm new}^{\,b}x-x-a
   \ \ge\ c_G\delta b^{-2}\operatorname{dist}(x,Z(b^{-1}\mathbb Z))^2.
$$
We may increase $b$ until the coefficient is at least $b^{-3}$. This set of equality points is one periodic orbit modulo integers, since $a,b$ are coprime. It is invariant under reflection because $Z$ is odd. This proves the rational step with all the required properties.

Start (7) at $p_1/q_1=1/3$, $\chi=\mathrm{id}$, with $\eta$ very small. At step $n$ use $r=n+2$, tolerances $\epsilon 2^{-n}$ and $b>q_n^{n+3}$. The stages converge in every finite smooth norm to $B$. Taking $\epsilon$ and the first $\eta$ sufficiently small keeps the derivative bounded below and the limit arbitrarily close in $C^2$ to the initial translation. The identity $G_n S G_n=S$ passes to the limit, and monotonicity gives $G_n\le B$. Translation number is continuous in the uniform topology on lifts, as follows by trapping it between the extreme displacements of any fixed iterate divided by its order, an interval of length at most the reciprocal of that order. Hence
$$
 0<\alpha-\frac{p_n}{q_n}
 =\sum_{j\ge n}\frac{1}{q_j q_{j+1}}<\frac{2}{q_nq_{n+1}}.
$$
A rational limit of fixed denominator would violate the lower bound on the distance between distinct fractions. This proves (2).

## 8. The tank

We use the realization from Zhang and Cui, [§18](https://github.com/DelicateNorman/liouville-tank/blob/c1e33c073afb6e3ec48d7bf3574922d890fca2b5/proof.md). For $J=BS$ put $k(s)=(s-J(s))/2$. It is an increasing degree-one lift with $k(Js)=-k(s)$. In the linear coordinates of §4 take the curve
$$
 r_-(s)=\cos(2\pi s),\qquad r_+(s)=\cos(2\pi k(s)).
$$
At $B=T_{1/3}$ it is an ellipse, since then $k(s)=s-1/6$. For sufficiently small $C^2$ perturbations it stays embedded with nonvanishing curvature, and its bounded interior is strictly convex. The fixed invertible linear transformation to physical coordinates preserves these properties. The two chord exchanges are exactly $S$ and $J$ since each displayed cosine has just the indicated pairs of preimages, including the fixed points at the extrema. Their product is $B$. If the chosen parameter reverses physical orientation, a positive coordinate changes the rotation number to its negative modulo one, preserving the Liouville property. The estimates in §4 use the displayed smooth parameter and hold in either orientation. This proves the counterexample.

# Two illuminated intervals at both ends of the diffusion range

**Partial answer to [PC-91571](https://github.com/OpenRSI-Foundation/physics-commons/issues/15733).** Write $J_\ell(m)=A_c(m,\ell)^{-2}$ and $J_\ell^*=\max J_\ell$ over balanced masks. Label positions by $0\le t\le1$. For some $0<\ell_0<\ell_1<\infty$ the following statements hold up to reflection and null sets.

* If $0<\ell<\ell_0$, the unique optimal mask has the form $[0,u]\cup[v,w]$, with $0<u<v<w<1$. Its three cuts converge to $(1/2-a_*,1/2,1/2+a_*)$, where $a_*$ is the optimal local half-width.
* If $\ell>\ell_1$, the unique optimal mask has the form $[0,u]\cup[1-v,1]$, with $0<v<u$ and $u+v<1$. Its two widths have the limiting ratio in the proposers' calculation.

These conclusions concern **every** optimizer at finite thermal length in the indicated ranges, including optimizers of the relaxation. Equation (3) below gives a first-order correction at the weak-diffusion end. The proof does not supply explicit cutoffs or decide the remaining compact range.

## 1. Inputs and variational principle

I use the following results of Zhang and Cui at their fixed commit [fc35617](https://github.com/DelicateNorman/diffusive-arch-actuation/tree/fc35617b1c6598834aa960b95734f4aad4e425a4).

* [Arch calculation §§2–4](https://github.com/DelicateNorman/diffusive-arch-actuation/blob/fc35617b1c6598834aa960b95734f4aad4e425a4/proof.md) and [local proof §§1–3](https://github.com/DelicateNorman/diffusive-arch-actuation/blob/fc35617b1c6598834aa960b95734f4aad4e425a4/local.md) give the spectrum and the unique local optimum up to reflection, including quantitative estimates near its cuts.
* [Thermal proof §§1–6](https://github.com/DelicateNorman/diffusive-arch-actuation/blob/fc35617b1c6598834aa960b95734f4aad4e425a4/thermal.md) gives existence, binarity, compactness of scaled moments, and a sharp limiting objective attained to leading order by a specific family of edge strips. Below, references to the thermal proof use its section and equation numbers.

Set $k=2\pi$, $C(t)=\cos kt$, and let $H_\ell=(1-\ell^2\partial_t^2)^{-1}$ with zero Dirichlet data, $H_0=I$. Introduce
$$
 Kf=\sum_{\nu>k} B_\nu \langle f,r_\nu\rangle r_\nu,\qquad
 B_\nu=\frac{\nu^2}{2(\nu^2-k^2)^2}.
$$
The frequencies are $2\pi j$ for $j\ge2$ with parity $p=1$, and positive roots above $k$ of $\tan(\nu/2)=\nu/2$ with parity $p=-1$. Orient $r_\nu/\sqrt2=\cos(\nu t)+(p-1)\sin(\nu t)/\nu$, so $r_\nu(1-t)=p r_\nu(t)$. These real functions are orthonormal. The kernel of $K$ is continuous by summability of $B_\nu$, and $K:L^2\to C^1$ is compact by Bessel and $\sum B_\nu^2\nu^2<\infty$, using finite-rank truncations.

The constraints on the relaxed masks are $0\le m\le1$ and $\langle m,H_\ell C\rangle=0$. The objective equals
$$
 J_\ell(m)=\langle m,H_\ell K H_\ell m\rangle .
$$
For use off the balance hyperplane take this expression as the extension of the objective. By differentiation along feasible segments, a maximizer $m$ maximizes the linear functional with coefficient $H_\ell K H_\ell m$ on the same feasible set. Subtracting a suitable multiple of $H_\ell C$ produces a switching function $W$ such that
$$
 m=1\text{ on }\{W>0\},\qquad m=0\text{ on }\{W<0\}
 \quad\text{almost everywhere}. \tag{1}
$$
Indeed the image of the box under the two linear functionals of balance and score is compact and convex. Its concave upper boundary has a finite supporting slope at zero balance, an interior point of the horizontal projection since the balance weight changes sign. The subtraction then gives a maximum over the whole box.

## 2. Weak diffusion

Denote the local optimum oriented with its left edge lit by $m_*$. Every sequence of optimizers with $\ell\to0$ has a subsequence converging in $L^2$ to $m_*$ after reflection. To see this, first take a weak limit in the box. The self-adjoint contractions $H_\ell$ tend strongly to $I$ on $L^2$ by the sine expansion. Thus $H_\ell m$ has the same weak limit as $m$, balance passes to the limit, and compactness of $K$ gives convergence of the objective. The optimal values have liminf at least $J_0(m_*)$ because one can adjust the middle cut of $m_*$ by $o(1)$ to restore exact balance. Indeed $H_\ell C\to C$ uniformly near that cut where $C=-1$. Hence the weak limit is a relaxed local maximizer. It is binary by the local result, so convergence is strong since the squared norms are the masses for binary masks.

Write $W=H_\ell h$, with $h=KH_\ell m-\tau C$. The multipliers $\tau$ stay bounded. Otherwise a further subsequence with $|\tau|\to\infty$ would force $m_*$ to be the indicator of one sign of $C$ by (1), contradicting local balance. Here $KH_\ell m\to Km_*$ in $C^1$, and $H_\ell$ contracts the uniform norm. Every finite limit $\tau_*$ gives $W\to Km_*-\tau_* C$ locally uniformly in the open interval. This limit must vanish at the middle jump of $m_*$. Since $K$ annihilates constants and preserves reflection symmetry, $Km_*$ is odd about the midpoint. Therefore $\tau_*=0$.

In fact the convergence $W\to Km_*$ is in $C^1$ on every compact interior interval. For clarity, extend a convergent family of $C^1$ inputs $h$ to uniformly bounded $C^1$ functions on the line with equicontinuous derivatives, by continuing the endpoint tangents with a smooth cutoff. Convolve with $e^{-|t|/\ell}/(2\ell)$ and subtract the homogeneous solutions matching the two boundary values. The latter and their derivatives tend to zero on interior compact sets. This argument also proves that if $h$ converges to a function strictly positive at the left endpoint, then $H_\ell h$ is positive throughout a fixed small interval $(0,\eta]$ for small $\ell$. In detail, on $[0,\eta]$ its forcing is positive and its value at $\eta$ is positive by interior convergence, so the maximum principle applies. The other signs and endpoint follow identically.

The local proof §2 gives three simple interior zeros of $Km_*$, with nonzero endpoint values of opposite signs. Thus (1) forces exactly three switches for all sufficiently small positive $\ell$. This is a subsequence argument, since any violating sequence would have a subsequence with the stated properties.

### Uniqueness and the value correction

Parameterize the cuts in centered coordinates by $(-a+D,c,a+D)$. Near $(a_*,0,0)$ the balance equation solves uniquely for $c=c_\ell(a,D)$, and these functions converge in $C^2$ to the local ones. This follows from the nonzero central balance derivative and interior $C^1$ convergence of $H_\ell C$. The unrestricted cut objectives converge in $C^2$ on the same neighborhood. Here are details. First derivatives are signed twice the evaluations of $H_\ell K H_\ell m$ at the cuts. Second derivatives use the corresponding kernel values at pairs of cuts and spatial derivatives of the first variation at individual cuts. The kernels converge uniformly on interior compact squares, including their diagonals, by applying $H_\ell$ in each variable to the continuous kernel of $K$. The first variations converge in interior $C^1$ by the preceding convolution argument, uniformly since this family of interval masks is compact in $L^2$. This proves the claimed $C^2$ convergence also after imposing balance.

For nearby locally balanced cuts the comparison in the local proof §3 gives
$$
 J_0(m)\le J_0(m_a)-0.009(2D^2+c^2), \tag{2}
$$
where $m_a$ has cuts $(-a,0,a)$. The comparison only requires cuts in their specified windows and the strict lower bound on the leading projection, both open conditions satisfied at $m_*$. The explicit local formula in the arch calculation §4 has strictly negative second derivative at $a_*$. Thus (2) makes the constrained Hessian in $(a,D)$ negative definite there. Strict concavity persists on a small convex neighborhood for small $\ell$, proving uniqueness after orientation.

There is also a first-order correction
$$
 J_\ell^*=J_0^*-2\ell(Km_*)(0)+o(\ell). \tag{3}
$$
Position zero here is the left clamp. For cuts in a fixed small neighborhood let $f=m$ and $\Delta=H_\ell f-f$. The convolution formula gives $\|\Delta\|_1=O(\ell)$ uniformly since each jump contributes $O(\ell)$ and the boundary correction has that same order. Boundedness of the kernel gives $\langle\Delta,K\Delta\rangle=O(\ell^2)$. By self-adjointness the linear term is twice $\langle f,(H_\ell-I)Kf\rangle$. For the compact family $Kf$ in $C^1$, symmetric convolution of the extensions differs from the input by $o(\ell)$ uniformly, by cancellation of the linear Taylor term. The subtracted endpoint solutions are multiples of $\sinh((1-t)/\ell)/\sinh(1/\ell)$ and its reflection. Their integrals against $f$ are $\ell+o(\ell)$ and $o(\ell)$ respectively because the left end alone is lit. This proves the expansion uniformly before rebalancing. The same argument with $C$ shows $c_\ell-c_0=O(\ell)$. For cuts approaching the optimizer this rebalancing changes $J_0$ by $o(\ell)$ because its middle-cut derivative vanishes at $m_*$. Applying the expansion to the true optimal cuts for an upper bound, and the rebalanced $m_*$ for a lower bound, proves (3).

## 3. Strong diffusion

Take $\epsilon=\ell^{-2}\downarrow0$, $g=1-C$, $d(t)=\min(t,1-t)$, $G_\epsilon=(-\partial_t^2+\epsilon)^{-1}$ with zero boundary conditions. Let $L_{\epsilon,p}$ solve $L''=\epsilon L$ with endpoint data $(1,p)$ and put $L_{0,p}=1+(p-1)t$. Define
$$
 f_\epsilon=L_{\epsilon,1}-C,\qquad
 P_{\nu,\epsilon}=\frac{k^2}{\nu^2+\epsilon}
     (L_{\epsilon,p}-r_\nu/\sqrt2),\qquad
 q_\nu=\frac{(2+p)k^2}{3\nu^2}.
$$
Balance is $\int f_\epsilon m=0$ and $H_\ell r_\nu=-\sqrt2\,\epsilon P_{\nu,\epsilon}/k^2$. The switching rule (1) now applies to
$$
 W_\epsilon=\sum_\nu B_\nu a_{\nu,\epsilon}P_{\nu,\epsilon}-\mu_\epsilon f_\epsilon,
 \qquad
 a_{\nu,\epsilon}=\frac{2}{b\epsilon^3}\int m P_{\nu,\epsilon},
 \qquad b=\frac9{8k^4}. \tag{4}
$$
Indeed we have only rescaled the score by a positive constant and changed the normalization of the balance multiplier.

### 3.1. Bulk and endpoint estimates

The thermal proof §4 gives $P_{\nu,0}=gF_\nu$ with $|F_\nu|\le1$. Since $L_{\epsilon,p}=L_{0,p}-\epsilon G_\epsilon L_{0,p}$, positivity and the Dirichlet kernel bound imply uniformly
$$
 |P_{\nu,\epsilon}|\le g+O(\epsilon d),\qquad
 f_\epsilon=g+O(\epsilon d). \tag{5}
$$
Thermal §2 gives $\int dm=O(\epsilon^2)$, $\int gm=O(\epsilon^3)$, where the first integral means $\int d(t)m(t)\,dt$. Hence $|a_{\nu,\epsilon}|$ is bounded uniformly over frequencies, small $\epsilon$ and balanced masks.

For bounded $s\ge0$ the endpoint limits in $C^1$ as functions of $s$ are
$$
 \frac{2P_{\nu,\epsilon}(\epsilon s)}{\epsilon^2}\longrightarrow
 k^2s^2-q_\nu s,\qquad
 \frac{2 f_\epsilon(\epsilon s)}{\epsilon^2}\longrightarrow
 k^2s^2-s. \tag{6}
$$
At $1-\epsilon s$ the first limit acquires a factor $p$. Indeed $r_\nu/\sqrt2$ has initial data $(1,p-1)$ and second derivative $-\nu^2$ at zero. Also $(G_\epsilon L_{0,p})'(0)\to\int(1-t)L_{0,p}(t)\,dt=(2+p)/6$, by the resolvent identity or the explicit kernel. These prove (6) by Taylor expansion at each fixed frequency. The rescaled $C^1$ norms are bounded independently of $\nu$ on bounded $s$ intervals since the second derivatives of $r_\nu/\sqrt2$ are $O(\nu^2)$ and $G_\epsilon L_{0,p}$ has uniformly bounded first derivative. Thus the limits may be summed with the weights in (4).

### 3.2. Rigidity of the limiting masks

Recall the compactness and comparison in thermal §§3–6. For a sequence of optimizers, reflect to order the left and right first moments, pass to a subsequence, and write
$$
 x=\lim\frac{\int_0^{1/2}t m(t)\,dt}{b\epsilon^2},\qquad
 y=\lim\frac{\int_{1/2}^1(1-t)m(t)\,dt}{b\epsilon^2},\qquad
 \beta=\lim\frac{2g m\,dt}{b\epsilon^3}
$$
with weak convergence of measures. Then $x\ge y$, $\beta$ has mass $x+y$ and endpoint masses at least $x^{3/2}$ and $y^{3/2}$. In particular $y\le1$. Define $Y=y$ and take $X\ge1$ with $X^{3/2}-X=Y-Y^{3/2}$, so $X\ge x$. By thermal (5)–(6),
$$
 a_{\nu,\epsilon}\longrightarrow \int F_\nu\,d\beta-q_\nu(x+py),
 \qquad
 \left|\int F_\nu\,d\beta-q_\nu(x+py)\right|
 \le A_\nu:=X^{3/2}+pY^{3/2}-q_\nu(X+pY). \tag{7}
$$
Since
$$
 J_\ell(m)=\frac{b^2\epsilon^8}{2k^4}\sum_\nu B_\nu a_{\nu,\epsilon}^2
$$
and the bound is attained to leading order by the construction in thermal §6, the limiting pair $(X,Y)$ maximizes $\sum B_\nu A_\nu^2$ and every inequality in (7) is an equality. The unique maximizing pair has $X>1$ and $0<Y<1$ by thermal §6.

In fact $x=X$. For any plus mode the positive branch of (7) is bounded by $(1-q_\nu)(x+y)$, strictly less than $A_\nu$ if $x<X$. The negative branch is at most
$$
 \sum_{w=x,y}\big[(1+q_\nu)w-2w^{3/2}\big]
 \le 2(1+q_\nu)^3/27<1-q_\nu\le A_\nu ,
$$
using the endpoint masses and $q_\nu\le1/4$. Thus $\beta=X^{3/2}\delta_0+Y^{3/2}\delta_1$ by total mass. In particular $a_{\nu,\epsilon}\to A_\nu$ with the **positive** sign for every mode, since $F_\nu(0)=1$, $F_\nu(1)=p$ and $X^{3/2}-Y^{3/2}\ge\sqrt X(X-Y)$.

Let
$$
 a=\sqrt{2bX},\qquad c=\sqrt{2bY}.
$$
Then $m(\epsilon s)$ and $m(1-\epsilon s)$ converge in local $L^1$ on $[0,\infty)$ to the indicators of $[0,a]$ and $[0,c]$. To prove this on the left, consider any local weak-star limit $u$ of the rescaled masks. The first moment is tight on the rescaled half interval by $\int d^2m=O(\epsilon^3)$, so $\int_0^\infty s u(s)\,ds=bX$. Integrating the rescaled $\beta$ densities up to any fixed $s=R$, then comparing with the mass of a fixed closed neighborhood of zero and shrinking it, yields
$$
 \frac{k^2}{b}\int_0^\infty s^2u(s)\,ds\le X^{3/2}.
$$
The indicator of $[0,a]$ gives equality and is the unique minimizer of this second moment at fixed first moment. Indeed integration of $s(s-a)(u-\mathbf1_{[0,a]})\ge0$ proves both facts, with $k^2a^3/(3b)=X^{3/2}$. Thus the limit is this indicator, upgrading to local $L^1$ by testing on each side of its cut. The right endpoint follows in the same way.

### 3.3. Strict sign in the bulk and exactly one cut at each end

Write $S=\sum B_\nu A_\nu$ and $Q=\sum B_\nu q_\nu A_\nu$. Then $0<Q<S$. The multipliers in (4) are bounded along the subsequence. Otherwise divide by $|\mu_\epsilon|$ and use (6) on the left. The sign would be forced to be constant on a small neighborhood of $s=a$ because $k^2a=3\sqrt X/2>1$. This contradicts the limiting jump there. For any convergent subsequence of multipliers with limit $\mu$, equations (4) and (6) give
$$
 \frac{2W_\epsilon(\epsilon s)}{\epsilon^2}
 \longrightarrow (S-\mu)k^2s^2+(\mu-Q)s. \tag{8}
$$
The right side must vanish at $s=a$ by the same jump. Consequently
$$
 \mu=S+\frac{S-Q}{k^2a-1}>S . \tag{9}
$$
This strict inequality controls the entire interior, including possible satellite patches shrinking to zero. Indeed $\sum B_\nu|a_{\nu,\epsilon}|\to S$ by dominated convergence. From (5) and $g\ge8d^2$ there are constants $\eta,C_1>0$ such that
$$
 W_\epsilon\le-\eta g+C_1\epsilon d<0
 \quad\text{if }d\ge R\epsilon
$$
for fixed sufficiently large $R>\max(a,c)$ and all small $\epsilon$.

In the two remaining regions use (8) and its right-end version, replacing $S,Q$ there by $\sum pB_\nu A_\nu,\sum pB_\nu q_\nu A_\nu$. At each end the limiting quadratic has strictly positive slope at zero and strictly negative quadratic coefficient by (9). The positive root is the corresponding cut $a$ or $c$ by local mask convergence. Both roots, zero and the cut, are simple. The finite-$\epsilon$ functions vanish at zero, so $C^1$ convergence on $[0,R]$ forces exactly one interior zero there with a change from positive to negative. The sign rule proves the two-edge-interval assertion. The subsequence reasoning excludes any violating sequence tending to infinite thermal length.

### 3.4. Uniqueness of the finite widths

For trial widths $\epsilon r,\epsilon s$ near the pair $\epsilon a,\epsilon c$, the balance integral multiplied by $2/\epsilon^3$ tends in $C^2$ to
$$
 k^2(r^3+s^3)/3-(r^2+s^2)/2 .
$$
Its derivative in $r$ at $(a,c)$ is $a(k^2a-1)>0$. Hence balance determines $r$ as a function of $s$ on a fixed neighborhood, with $C^2$ convergence. In the same variables $a_{\nu,\epsilon}$ tends to
$$
 \frac1b\left[\frac{k^2(r^3+p s^3)}3-
                     \frac{q_\nu(r^2+p s^2)}2\right]
$$
in $C^2$, with uniform bounds in frequency. Both assertions follow by integrating (6) with variable upper endpoint. Thus the normalized objective $\sum B_\nu a_{\nu,\epsilon}^2$ after imposing balance converges in $C^2$ to the limiting objective in thermal §6.

At its maximum that objective has strictly negative second derivative. In detail the coordinate $z=((r-s)/(r+s))^2$ is regular along the limiting curve, since its inverse has $s=\sqrt{2b}(1-\sqrt z)(1+z)/(1+3z)$ with strictly negative derivative near the maximizing $0<z<1$. In the notation of thermal §6 the derivative of the objective is
$$
 16\,\frac{(1+z)^3(1-z)}{(1+3z)^5}H(z)D(z).
$$
The prefactor is positive and $D'(z)\le-3$ by the monotonicity estimates there. Strict concavity in the width parameter therefore persists in a fixed neighborhood at sufficiently small positive $\epsilon$. Every oriented global optimizer lies in this neighborhood by the preceding compactness and sign argument. This proves uniqueness and the claimed convergence of the width ratio.

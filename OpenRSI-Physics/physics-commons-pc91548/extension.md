# Uniform comparison when the force can also grow with the rotation rate

This is a continuation of [Theorem 1 and its proof](proof.md) for [PC-91548](https://github.com/OpenRSI-Foundation/physics-commons/issues/15652). All quantities refer to the original conditional means.

**Theorem 2.** For each $K>0$ there is a finite $\nu_K$ such that
$$
 \nu\ge\nu_K,\qquad 0<f\le K\sqrt\nu,\quad 0<U\le K\sqrt\nu
 \quad\Longrightarrow\quad m_->m_+ .
$$
This includes simultaneous approach to either zero axis and permits their ratio to tend to zero or infinity at arbitrary rates. An explicit threshold and the comparison at arbitrary finite parameters remain open here.

Use the spatial variable $y=\sqrt\nu\,x$, time $\tau=\nu T$, half-width $L=\sqrt\nu$, scaled drift $\alpha=f/L$ and scaled activity $u=U/L$. The generator is now
$$
 \partial_y^2+(\alpha+u\cos\theta)\partial_y+\partial_\theta^2 .
$$
Write $\mathcal F_\pm(\delta)=F_\pm(\nu\delta)$ and
$$
 \Delta_L=\partial_\delta\log(\mathcal F_+/\mathcal F_-)(0)
         =\nu(m_--m_+).
$$
Use $w,D,C,\ell,\phi$ as in [the first proof](proof.md). For real $t$ let $\lambda(t)$ be the largest periodic eigenvalue of $\partial_\theta^2+tu\cos\theta$. The corresponding positive eigenfunction $\phi(t)$ has angular mean one. Rayleigh maximization gives existence by compactness. Absolute values and uniqueness of the ODE at a zero give positivity. Subtracting the largest possible multiple of one positive eigenfunction from another proves simplicity. The eigenpair is locally analytic in the potential strength by projection off the simple eigenvector and inversion on its orthogonal complement. The eigenvalue is even by the shift by $\pi$ and convex by the variational formula.

Put $H(t)=t^2+\lambda(t)$. Strict convexity gives a unique $p>0$ solving $H(p)=\alpha p$, with
$$
 v=H'(p)-\alpha>0,\qquad B=\frac1v-\frac1\alpha.
$$
We first prove $B>0$. This determines the comparison when both scaled parameters stay positive. Smaller parameters require more precision because the limiting difference can vanish.

## 1. A strict eigenvalue inequality

For $u,t>0$,
$$
                 t\lambda'(t)<2\lambda(t).                      \tag{8}
$$
It follows that $v<\alpha$. To prove (8) write $z=tu>0$, $\Lambda=\lambda(t)$, $x=\cos\theta$, and $\phi(t,\theta)=P(x)$. Then $P$ is increasing. In fact $0<\Lambda<z$ by the Rayleigh quotient (test $1+\eta\cos\theta$ for small $\eta>0$), and $\partial_\theta^2\phi=(\Lambda-z\cos\theta)\phi$ changes sign once from negative to positive on $(0,\pi)$ with $\partial_\theta\phi$ zero at both ends.

We claim $\log P$ is concave on $[-1,1]$. Let $g(s,x)$ be the logarithm of the positive solution of the angular heat equation with potential $z\cos\theta$ started from one. In the cosine coordinate
$$
 g_s=(1-x^2)(g_{xx}+g_x^2)-xg_x+zx .
$$
All $x$ derivatives used here extend continuously to the endpoints on bounded time intervals. The heat solution is smooth and even about both $\theta=0$ and $\pi$, and a smooth even function is smooth as a function of the squared distance there, by Taylor's formula with derivative bounds. Twice differentiating, $h=g_{xx}$ satisfies
$$
 h_s=(1-x^2)h_{xx}+[2(1-x^2)g_x-5x]h_x+
        [2(1-x^2)h-8xg_x-4]h-2g_x^2.
$$
Initially $h=0$. On each finite time interval multiply by $e^{-Ms}$ with $M$ strictly above the bounded zero-order coefficient. A positive spacetime maximum is impossible, including at either endpoint where the diffusion vanishes and the first-order coefficient points inward. Thus $h\le0$. By the spectral gap the solution divided by $e^{s\Lambda}$ converges uniformly to a positive multiple of $\phi$ (spectral convergence in $L^2$ followed by one unit of heat smoothing). Concavity passes to the limit.

In addition $\langle\cos(2\theta)\phi^2\rangle>0$. Indeed in the complex Fourier basis the diagonal entries of the angular operator are $-n^2$ and the neighbor entries are $z/2>0$. Replacing each real Fourier coefficient of the even eigenfunction by its absolute value cannot decrease the Rayleigh quotient. Simplicity and the fixed positive constant coefficient force all coefficients to be nonnegative. The recurrence makes them strictly positive. The claim follows by convolution.

Write $a=1-x^2$, $r=P'/P$. The function $r^2$ is nonincreasing, whereas $P^2$ increases. Opposite monotonicity in the probability measure proportional to $a$ times angular measure gives
$$
 \frac{\langle(\partial_\theta\phi)^2\rangle}{\langle\phi^2\rangle}
 =\frac{\langle a r^2P^2\rangle}{\langle P^2\rangle}
 \le \langle a r^2\rangle
       \frac{\langle aP^2\rangle}{\langle a\rangle\langle P^2\rangle}
 < \langle a r^2\rangle=\Lambda.
$$
The strict inequality uses the positive second Fourier coefficient. The last equality follows by integrating the eigenvalue equation divided by $\phi$ and using periodicity. Differentiating the simple eigenvalue and taking its Rayleigh quotient gives
$t\lambda'(t)=\Lambda+\langle(\partial_\theta\phi)^2\rangle/\langle\phi^2\rangle$,
proving (8).

## 2. When the scaled parameters have positive limits

On any compact subset of $\alpha,u>0$,
$$
 \frac{\mathbb E[\tau\mid y_\tau=+L]}L=\frac1\alpha+o(1),\qquad
 \frac{\mathbb E[\tau\mid y_\tau=-L]}L=\frac1v+o(1).              \tag{9}
$$
For the uphill event use the exponential eigenfunction method as in [Zhang and Cui, §§4–6](https://github.com/DelicateNorman/active-uphill-escape/blob/cdf967daaaec89d997d4d22e6c9ae21a539895cf/proof.md), here on a fixed angular circle. For small real $\delta$ solve $H(p_\delta)-\alpha p_\delta=\delta$ near $p$. The stopped martingale
$$
 e^{-p_\delta y_s-\delta s}\phi(-p_\delta,\theta_s)
$$
has initial mean one. Uniformly on this parameter set the eigenfunctions are bounded above and below by positive constants by compactness. To justify passage to the stopping time for both signs of $\delta$, first use a fixed small $j>0$ such that $H(j)-\alpha j<-c<0$ throughout. The corresponding martingale at bounded stops implies $\mathbb E e^{c\tau}\le C_1 e^{jL}$ by Fatou. Shrink $|\delta|$ so $|\delta|<c$ and $p_\delta>2j$ throughout. The contribution from the downhill wall to the martingale expectation at $\tau$ is then exponentially small. Thus
$$
 \log\mathcal F_-(\delta)=-Lp_\delta+O(1).
$$
The same argument for the root $t_\delta$ near zero of $H(t_\delta)+\alpha t_\delta=\delta$ uses $e^{t_\delta y_s-\delta s}\phi(t_\delta,\theta_s)$. Its uphill term is $O(e^{-p_\delta L+|t_\delta|L})$. Hence $\log\mathcal F_+(\delta)=-Lt_\delta+O(1)$. The logarithms are convex in $\delta$, so bounding the slopes at zero by secants at $\pm L^{-1/2}$ gives (9), since $p_0'=1/v$ and $t_0'=1/\alpha$. With (8) this proves strict ordering in this case.

## 3. Matching for parameters near the axes

In the two remaining regimes assume $L\alpha\to\infty$ and either

- $\alpha\to0$ with bounded $u$, or
- $\alpha\to a>0$ with $u\to0$.

For the first regime use the half-strip lemma in [§1 of the first proof](proof.md). For the second we need its extension near $u=0,\ \alpha=a,\ \delta=0$ with a stronger decay exponent at the left wall. At $u=\delta=0$ the right and left operators are $\partial_z^2\mp\alpha\partial_z+\partial_\theta^2$. The first nonconstant mode has decay exponents
$$
 R_\pm(\alpha,0)=(\sqrt{\alpha^2+4}\mp\alpha)/2 .
$$
Choose right and left weights $\eta_+,\eta_-$ strictly between $0$ and $R_+(a,0)$, and between $a$ and $R_-(a,0)$, respectively. On nonconstant modes the weighted negative operator is coercive since $1-\eta_\pm^2\mp a\eta_\pm>0$. The argument of the lemma applies. On the mean mode, solving $b''\mp a b'=G_0$ by two integrations back from infinity is bounded with these weights. Indeed $(\partial_z-\kappa)^{-1}G=-\int_z^\infty e^{\kappa(z-r)}G(r)\,dr$ is bounded on the weighted space if $\eta+\kappa>0$ for each factor $\kappa=0,\pm a$ used on the respective side. The free constant fits the trace. Perturb as before. This gives the same analytic functionals locally with $\eta_+>0,\eta_->\alpha$ and strict uniform margins.

Let $t_+,t_-$ be the roots of $H(t)+\alpha t=\delta$ near $0,-p$, respectively. Define
$$
 h_\pm(t)=\log\ell_{\pm\alpha,\delta}(\phi(\pm t)),\qquad
 D_-=h_-(t_+)-h_-(t_-),\quad D_+=h_+(t_-)-h_+(t_+),\quad
 Z=e^{-L(t_+-t_-)} .
$$
These logarithms are near zero in the stated regimes. Matching gives
$$
 \begin{aligned}
 \log(\mathcal F_+/\mathcal F_-)
  ={}&-L(t_++t_-)+h_-(t_-)-h_+(t_+)\\
     &+\log(1-Z e^{D_-})-\log(1-Z e^{D_+})+O(u^2 e^{-c_1 L}) .    \tag{10}
 \end{aligned}
$$
The error in (10) permits one $\delta$ derivative at zero, after decreasing $c_1>0$.

**Justification of the relative error.** In the first regime take $|\delta|\le c_2\alpha^2$ with $c_2$ small. The scaled roots $t_\pm/\alpha$ are analytic in $\alpha,\delta/\alpha^2,u$ near the respective branches $0,-1/D$ when the first two arguments vanish. This follows by dividing the equation by $\alpha^2$. In the second regime a small fixed $\delta$ disk suffices. All bounds hold for complex $u$ in a small fixed neighborhood of its real range. In both regimes $\Re(t_+-t_-)\ge c_3\alpha$.

Multiply the unknown on the finite strip by $e^{g y}$ with $g=\alpha/(2D)$ in the first regime and $g=\alpha/2$ in the second. This leaves the projected boundary functionals unchanged in local wall coordinates apart from the scalar boundary factors. The two conjugated modes, normalized separately at their right and left walls, are
$$
 e^{(t_++g)(y-L)}\phi(t_+),\qquad
 e^{(t_-+g)(y+L)}\phi(t_-).
$$
The two real decay rates into the strip are $\Re(t_++g)$ and $-\Re(t_-+g)$. In the first regime they lie between positive constants times $\alpha$ after shrinking the neighborhoods. In the second regime both rates are near $a/2$. The conjugated half-strip decay exponents are $\eta_++\Re g$ and $\eta_--\Re g$, taking $\eta_+=\eta_-=\eta$ from the lemma in the first regime. Each exceeds both interior rates by a fixed positive margin in either regime.

The projected matrix for the normalized modes has diagonal entries $e^{h_+(t_+)}, e^{h_-(t_-)}$ near one and off-diagonal entries $O(e^{-c_3L\alpha})$ after reducing $c_3$. It is uniformly invertible. For unit conjugated boundary data the procedure in §3 of the first proof leaves opposite-wall errors $O(e^{-2\eta_*L})$, where $\eta_*$ is the smaller conjugated half-strip rate. The center error after inversion is $O(e^{-\eta_* L})$. For each wall indicator the interior center mean has magnitude comparable to $e^{-L r_i}$ for its corresponding rate $r_i$. Indeed the other mode's coefficient has the extra factor $e^{-2Lr_i}$, and each angular mode has mean one. Hence errors in the logarithms are exponentially small, also after undoing the scalar conjugation. Taking the exact ratio of the two interior means and factoring the dominant terms gives (10). At $u=0$ the modes solve the scalar problem exactly, and the ratio and projected expressions are even in $u$. Analyticity thus supplies the $u^2$ factor. Cauchy's derivative bound costs at most $O(\alpha^{-2})$ in the first regime, absorbed in the exponential since $L\alpha\to\infty$.

## 4. Resolving the small differences

At $\delta=0$ the first term in (10) has derivative $LB$, since $t_+'=1/\alpha$ and $t_-'=-1/v$. The sign of this term is positive by (8).

**Small scaled drift.** As $\alpha\to0$ the expansion $H(t)=Dt^2-Ct^4+O(u^6 t^6)$ gives
$$
 p=\alpha/D+O(u^4\alpha^3),\quad
 v=\alpha-2Cp^3+O(u^6p^5),\quad B=2C\alpha/D^3+O(u^4\alpha^3).
$$
Uniformly on the small $\delta$ disk, (6) of the first proof gives
$$
 h_\pm(t)=\pm ct+a_2t^2+d\alpha t+O(u^2\alpha^3),\qquad t=t_\pm\ \text{or}\ t_\mp .
$$
All coefficients are $O(u^2)$, by evenness and vanishing at zero activity. Cauchy's estimate gives $O(u^2\alpha)$ for the differentiated remainder. Thus
$$
 \begin{aligned}
 \left.\partial_\delta\big[h_-(t_-)-h_+(t_+)\big]\right|_{\delta=0}
   &=c B+2a_2 p/v-d\alpha(1/v+1/\alpha)+O(u^2\alpha)\\
   &=\frac{w-3w^2/4}{D^2}+O(u^2\alpha)
 \end{aligned}
$$
by (5). Also $D_--D_+=O(u^2\alpha^2)$ on that disk, because the linear terms cancel. The difference of the two logarithms involving $Z$ therefore has derivative $O(u^2 e^{-c_3L\alpha})$ by Cauchy's bound. Altogether
$$
 \Delta_L=LB+\frac{w-3w^2/4}{D^2}
               +O(u^2\alpha+u^2 e^{-c_3L\alpha}).                 \tag{11}
$$
If $u\to0$ the second term is asymptotic to $u^2/2$ and $LB>0$. If $u$ tends to a positive limit, $LB$ tends to infinity since $L\alpha\to\infty$. Thus both cases give positivity.

**Small scaled activity at nonzero scaled drift.** At $u=0$, the half-strip extension for input $\cos\theta$ is $e^{-R_\pm z}\cos\theta$, where
$$
 R_\pm=R_\pm(\alpha,\delta)=(\sqrt{\alpha^2+4+4\delta}\mp\alpha)/2 .
$$
Its derivative in $u$ has mean solving
$(\partial_z^2\mp\alpha\partial_z-\delta)b=-(R_\pm/2)e^{-R_\pm z}$,
so $b=-(R_\pm/2)e^{-R_\pm z}$ by the selected weight. Therefore
$\ell_{\pm\alpha,\delta}(\cos\theta)=u R_\pm/2+O(u^2)$.
Since $\phi(t)=1+ut\cos\theta+O(u^2)$ has mean one for every $u$ and $\ell$ at zero activity annihilates nonconstant modes, evenness gives
$$
 h_\pm(t)=\pm u^2 t R_\pm/2+O(u^4).
$$
The $u=0$ values of $t_+,t_-$ at zero killing are $0,-\alpha$ with derivatives $1/\alpha,-1/\alpha$. The simple roots change by $O(u^2)$ uniformly on the fixed disk. The last logarithms in (10) and their derivatives are $O(u^2 e^{-c_4L})$ there, after shrinking the disk for derivatives. It follows that
$$
 \Delta_L=LB+\frac{u^2}{2}\left(1+\frac{\alpha}{\sqrt{\alpha^2+4}}\right)
                  +O(u^4+u^2 e^{-c_4L})>0
$$
eventually. Here $c_4>0$ and the formula follows by differentiating $-(t_-R_-+t_+R_+)/2$ at zero activity.

## 5. Exhaustion of the parameter range

If Theorem 2 failed for some $K$, take a violating sequence with $L\to\infty$ and pass to a subsequence on which $\alpha,u$ converge in $[0,K]$. If $L\alpha=f$ has a bounded subsequence, Theorem 1 applies. Otherwise $L\alpha\to\infty$. Two positive limits are covered by (9), and the other limits by (10)–(11) and the small-activity calculation. Every case contradicts the violation. This establishes Theorem 2.



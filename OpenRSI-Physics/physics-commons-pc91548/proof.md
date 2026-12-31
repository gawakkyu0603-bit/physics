# The first directional correction for fast angular diffusion

## Result for PC-91548

[Qingyun Qian, #15792](https://github.com/OpenRSI-Foundation/physics-commons/issues/15792) proves the bounded-drift case. Equation (1) in the [fixed proof](https://github.com/QingyunQian/OpenProblemHunter/blob/5a53ed970092d9f7c001df175906674331d17a8c/problems/statistical/PC-091548-fast-rotation-exit-time/submission/solution.md) is equivalent to Theorem 1 here. I claim no novelty for that coefficient or for the bounded-drift estimate. The additional result is Theorem 2 in extension.md. It permits unbounded drift up to $K\sqrt{\nu}$, including simultaneous growth of drift and propulsion and the intermediate regime $f\to\infty$, $f/\sqrt{\nu}\to0$.

Use the original probability law on the interval $(-1,1)$, start at zero with uniform angle, and write
$$
 dX_t=(f+U\cos\theta_t)\,dt+\sqrt2\,dB_t,\qquad
 d\theta_t=\sqrt{2\nu}\,dW_t .
$$
The plus sign is an angular shift by $\pi$. The Brownian motions and the initial angle are independent. Write $T$ for absorption, $F_\pm(q)=\mathbb E[e^{-qT}\mathbf1_{\{X_T=\pm1\}}]$ and $m_\pm=-F_\pm'(0)/F_\pm(0)$. All parameters are positive. The exit time has an exponential tail for each triple, since the bounded drift allows a uniform chance of exiting from every point within one unit of time. Both exits have positive probability by the support of Brownian motion.

**Theorem 1.** Fix any finite $F,K>0$. Uniformly over
$0<f\le F$ and $0<U\le K\sqrt\nu$, set
$$
 u=U/\sqrt\nu,\qquad w=u^2/2,\qquad D=1+w,\qquad
 A(s)=\sqrt s\coth\sqrt s,\quad A(0)=1 .
$$
Then as $\nu\to\infty$,
$$
 \boxed{\displaystyle
 m_--m_+
 =\frac{f}{\nu D^3}
 \left[w A'\left(\frac{f^2}{4D^2}\right)
 +\frac{w^2}{4}\left(7-3A'\left(\frac{f^2}{4D^2}\right)\right)\right]
 +O_{F,K}\left(\frac{fw}{\nu^{3/2}}\right).}                       \tag{1}
$$
In particular the strict comparison holds **simultaneously throughout this range** once $\nu$ is sufficiently large depending only on $F,K$. Indeed $0<A'(s)\le1/3$ on $s\ge0$ by the expansion $A(s)=1+2\sum_{n\ge1}s/(s+n^2\pi^2)$, also derived in [ZC, §2](https://github.com/DelicateNorman/active-uphill-escape/blob/cdf967daaaec89d997d4d22e6c9ae21a539895cf/proof.md). On the relevant compact interval $A'$ has a positive minimum. For fixed $f,U$ the leading difference is $fU^2 A'(f^2/4)/(2\nu^2)$.

This is a partial result. [Theorem 2](extension.md) extends the strict comparison to $0<f,U\le K\sqrt\nu$ for sufficiently large $\nu$. The weak-speed calculation in [ZC, Eq. (2)](https://github.com/DelicateNorman/active-uphill-escape/blob/cdf967daaaec89d997d4d22e6c9ae21a539895cf/proof.md) takes $U\to0$ at fixed $f,\nu$. Its remainder gives no uniform conclusion in the regime of (1). The common effective diffusivity of the two directions alone yields zero difference. The coefficient here includes the absorbing boundary layers and the fourth-order term of the bulk dispersion relation. A cancellation below removes the need to compute any half-strip constants numerically.

## 1. The decaying half-strip problem

Put $\epsilon=\nu^{-1/2}$, $\beta=u\cos\theta$, $\alpha=\epsilon f$ and $\delta=\epsilon^2q$. Angle brackets mean normalized angular integration. At the right wall use $z=(1-x)/\epsilon$, so the backward operator after multiplication by $\epsilon^2$ is
$$
 L_{\alpha,\delta}=\partial_z^2-(\beta+\alpha)\partial_z+
                     \partial_\theta^2-\delta .
$$
For the left wall use $z=(1+x)/\epsilon$, shift the angle by $\pi$ and replace $\alpha$ by $-\alpha$. All half-strip functions below are periodic in $\theta$.

**Half-strip lemma.** For real $|u|\le K$ and $|\alpha|,|\delta|$ sufficiently small there is a bounded functional $\ell_{\alpha,\delta}$ on $H^{3/2}(S^1)$ such that the unique pair $(h,c)$ solving
$$
 L_{\alpha,\delta}h=0,\quad h(0,\cdot)+c=g,\qquad e^{\eta z}h\in H^2((0,\infty)\times S^1)
$$
has $c=\ell_{\alpha,\delta}(g)$. Here $\eta>0$ can be chosen uniformly. Both $h$ and $c$ are bounded linear in $g$ and holomorphic in the parameters in a complex neighborhood of the indicated real set. In particular $\ell_{\alpha,\delta}(1)=1$.

To prove the lemma allow a source $L_{0,0}h=G$ with $e^{\eta z}G\in L^2$. Put $a=\langle h\rangle$, $v=h-a$, $Qh=v$ and $J(z)=\int_z^\infty\langle G(r)\rangle dr$. The equations are precisely
$$
 a'=\langle\beta v\rangle-J,\qquad
 v''+\partial_\theta^2 v-Q(\beta v')-\beta\langle\beta v\rangle
       = QG-\beta J,\qquad v(0)=Qg .                              \tag{2}
$$
Here primes on strip functions denote $z$ derivatives. Tail integration has norm at most $1/\eta$ on the exponentially weighted $L^2$ space by convolution. Conjugate the second equation by $e^{\eta z}$ and change its sign. On the mean-zero space with zero boundary trace the real part of its form at a function $V$ bounds
$$
 \|\partial_z V\|_2^2+\|\partial_\theta V\|_2^2
       -(\eta^2+\eta K)\|V\|_2^2 .
$$
Indeed the first-order $z$ terms have zero real part by integration by parts, and the rank-one term is nonnegative for real $u$. Angular Poincaré gives coercivity for small $\eta$. Lift the prescribed trace in $H^2$ (on Fourier mode $n\ne0$ one can use $e^{-|n|z}$ for the conjugated function). Lax–Milgram gives the zero-trace remainder in $H^1$. Its Laplacian is in $L^2$ by the equation, hence it lies in $H^2$ by odd extension and Fourier transformation. Integrate the first equation back from infinity to get $a$ in the same weighted $H^2$, and set $c=\langle g\rangle-a(0)$. This proves a bounded inverse for the map $(h,c)\mapsto(L_{0,0}h,h(0)+c)$. Bounded perturbation and a Neumann series prove all the lemma's assertions, including uniformity by compactness.

## 2. Eliminating the unknown wall constants

Suppress the two zero subscripts on $L,\ell$. Write $R$ for the angle shift by $\pi$, and set
$$
 \gamma=\frac{u^2}{8}\cos(2\theta),\qquad
 c=\ell(\beta),\quad a_2=\ell(\gamma)-\frac{c^2}{2},\qquad
 d=\left.\partial_\alpha\ell_{\alpha,0}(\beta)\right|_{\alpha=0}.
$$
Let $h$ solve the lemma with $g=\beta$ at zero parameters. Define
$$
 \psi=z+\beta+Rh,\qquad P=z^2/2+z\beta+\gamma .
$$
For the formal adjoint $L^*=\partial_z^2+\beta\partial_z+\partial_\theta^2$ one has $L^*\psi=0$, $\psi(0)=-c$, and $L^*P=D$, since $\partial_\theta^2\gamma=w-\beta^2$. In Green identities we use $\Psi=\psi+c$, which vanishes at zero. The concomitant for test $p$ and solution $v$ is
$$
 \int_0^\infty\langle pLv-vL^*p\rangle\,dz
   =[\langle p v'-p'v-\beta p v\rangle]_{0}^{\infty}.
$$
For $\Psi$ against the decaying solution for arbitrary data $g$ this gives $\langle\Psi'(0)(g-\ell(g))\rangle=0$. Also $\langle\Psi'(0)\rangle=D$ by (2) at zero with $h(0)=\beta-c$, which gives $\langle h'(0)\rangle=w$. Thus
$$
                 D\ell(g)=\langle\Psi'(0)g\rangle .                 \tag{3}
$$

Testing $P$ against $h$ gives
$$
 D\int_0^\infty\langle h\rangle\,dz
 =\langle\gamma h'(0)\rangle-\langle(\beta+\beta\gamma)(\beta-c)\rangle
 =D\ell(\gamma)-w-\frac{w^2}{8}.                                    \tag{4}
$$
We used $R\gamma=\gamma$ and $\langle\beta^2\gamma\rangle=w^2/8$.
The derivative $\dot h$ in $\alpha$ solves $L\dot h=h'$ with $\dot h(0)=-d$. Testing against $\Psi$ yields
$$
 \begin{aligned}
 -Dd &=\int_0^\infty\langle\Psi h'\rangle dz\\
     &=-\int_0^\infty\langle h\rangle dz
        -\langle(\beta+c)(\beta-c)\rangle
        -\tfrac12\langle R(\beta-c)(\beta-c)\rangle\\
     &=-\int_0^\infty\langle h\rangle dz-\tfrac12(w-c^2).
 \end{aligned}
$$
In the second line $R$ is self-adjoint, and all endpoint terms at infinity vanish by exponential decay. These identities imply
$$
 \boxed{a_2-Dd=\frac{w+w^2/8}{D}-\frac w2
                   =\frac{w/2-3w^2/8}{D}.}                        \tag{5}
$$

## 3. Exact modes and matching

Let $\lambda(t)$ be the eigenvalue near zero of $\partial_\theta^2+t\beta$ with eigenfunction $\phi(t)$ of mean one. Analyticity near $t=0$ follows by solving the mean-zero equation with the inverse angular Laplacian and the mean equation $\lambda=t\langle\beta\phi\rangle$ by the implicit function theorem. Reflection gives $R\phi(t)=\phi(-t)$, so $\lambda$ is even. Equating coefficients,
$$
 \phi(t)=1+t\beta+t^2\gamma+O(t^3),\qquad
 H(t):=t^2+\lambda(t)=Dt^2-Ct^4+O(t^6),\qquad C=7w^2/8 .
$$
Indeed the coefficient of $t^3$ solves $\partial_\theta^2\phi_3=w\beta-\beta\gamma$, so $\langle\beta\phi_3\rangle=-w^2+w^2/8$.

The two slow modes are $E(k)=e^{kx}\phi(\epsilon k)$, where $k=k_\pm$ solve
$$
 H(\epsilon k)/\epsilon^2+fk-q=0,\qquad k_\pm=t_0\pm r .
$$
We take the two bounded roots near $b\pm r_0$ with $b=-f/(2D)$, $r_0^2=b^2+q/D$. Their symmetric functions are analytic throughout a fixed complex neighborhood of $|f|\le F, |u|\le K$ real and $q=0$, for small $\epsilon$. Indeed a fixed sufficiently large circle in $k$ surrounds just these two roots by Rouché's theorem, and their power sums are contour integrals of the logarithmic derivative. Uniformly there
$$
 t_0=b+\frac{2Cb}{D}(b^2+r_0^2)\epsilon^2+O(\epsilon^4),\qquad
 r^2=r_0^2+O(\epsilon^2).
$$
The first formula follows by subtracting the two dispersion equations and dividing by $2r$, with continuation at $r=0$.

Define the right and left wall multipliers
$$
 B_+(k)=\ell_{\alpha,\delta}(\phi(\epsilon k)),\qquad
 B_-(k)=\ell_{-\alpha,\delta}(\phi(-\epsilon k)).
$$
Their expansions are
$$
 \log B_\pm(k)=\pm\epsilon ck+\epsilon^2(a_2k^2+dfk)+O(\epsilon^3). \tag{6}
$$
This uses $\ell_{\alpha,\delta}(1)=1$ for all parameters.

Here are details justifying matching and differentiation of the errors. Use the two exact interior solutions
$$
 Y_0=(E(k_+)+E(k_-))/2,\qquad
 Y_1=(E(k_+)-E(k_-))/(2r).
$$
These are holomorphic symmetric combinations with removable coalescence, uniformly bounded in the needed trace norms. Their center means are one and zero. For arbitrary wall data in $H^{3/2}$, match its two projected values under the corresponding functionals (including the shift at the left wall) by a linear combination of $Y_0,Y_1$. The limiting projected matrix has rows
$e^{\pm b}(\cosh r_0,\pm\sinh(r_0)/r_0)$, so the inverse stays uniformly bounded after shrinking the complex neighborhood. Add the two half-strip solutions of §1 for the remaining traces. Their scalar components are zero by construction. This solves the equation exactly, leaving only the opposite-wall traces with operator norm $O(e^{-2\eta/\epsilon})$ on the boundary data space. The trace bound follows by translating a unit strip and using the weighted $H^2$ bound. Iterating on these errors by a Neumann series gives the exact solution, whose center mean differs from the original interior coefficient by $O(e^{-\eta/\epsilon})$. For real $q\ge0$ sufficiently small the solution gives the stopped transform by the backward equation and Itô's formula, with regularity by ellipticity. This construction supplies a holomorphic continuation near $q=0$ with uniform bounds.

For constant right or left boundary indicators, taking the ratio of the two interior coefficients by the two-by-two inverse now gives
$$
 \frac{F_+(q)}{F_-(q)}=
 \frac{e^{-k_-}B_-(k_-)-e^{-k_+}B_-(k_+)}
      {e^{k_+}B_+(k_+)-e^{k_-}B_+(k_-)}
 +O(e^{-\eta/\epsilon}).                                         \tag{7}
$$
Both differences are understood after division by $2r$. The divided denominator tends to $e^b\sinh(r_0)/r_0$, with the quotient extended at zero. The transforms tend to $e^{\mp b}/(2\cosh r_0)$ for the respective signs. All three limits are positive for real parameters at $q=0$, so they stay bounded away from zero and admit analytic logarithms on sufficiently small complex neighborhoods.

## 4. The directional term

Insert (6) into (7). The linear terms replace the common length by $1+\epsilon c$. The even-order correction is the same polynomial $P_2(k)=a_2k^2+dfk$ on both sides. Its average at the roots cancels from the logarithm, and its half-difference is $r(2a_2t_0+df)$. Thus
$$
 \log(F_+/F_-)=-2(1+\epsilon c)t_0
     -2\epsilon^2 A(r_0^2)(2a_2 b+df)+O(\epsilon^3).
$$
Divided differences justify the same bound at a double root, since the multiplier expansions are holomorphic on a larger $k$ disk. Differentiating at $q=0$ gives
$$
 m_--m_+=
 \epsilon^2 f\left[\frac{2C}{D^3}
       +\frac{2A'(b^2)}{D^2}(a_2-Dd)\right]+O(\epsilon^3).
$$
All estimates hold on fixed complex neighborhoods, so Cauchy's estimates apply to the remainder. The exact difference and the displayed term are odd in $f$, even in $u$, and vanish at $u=0$ by the passive formula. Therefore the remainder is $O(fu^2\epsilon^3)$ uniformly, by dividing out the removable factors at zero or using the mixed derivative bound. Substitution of (5) and $C=7w^2/8$ proves (1).

## Sources and scope

The [problem and discussion](https://github.com/OpenRSI-Foundation/physics-commons/issues/15652) specify expert review. The [pinned manuscript](https://github.com/DelicateNorman/active-uphill-escape/blob/cdf967daaaec89d997d4d22e6c9ae21a539895cf/proof.md) supplies the comparison target, the notation $A$, and the weak-speed cross-check. [Tasinkevych, Le and Ryabov, §IV.1 and Appendix C](https://arxiv.org/html/2609.27425v1) discuss sequential weak-persistence and fast-relaxation limits, where the displayed leading corrections are common to both directions. Their reweighted path symmetry concerns a different expectation. The argument above treats the original conditional means. It uses standard analytic and elliptic facts as indicated. It gives no explicit threshold for $\nu$ and leaves the all-parameter conjecture open.

# PC-91548 · Relative matching errors near the two axes

Yohtaro Soga · Supplement to [#15803](https://github.com/OpenRSI-Foundation/physics-commons/issues/15803), [Theorem 2, §3 and (10)](https://github.com/gawakkyu0603-bit/physics/blob/a45713071ebec3a5010b4ea0dd977c89d40d9de3/OpenRSI-Physics/physics-commons-pc91548/extension.md). The bounded-drift formula in Theorem 1 is due to [Qingyun Qian, #15792](https://github.com/OpenRSI-Foundation/physics-commons/issues/15792).

Write $L=\sqrt\nu$, $\alpha=f/L$, $u=U/L$, $\delta=q/\nu$. Assume $L\alpha\to\infty$. We justify the $O(u^2e^{-cL})$ error in (10), including one $\delta$ derivative at zero. The issue is that the uphill transform itself can be exponentially small.

**Weighted inverse.** For $\alpha\to0$, $|u|\le K$, use the [half-strip lemma, §1](https://github.com/gawakkyu0603-bit/physics/blob/a45713071ebec3a5010b4ea0dd977c89d40d9de3/OpenRSI-Physics/physics-commons-pc91548/proof.md) with equal weights $\eta_\pm=\eta$. For $\alpha\to a>0$, $u\to0$, index the right and left walls by $j=+1,-1$, shifting the left angle by $\pi$. At $(\alpha,u,\delta)=(a,0,0)$ choose

$$
 0<\eta_+<(\sqrt{a^2+4}-a)/2,\qquad
 a<\eta_-<(\sqrt{a^2+4}+a)/2 .
$$

On nonconstant modes conjugating the negative operator by $e^{\eta_j z}$ gives real form
$\|V_z\|^2+\|V_\theta\|^2-(\eta_j^2+ja\eta_j)\|V\|^2$
for zero trace, coercive by angular Poincaré. Lift the trace and use the lemma's $H^2$ estimate. On the mean mode invert $\partial_z(\partial_z-ja)$ using
$T_b G=-\int_z^\infty e^{b(z-r)}G(r)\,dr$ for $b=0,ja$. The weighted $L^2$ norm of $T_b$ is bounded by $(\eta_j+b)^{-1}$ by convolution, and $\partial_zT_b=I+bT_b$. Thus the composition maps into weighted $H^2$. The weights exclude both homogeneous solutions, and the free scalar fits the mean trace. This bounded inverse persists holomorphically by a Neumann series.

**Uniform margins.** Multiply the solution by $e^{gy}$. Put $r_+=t_++g$, $r_-=-t_--g$ for the complex rates. For small drift use $g=\alpha/(2D)$, $D=1+u^2/2$, on $|\delta|\le d\alpha^2$. Substitution $t=\alpha s$ gives $Ds^2+s+O(\alpha^2)=\delta/\alpha^2$, with simple limiting roots $0,-1/D$ at zero right side. Hence $\Re r_\pm\asymp\alpha$ for small fixed $d$. Near $a$ take $g=\alpha/2$, $|\delta|\le d$ and use the simple roots $0,-a$ at the base point. Both rates are then near $a/2$. In either case on a fixed complex neighborhood of the relevant real $u$ range,

$$
 \eta_*=\min_j(\eta_j+j\Re g)>\max_j\Re r_j+c_0
$$

for some fixed $c_0>0$ after shrinking neighborhoods. Indeed the conjugating factor at distance $z$ from wall $j$, relative to that wall, is $e^{-jgz}$.

**Two columns.** Put $b_{ij}=\exp h_i(t_j)$, $Z=e^{-L(r_++r_-)}$. The two wall-normalized modes have center means $e^{-Lr_j}$. The projected matrix and the resulting center mean for a unit *conjugated* indicator at wall $j$ are

$$
 P=\begin{pmatrix} b_{++}& e^{-2Lr_-}b_{+-}\\
 e^{-2Lr_+}b_{-+}& b_{--}\end{pmatrix},\qquad
 C_j=e^{-Lr_j}\frac{b_{-j,-j}-Zb_{-j,j}}{\det P}.
$$

All $b_{ij}$ are near one and $Z=o(1)$ uniformly. Thus $P^{-1}$ is bounded and $|C_j|\asymp e^{-L\Re r_j}$. The remaining wall traces are bounded in $H^{3/2}$ and have zero projection. Their half-strip extensions contribute $O(e^{-\eta_*L})$ at the center and $O(e^{-2\eta_*L})$ in opposite trace norm by the translated unit-strip trace estimate. Iterating the latter operator gives a convergent Neumann series. Restoring the physical boundary values therefore gives

$$
 \mathcal F_j=e^{jgL} C_j(1+E_j),\qquad |E_j|\le C e^{-c_0 L}.
$$

Uniqueness for real $\delta\ge0$ identifies the solution with the stopped transform and provides its local analytic continuation. The ratio of the displayed leading terms gives (10) exactly without its remainder. Each relative error is even in $u$ by the angular half-turn and zero at $u=0$, where the two modes solve the scalar problem. Cauchy's estimate on a fixed $u$ disk gives $E_j=O(u^2e^{-c_0L})$ near zero, and the same bound away from zero follows directly. The two logarithmic errors inherit this bound. One $\delta$ derivative costs at most $O(\alpha^{-2})$ or $O(1)$ respectively, absorbed by reducing the exponent since eventually $\alpha^{-2}\le L^2$. This proves the claimed estimate without a lower bound on $u$ or its ratio to $\alpha$.

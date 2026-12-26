# Sharp recovery of incompressible plane deformations by graphical mean curvature flow

**Yohtaro Soga** (Independent researcher)

## 1. The result and the input from the proposal

The answer to [PC-91011, Zhang and Cui, #9031](https://github.com/OpenRSI-Foundation/physics-commons/issues/9031) is **yes**. Let $H=\{x_2<0\}$, $F=\operatorname{diag}(\lambda,\lambda^{-1})$, $0<\lambda\le1$. Let $f:\overline H\to\mathbb R^2$ be Lipschitz, one-to-one off a null set, of Jacobian one almost everywhere, and equal to $Fx$ off a bounded set. Set $M=\operatorname{ess\,sup}_H\|Df\|_{\rm op}$. There are smooth maps on neighborhoods of $\overline H$, exactly of Jacobian one there and injective on $\overline H$, equal to $Fx$ on $\overline H$ off a common bounded set, converging uniformly to $f$ and strongly in gradient in $L^2(H)$, with peak operator norms tending to $M$.

I use **Theorem A** of [Zhang and Cui's fixed proof, Sections 1–10](https://github.com/DelicateNorman/peak-stretch/blob/d5eb30c014425798c03cdfef66452a35b8f60111/proof.md). This is a substantive input. It supplies smooth recoveries $f_i$ with the required support and both convergences and a common, possibly much larger, gradient bound. I also use the interior embedding of $f$ (their Section 2, by quasiregular openness and almost-everywhere injectivity). The new argument upgrades **any** such bounded recovery to a sharp one. Neither a rate of strong convergence nor interior vanishing mean oscillation is needed.

The graph is evolved in four-dimensional Euclidean space. Three properties work together. Graph area detects the peak when the Jacobian is one. Excess graph area obeys a heat inequality. Finally the unit Jacobian persists to arbitrarily high accuracy in the interior even though it is broken in an auxiliary extension. A vertical change of variables makes the result exact. There is no assertion about the value of the related energy threshold in [PC-90136](https://github.com/OpenRSI-Foundation/physics-commons/issues/1698).

## 2. Uniform estimates on entire graphs

We give details of the flow estimates, particularly uniformity as the area ratio approaches one. Write $X=(x,u(x,t))$, $g=I+Du^T Du$, $v=\sqrt{\det g}$, $J=\det Du$, and $A,\mathcal H$ for the second fundamental form and mean curvature vector. Use the graph equation
$$
 u_t=g^{ij}\partial_{ij}u .
$$
For scalar quantities pulled back to graph coordinates the operator of normal time derivative minus the intrinsic Laplacian becomes $\mathcal L=\partial_t-g^{ij}\partial_{ij}$. Indeed the tangential velocity of this parametrization cancels the connection term, as is also seen by applying the two operators to the horizontal coordinates.

**Flow estimate.** Start with an entire smooth graph over $\mathbb R^2$ with bounded derivatives of all positive orders, $|J|\le1$, $v\le V$. It admits a smooth graphical flow through time one with
$$
 |J|\le1,\quad v\le V,\quad \mathcal L v\le-\kappa v |A|^2,\quad
 |D^k u|\le C_k(V)t^{-(k-1)/2}\quad(k\ge2),             \tag{1}
$$
where $\kappa=1-1/\sqrt2$. Also $\eta=(1-J)/v$ satisfies $\mathcal L\eta=Q\eta$, $0\le Q\le2|A|^2$. The constants in (1) are independent of all initial derivative bounds beyond the first.

For a strict uniform gap $|J|\le1-\epsilon$, [Savas-Halilaj and Smoczyk, Theorem 5.3](https://arxiv.org/abs/2403.10739) applies. Their area-decrease quantity in dimension two is positive uniformly under this hypothesis and the slope bound. We derive our estimates directly up to equality. For local existence use their Proposition 2.1 and the construction in [Chau, Chen and He, proof of Proposition 5.1](https://arxiv.org/pdf/0902.3300#page=15) for general graphical data. In detail, the increment $u-u_0$ starts at zero and solves a uniformly parabolic system in bounded parabolic Hölder spaces on a short slab, since all positive derivatives of $u_0$ are bounded and the inverse metric is uniformly positive there. Global parabolic estimates for this increment and its differentiated equations give bounded spatial derivatives of every positive order on a shorter closed slab including time zero. This justifies working on compact time slabs with bounded geometry, also in the restart below. No initial slab length uniform in the higher derivatives is required.

### The angle identities

Write $\omega_1,\omega_2$ for the oriented area forms of the two coordinate planes. The two angle functions $*(\omega_1\pm\omega_2)=(1\pm J)/v$ solve scalar equations with potential a sum of squares as in [Wang, Proposition 2.1 and (2.1)](https://arxiv.org/abs/math/0110020). For clarity, in positively oriented tangent and complementary normal frames, let $h^\alpha_{ik}$ denote the components of $A$ and $D=\sum_k(h^1_{1k}h^2_{2k}-h^1_{2k}h^2_{1k})$. For either sign the potential is $|A|^2\mp2D$. This follows by differentiating a parallel two-form on the tangent frame. Its heat operator gives $|A|^2$ times its tangential value minus $2D$ times its normal value. The latter is respectively plus or minus its tangential value. Both potentials lie in $[0,2|A|^2]$. Thus $|J|\le1$ persists by the maximum principle.

In singular frames use signed diagonal slopes $\lambda_1,\lambda_2$ with $\lambda_1\lambda_2=J$, tangent vectors $(e_i,\lambda_i e_i')/\sqrt{1+\lambda_i^2}$ and corresponding normals $(-\lambda_i e_i,e_i')/\sqrt{1+\lambda_i^2}$ in oriented bases. Then $\nabla_k\log v=\lambda_1 h^1_{1k}+\lambda_2 h^2_{2k}$ in the orthonormal tangent frame. Adding the angle equations gives $\mathcal L(1/v)=(|A|^2-2JD)/v$. Consequently
$$
 -\mathcal L\log v
 =|A|^2+\sum_k\big(\lambda_1^2(h^1_{1k})^2+\lambda_2^2(h^2_{2k})^2
                   +2J h^1_{2k}h^2_{1k}\big)
 \ge \kappa |A|^2 .                                      \tag{2}
$$
Indeed the only mixed pairs are $(h^1_{12},h^2_{11})$ and $(h^1_{22},h^2_{12})$, with weights $(2,1)$ and $(1,2)$ in $|A|^2$. The inequality $2|ab|\le(2a^2+b^2)/\sqrt2$ applies, also with the weights reversed. This gives (1) for $v$, hence the uniform slope bound. The maximum principles on the plane on any compact smooth time slab follow by adding a small growing quadratic spatial barrier after bounding the zero-order term.

### Curvature without a strict gap

For each smooth flow as above we claim $t|A|^2\le C(V)$. We recall the argument in detail to avoid using an estimate with a constant that deteriorates at $J=1$. For a center $(Y,T)$ put
$$
 \rho_{Y,T}(X,t)=\frac1{4\pi(T-t)}\exp\left(-\frac{|X-Y|^2}{4(T-t)}\right).
$$
Use Huisken's weighted identity, with $d\mu=v\,dx$,
$$
 \frac{d}{dt}\int w\rho\,d\mu
 =\int \left[\mathcal L w-
 w\left|\mathcal H+\frac{(X-Y)^\perp}{2(T-t)}\right|^2\right]\rho\,d\mu .  \tag{3}
$$
It follows by differentiating the Gaussian in normal motion, using $\partial_t d\mu=-|\mathcal H|^2d\mu$ and integrating the intrinsic Laplacian by parts. Cutoffs can be removed by Gaussian decay and bounded geometry on each compact time slab. For $w=1,v$ the integrals are bounded by $V,V^2$ by horizontal projection.

If the claim fails, take flows and times $T_i$ with $\sup_{0\le t\le T_i}t|A|^2\to\infty$. Choose points and times $t_i$ realizing at least half this supremum, and rescale about their space-time positions by $Q_i=|A|(x_i,t_i)$, so space is multiplied by $Q_i$ and time by $Q_i^2$. The new flows on $[-t_i Q_i^2/2,0]$ have $|A|\le2$ and $|A|(0,0)=1$, with the marked point at the origin.

Uniform curvature and slope bounds give smooth compactness away from the initial time. Here are details also used for (1). The derivative inequalities of [Savas-Halilaj and Smoczyk, Lemma 2.4](https://arxiv.org/abs/2403.10739) bound $\mathcal L|\nabla^j A|^2$ by $-2|\nabla^{j+1}A|^2$ plus a constant times
$\sum_{a+b+c=j}|\nabla^a A||\nabla^b A||\nabla^c A||\nabla^j A|$.
If lower derivatives are bounded, the sum is at most $C(1+|\nabla^j A|^2)$. On a time interval of length at most one starting at $s$, apply the maximum principle to
$(t-s)|\nabla^j A|^2+B|\nabla^{j-1}A|^2$ with $B$ large. The right hand side is bounded above by a constant independent of the initial $j$th derivative. Induction on nested intervals bounds all derivatives on later subintervals. The normal projection of $(0,D^2u)$ gives the coordinate second fundamental form, so $|D^2u|\le C(V)|A|$. Differentiating gives the higher bounds inductively since the projection on vertical vectors has uniformly bounded inverse and the connection terms use lower derivatives. The graph equation bounds time derivatives as well.

Pass to an entire ancient graph on $(-\infty,0]$ with the same slope bound, curvature at most two, and curvature one at the origin. Bound the height on compact sets by the equation and the marked point. By (2)–(3) at $(0,0)$,
$$
 \int_{-\infty}^{-1}\int |A|^2\rho_{0,0}\,d\mu\,dt<\infty .
$$
Rescale by $1/R$ with $R\to\infty$. On times $[-2,-1]$ the corresponding integral tends to zero by scaling. Choose a slice $\tau_R$ in this interval with spatial integral tending to zero. The rescaled heights at horizontal zero are bounded uniformly there. Indeed on any such graph with slope bound $B_0$ in Frobenius norm the scalar comparison principle gives
$$
 |u(x_0,t)-u(x_0,s)|\le 2B_0\sqrt{t-s}\quad(s<t).            \tag{4}
$$
Apply it to the squared distance from $u(x_0,s)$, initially bounded by $B_0^2|x-x_0|^2$, with supersolution $B_0^2(|x-x_0|^2+4(t-s))$. Polynomial growth on finite slabs permits a higher-power barrier. The bound is unchanged by rescaling.

The Gaussian is now bounded below on each compact horizontal disk on these slices. Thus $\int |D^2u|^2\to0$ locally. After passage to a subsequence the slices converge locally uniformly and strongly in gradient in $L^2_{\rm loc}$ to an affine plane by Poincaré and the slope bound. Also $\tau_R$ has a limit in $[-2,-1]$. Their Gaussian masses converge to the Gaussian mass of this plane, at most one, by the uniform horizontal Gaussian tail. But the ancient flow's Gaussian mass at the marked point is nonincreasing and tends to one at time zero by smoothness. It follows that it is identically one. Equality in (3) gives $\mathcal H+X^\perp/(-2t)=0$ at every negative time. Dilating each slice by $1/\sqrt{-t}$ therefore gives zero normal velocity, hence a fixed graph. Any nonzero curvature on this fixed graph would yield unbounded curvature toward zero, contrary to $|A|\le2$. This contradicts the marked curvature.

This proves the claim. Applying the derivative argument on rescaled intervals $[t/2,t]$ gives the remaining estimates of (1). For the non-strict initial inequality one may start the short-time flow directly. On a finite maximal interval with bounded geometry on compact time slabs the estimates just proved preclude breakdown at its positive endpoint. All spatial derivatives of positive order are then bounded on the last half, and time derivatives are bounded there by the equation. The limiting map is smooth with the same bounds and can be restarted by Proposition 2.1. This proves the flow estimate also in the equality case.

## 3. Moving the edge and keeping the determinant

Fix $0<a<1$, and write $H_b=\{x_2<b\}$. Translate the given map by
$$
 f^a(x)=f(x-a e_2)+a F e_2,\qquad x\in H_a.
$$
Use the same shift on the approximants $f_i$ of Section 1. All shifted perturbations are supported within a common radius $R$, independent of $i$ and $a$, on their respective domains. Extend the smooth shifted maps to the full plane by starting the flow at
$$
 u_i(x,0)=f_i(x_1,\psi(x_2)-a)+a F e_2 ,
$$
where $\psi(y)=y$ for $y\le a/2$, $0\le\psi'\le1$, and $\psi$ is constant below the value $a$ for $y\ge3a/4$. Such a function is obtained by smoothing a downward change in slope from one to zero strictly inside $(a/2,3a/4)$. The entire initial maps have bounded derivatives of each positive order for fixed $i,a$, including where the extension is constant in the vertical variable. They satisfy $J=\psi'$ and $v\le V$ for one $V$ independent of $i,a$. Apply (1).

Here is a uniform barrier for the error caused by the extension. Suppress the index $i$. Set $d=a/2-x_2$. By (1) we have $0\le Q\le C/t$ in the equation for $\eta$. Put $\beta=1/8$ and choose $L$ so large that $(\beta-4\beta^2)L^2\ge C$. In $d\ge L\sqrt t$ use
$$
 B(x,t)=\exp\big(\beta L^2-\beta d^2/t\big).
$$
Indeed
$$
 \frac{\mathcal L B}{B}
 =(\beta-4g^{22}\beta^2)\frac{d^2}{t^2}+\frac{2g^{22}\beta}{t}
 \ge C/t .
$$
At the moving boundary $B=1\ge\eta$ because $\eta$ is the evaluation of a Kähler form on an oriented orthonormal pair. At $t=0$, $\eta$ vanishes throughout $d\ge0$. For the comparison principle the potential is bounded all the way to zero for **each fixed** smooth initial map, though that bound can depend on the index. The upper boundary limit of $\eta-B$ at $t=d=0$ is nonpositive by continuity of $\eta$. The ordinary maximum principle with a growing spatial barrier therefore gives $\eta\le B$. The displayed choice of $B$ itself is uniform.

It follows on $H_{3a/8}$ that $J=1+O_a(e^{-c_a/t})$ for small positive $t$, with constants independent of $i$. On $H_{a/3}$ we have in addition $|DJ|=O_a(e^{-c'_a/t})$. To see this, (1) bounds $D^2J$ by $C/t$. Use first differences on a length $e^{-c_a/(2t)}$ and Taylor's estimate. Below, all small-time bounds are uniform in $i$ for fixed $a$.

## 4. Peak, convergence and support

Set $V_*=M+1/M$. For a two by two matrix of determinant one the graph volume factor is $\sigma+1/\sigma$, where $\sigma\ge1$ is the larger singular value. Initially on $H_{a/2}$, the excess $(v_i-V_*)_+$ tends to zero in $L^1$: there is strong gradient convergence, the initial slopes are bounded, and this excess vanishes beyond radius $R$. Write $\varepsilon_i$ for this norm. The function $(v-V_*)_+$ is a nonnegative subsolution by (1), using smooth convex nondecreasing approximations. Apply (3) with final center $(x,u(x,t))$ and final time $t$, using that the weighted integral tends to the value of the subsolution at a smooth final point. Dropping the vertical part of the initial Gaussian gives
$$
 (v_i(x,t)-V_*)_+
 \le\frac{V}{4\pi t}\varepsilon_i+C_a e^{-c_a/t},
 \qquad x\in H_{a/3}.                                      \tag{5}
$$
The last term bounds the horizontal tail above $a/2$. Choose $t_i\downarrow0$ slowly enough that $\varepsilon_i/t_i\to0$, for instance using the square root of the tail supremum plus $1/i$. Use $u_i$ from now on at this time. Since $J_i\to1$ uniformly there, (5) gives $\|Du_i\|_{\rm op}\le M+o(1)$ on $H_{a/3}$ by compactness of the bounded matrices. Equation (4) and the initial convergence give uniform convergence to $f^a$ on this strip.

For strong convergence consider any smooth compactly supported real cutoff $\chi$ in $H_{a/3}$. The first variation of area applied to the ambient function $\chi(x)^2$ gives
$$
 \frac d{dt}\int \chi^2\,d\mu
 =\int (2\chi\,D\chi\cdot\mathcal H_x-\chi^2|\mathcal H|^2)\,d\mu
 \le V\int |D\chi|^2\,dx,
$$
where $\mathcal H_x$ is the horizontal component. This uses the normal velocity, and the integrals have compact horizontal support. At time $t_i$ we may replace $v_i$ by $\Phi(Du_i)=\sqrt{2+|Du_i|_{\rm F}^2}$ with error $o(1)$, since $v_i^2=1+|Du_i|_{\rm F}^2+J_i^2$. Initially this replacement is exact. Consequently
$$
 \limsup_i\int \chi^2\Phi(Du_i)\,dx\le\int\chi^2\Phi(Df^a)\,dx .
$$
Uniform convexity of $\Phi$ on bounded sets and local weak gradient convergence imply strong local $L^2$ gradient convergence by subtracting the affine tangent of $\Phi$ at $Df^a$.

Restore the prescribed support before restoring area. On the annulus $R+1\le |x|\le R+2$ in $H_{a/4}$, $u_i-Fx$ and its first two derivatives are exponentially small in $1/t_i$. Indeed apply (3) to $|u-Fx|^2$, a subsolution since the ambient linear functions restricted to the flow solve the heat equation. Its initial values vanish near the annulus in $H_{a/3}$ and are bounded by $C(1+|x|^2)$ elsewhere. The initial horizontal Gaussian gives an exponential bound, also on a slightly enlarged annulus still separated from both the perturbation and the extension. Polynomial bounds on higher derivatives from (1) imply the derivative assertions on the original annulus by finite differences as in Section 3, shrinking the annulus twice. The polynomial growth in this application of (3) is harmless by Gaussian decay.

Choose a smooth radial cutoff $\zeta$ equal to one through radius $R+1$ and zero beyond $R+2$. On $H_{a/4}$ set $w_i=Fx+\zeta(u_i-Fx)$. The support, uniform convergence, strong gradient convergence, and peak bound now hold there, with
$$
 \|J(w_i)-1\|_{C^1(H_{a/4})}\to0,\qquad J(w_i)=\det Dw_i .
$$
Here the strong gradient statement uses a compact subset of $H_{a/3}$ containing the truncated perturbation within $\overline H_{a/4}$.

## 5. Exact area and global injectivity

On $H_{a/4}$ define
$$
 S_i(x)=\left(x_1,\ x_2+\int_{-\infty}^{x_2}\big(J(w_i)(x_1,s)-1\big)\,ds\right).
$$
This map is uniformly $C^1$-close to the identity since the integrand has bounded support and tends to zero in $C^1$. Its Jacobian is $J(w_i)>0$ for large $i$, and it is strictly increasing along vertical lines. Its image contains $H_{a/8}$ for large $i$. Thus $W_i=w_i\circ S_i^{-1}$ there is smooth with determinant exactly one. It has the required peak bound and converges uniformly to $f^a$. The correction is supported in a fixed rectangle on $H_{a/8}$, uniformly even as $a$ varies, because it is zero far below and at large horizontal distance. Strong gradient convergence follows by the chain rule and change of variables. For $Df^a\circ S_i^{-1}-Df^a$ subtract $F$ and approximate the remaining gradient on the larger strip in $L^2$ by continuous functions of compact support, using the bounded Jacobians.

To see injectivity on $\overline H$, suppose two distinct points have the same image along a subsequence. They remain in a common compact set by the affine exterior and uniform bounds there and on the perturbation. Passing to limits gives the same preimage $x$ under the embedding $f^a$ on $H_a$. Take a closed ball centered at $x$ inside $H_{a/8}$. The degree of $f^a$ on the ball about $f^a(x)$ has absolute value one and the boundary image stays a positive distance away. Uniform convergence gives the same degree for $W_i$ about the common image for large $i$. Both preimages are inside the ball, each with positive local degree, a contradiction.

Finally let $a\downarrow0$. On $H$, $f^a\to f$ uniformly and strongly in gradient in $L^2$ by translation continuity applied to $Df-F$ with zero extension. Choose one sufficiently late $W_i$ for each $a$, with both errors and positive peak excess tending to zero. The support stays in a common bounded set. Testing differences of values on the convex half-plane gives the reverse lower bound on the limiting peak. This proves the statement.

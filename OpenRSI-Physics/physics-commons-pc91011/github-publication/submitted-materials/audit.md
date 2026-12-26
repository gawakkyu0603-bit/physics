# Technical audit of PC-91011

**Assessment.** I found no blocking error in the sharp recovery argument. The proof uses the bounded recovery in [Zhang and Cui, Theorem A](https://github.com/DelicateNorman/peak-stretch/blob/d5eb30c014425798c03cdfef66452a35b8f60111/proof.md). Its statement supplies the common support, uniform first derivative bound and both convergences used here. Their interior embedding argument applies before moving the edge. I checked the main construction in their Sections 2–10, including the scale of the divergence lift, without independently reproving the quasiconformal inputs.

## Flow at equality

In [Savas-Halilaj and Smoczyk, Sections 4–5](https://arxiv.org/pdf/2403.10739#page=13), $p=(1-J^2)/v^2$. Theorem 5.3 requires a positive uniform lower bound on $p$ and does not cover the actual initial graphs. The short-time argument works at equality. For precision about bounds on a whole time slab, [Chau, Chen and He, Proposition 5.1 and its proof](https://arxiv.org/pdf/0902.3300#page=15) construct $u-u_0$ in a global parabolic Hölder space and bootstrap. That proposition covers general vector-valued graphs. The frozen extensions have bounded derivatives of every positive order for each fixed input.

[Wang's equation (2.1)](https://arxiv.org/pdf/math/0110020#page=4) uses the orientation of each Kähler form. In a common product orientation the potentials are $|A|^2\mp2D$. The two remaining mixed terms in $-\mathcal L\log v$ involve disjoint pairs with weights $(2,1)$ and $(1,2)$. After subtracting $(1-1/\sqrt2)|A|^2$ and discarding nonnegative slope squares, the two blocks have positive diagonal entries and determinant $1-J^2$. Thus the coercivity survives both signs of equality.

The curvature contradiction uses [the weighted formula (1.1) and Lemma 2.4](https://arxiv.org/pdf/2403.10739). Choosing half the supremum of $t|A|^2$ gives rescaled curvature at most two on the last half interval. The derivative induction starts away from its left endpoint. In the ancient limit, the weighted curvature integral on $[-2R^2,-R^2]$ tends to zero and is invariant under parabolic rescaling. Estimate (4) controls vertical displacement on the selected slices. The resulting local Hessian decay gives a single affine graph by Poincaré, and the horizontal Gaussian controls the tails. Its mass is at most one even for an offset plane. Monotonicity and density one at the smooth marked point force equality. Any curved shrinking slice would violate the uniform curvature bound near time zero.

## Recovery and verification limits

The moving-boundary comparison uses a bounded potential at time zero separately for each smooth input. Only the supersolution needs uniform constants. The localized area inequality yields strong gradient convergence since the least Hessian eigenvalue of $\sqrt{2+|P|^2}$ is $2(2+|P|^2)^{-3/2}$. The annular cutoff precedes the vertical correction, whose support can extend upward but stays bounded on the working strip. Positive local degrees then exclude collisions even on the original edge, which lies inside the shifted domain. Taking the shift to zero last avoids any uniform separation assumption at contact.

The auxiliary checks reproduced 35 signed slope pairs, 735 polarization samples, barrier coefficient $1/16$ and 744 restoration cases. These verify algebraic examples only. The audit is analytic and provides no formal certification or priority determination.

---

# Independent technical audit of sharp area-preserving recovery for PC-91011

**Finding.** I found no blocking defect in the five-section proof. It addresses the full [problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/9031), including possible self-contact at the edge and the peak measured in the reference coordinates. The argument uses the bounded recovery from [the proposal, Theorem A and §§2–10](https://github.com/DelicateNorman/peak-stretch/blob/d5eb30c014425798c03cdfef66452a35b8f60111/proof.md). I checked the input hypotheses and conclusions against the supplied proof. That theorem supplies the common support, both convergences and a uniform slope bound. The sharp bound requires the additional argument under review.

## The flow at equality

The [short-time construction, Proposition 5.1](https://arxiv.org/pdf/0902.3300#page=15), uses the bounded increment from the initial graph. This permits linear growth in height and yields bounded geometry on a short closed time interval for each initial graph. The [curvature derivative inequality, Lemma 2.4](https://arxiv.org/pdf/2403.10739#page=6), applies without a strict area gap. The proof derives its own positive-time bounds. This distinction matters because the extension has $J=1$ on a half-plane.

I independently checked the signs in the [angle evolution, equation (2.1)](https://arxiv.org/pdf/math/0110020#page=4), directly from the graph equation. Write $P=Du=\operatorname{diag}(r,s)$ at the point, $G=(I+P^TP)^{-1}$, $B_k=\partial_kP$ and $\phi=\log v$. Then
$$
(\mathcal LP)_{\alpha k}=(\partial_k G):D^2u_\alpha,\qquad
\partial_kG=-G(B_k^TP+P^TB_k)G.
$$
For $q=\phi,J$ use $\mathcal Lq=Dq[\mathcal LP]-\sum_k G_{kk}D^2q[B_k,B_k]$. Here $D\phi[B_k]=(PG):B_k$, $D^2J[B_k,B_k]=2\det B_k$ and
$$
D^2\phi[B_k,B_k]=\operatorname{tr}(GB_k^TB_k)
 +\tfrac12\operatorname{tr}((\partial_kG)(B_k^TP+P^TB_k)).
$$
These give $v\mathcal L((1\pm J)/v)=(1\pm J)(|A|^2\mp2D)$ in the manuscript's frames. I checked the residuals by exact integer arithmetic. Multiplication by $[(1+r^2)(1+s^2)]^3$ clears the denominators and leaves degree at most ten in each slope, homogeneous quadratic in the six independent Hessian entries. All $11^2\cdot21=2541$ tests vanished using slopes from $-5$ to $5$ and Hessian basis vectors and their pairwise sums. Interpolation and polarization cover the full identities. The supplied auxiliary checks also passed.

The two mixed terms in $-\mathcal L\log v$ consume at most $1/\sqrt2$ of the corresponding curvature squares because each pair contains one off-diagonal component counted twice. Thus coercivity survives $|J|=1$. The curvature contradiction also survives rescaling. For the ancient graph, (3) with $w=v$ bounds the past weighted curvature integral by $V^2/\kappa$. Its tail on $[-2R^2,-R^2]$ vanishes. Estimate (4) keeps the rescaled slices within bounded height over each fixed disk. The small weighted integral on a selected slice then forces the Hessians to vanish locally in $L^2$ along the sequence. The slope bound supplies a uniform horizontal Gaussian tail, so the limiting Gaussian mass is at most one. Smooth density one at the marked point forces equality throughout. A shrinking graph with bounded curvature through time zero must be flat, contradicting the normalization. These estimates permit continuation at any positive finite endpoint.

## The edge, peak and cutoff

Fix $a>0$ throughout this step. The extension has $J=\psi'$ and a uniform slope bound. With $d=a/2-x_2$, the barrier satisfies $\mathcal LB/B\ge d^2/(16t^2)$, and $v^2-(1-J)^2=|Du|_{\rm F}^2+2J\ge0$ gives the boundary bound. Comparison uses a finite bound for $Q$ near time zero separately for each smooth flow. The common estimate $Q\le C/t$ selects the same barrier for all indices. On $H_{3a/8}$ the distance is at least $a/8$. Moving to $H_{a/3}$ leaves $a/24$ for first differences, giving
$$
 |DJ|\le C_a e^{-c_a/t}/h+Ch/t,\qquad h=e^{-c_a/(2t)}.
$$
The resulting error is exponentially small. The proof needs no uniform decay as $a$ tends to zero.

In (5) the initial area measure contributes the factor $V$. The upper extension is separated by $a/6$, so its horizontal Gaussian tail is exponentially small. The choice $\varepsilon_i/t_i\to0$ uses only strong convergence on the common support. Compactness of bounded matrices handles $M=1$ as well, where the derivative of $\sigma+1/\sigma$ vanishes.

For $\Phi(P)=\sqrt{2+|P|_{\rm F}^2}$ the Hessian has least eigenvalue $2/\Phi(P)^3$. The localized first variation therefore gives strong gradient convergence on every compact subset of the larger strip. On a slightly enlarged cutoff annulus the initial discrepancy from $Fx$ vanishes within a fixed positive distance. Polynomial growth elsewhere is integrable against the Gaussian with an exponentially small tail. The bounds on $D^2u,D^3u$ allow two successive finite differences on nested annuli. This supplies the second derivatives needed for $C^1$ control of the determinant after cutoff.

## Exact correction and collisions

Put $b=R+2$ and $\delta_i=\det Dw_i-1$. The vertical primitive need not vanish above the perturbed disk. Its magnitude is at most $2b\|\delta_i\|_\infty$, and the horizontal derivative is at most $2b\|\partial_1\delta_i\|_\infty$. Once the displacement is below $a/8$, monotonicity gives an inverse $T_i=S_i^{-1}$ on $H_{a/8}$. Both the inverse correction and the final deviation from $Fx$ vanish outside $[-b,b]\times[-b,1]$ there, independently of $a<1$. The determinant cancels exactly in $Dw_i(T_i)DT_i$, and $\|DT_i-I\|_\infty=o(1)$ preserves the peak bound. The common rectangle controls the constant matrix term $F(DT_i-I)$ in $L^2$. For the remaining composition, compactly supported continuous approximation of $Df^a-F$ is valid by the uniformly bounded change of variables.

A collision sequence stays bounded by the common affine exterior. Its two limits coincide by interior injectivity of $f^a$. Even at the straight edge a full ball about this common limit lies in the extended domain. The limiting embedding has degree of magnitude one there. Uniform convergence keeps the moving common image separated from the boundary image, whereas each of two distinct preimages contributes $+1$ by exact positive determinant. This rules out collisions for all sufficiently late indices at each fixed shift. The final diagonal choice thus preserves injectivity, both convergences and common support. The reverse peak inequality follows from testing pairs of points.

This audit used analytic reasoning and exact algebra checks. It makes no claim of formal verification or research priority.

## Author response

Section 2 now explicitly gives the short-time construction for the increment, with a direct reference to the proof of Chau, Chen and He, Proposition 5.1. All initial slab bounds are for each fixed smooth input. Only the positive-time bounds in (1) must be uniform in the sequence. The auxiliary checker tests the algebra. The independent review calculations are described separately here.

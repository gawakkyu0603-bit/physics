# From measurable levels to smooth transports

**Yohtaro Soga · Independent researcher · PC-91128**

Supplement to [#10526](https://github.com/OpenRSI-Foundation/physics-commons/issues/10526), in response to the [request for verification](https://github.com/OpenRSI-Foundation/physics-commons/issues/10526#issuecomment-8128497194). The angular reduction and comparison with ellipses are due to [Zhang and Cui, #9905](https://github.com/OpenRSI-Foundation/physics-commons/issues/9905) and their [fixed proof](https://github.com/DelicateNorman/fault-ellipse/blob/56693b26687e34f37344e300f747c2d591b60dc4/proof.md). We verify the three analytic steps of §§4–6 of the submitted note. For compactness we give another proof that uses only ordinary rearrangement, elementary truncation and the variance identity. It avoids a quantitative stability theorem for triples.

## 1. Reduction to a bounded pair cost

Use the notation of (2)–(5) in the submitted note. Throughout, area is Lebesgue measure. $u$ is the radial decreasing, positive, unit disk ground state of $|D|$, $\lambda$ its energy. The disk form is on functions in $H^{1/2}(\mathbb R^2)$ vanishing almost everywhere off the disk. Compact embedding gives discrete spectrum. Taking absolute values strictly lowers the energy for a function with both signs on positive area. This proves simplicity (two linearly independent ground states would have a sign-changing linear combination), hence the disk gap. Take nonnegative unit competitors $v_t$ within $o(t^2)$ of the unrestricted infimum. They have support area at most $\pi$. The competitor $u$ has energy $\lambda$ for every $t$ by angular averaging. With $D_t$ denoting the integrated nonnegative deficit in (2), including its factor $C_0$, we have
$$
 H_t(v)=h_t^{3/2}H_0(v^*)+D_t(v),\qquad h_t^{3/2}=1-t^2/12+O(t^4).
$$
Thus $H_0(v_t)=2H_t(v_t)-H_{2t}(v_t)\le\lambda+O(t^2)$. In particular $D_0(v_t)=O(t^2)$ and the gap implies $\|v_t^*-u\|_2=O(|t|)$.

Here is the pair estimate. Fix $0<a<1$ and $a\le r,s\le1$. Let $X,Y$ be independent and uniform on arbitrary sets $U,V$ of areas $\pi r^2,\pi s^2$. Define
$$
 D=\mathbb E\min(|X-Y|^2,128^2)-(r^2+s^2)/2.
$$
Then for some $z$,
$$
 |U\triangle(z+B_r)|^2+|V\triangle(z+B_s)|^2\le C_a D. \tag{A}
$$
For $D\ge1$ use the bounded areas. Otherwise the expected cost is at most 2. Markov's inequality and averaging give a point $y_0$ with at least $7/8$ of $U$ within distance 4. At least $6/7$ of $V$ lies within distance 8 of $y_0$, since the product of the two fractions for $U$ inside 4 and $V$ outside 8 is at most $1/8$.

Replace all of $U$ outside distance 64 by an equal area of unoccupied points within distance 2 of $y_0$. There is room since the full area is at most $\pi$. For any removed point and any replacement the expected decrease against $V$ is at least
$$
 \gamma=\frac67(56^2-10^2)-\frac17\,128^2>0.
$$
Replace the tail of $V$ in the same way. The new $U$ still has at least $6/7$ of its mass inside distance 8. Denote the resulting sets by primes and the two removed fractions by $p,q$. Distances are now at most 128. With $z,w$ the two new barycenters,
$$
 D\ge\gamma(p+q)+|z-w|^2+
 \frac{|U'\triangle(z+B_r)|^2}{4\pi |U'|}
 +\frac{|V'\triangle(w+B_s)|^2}{4\pi |V'|}.
$$
Indeed the untruncated cost splits into the two variances and the squared barycenter separation. For a disk mismatch of mass $m$ on each side, filling the closest annuli in the variable $\pi|x-z|^2$ gives excess moment at least $m^2/\pi$. The edits cost twice the removed areas in symmetric difference. Translating the second disk costs at most $4s|z-w|$ by slicing. This proves (A), including arbitrary remote components.

At Gaussian scale $128\le\rho\le256$, the layer weights $(2l/\rho^2)e^{-l^2/\rho^2}$ dominate $2l/(256^2 e)$ for $0<l<128$. Every ball-layer deficit is nonnegative by ordinary Riesz rearrangement. The integral with weight $2l$ up to 128 equals $|U||V|D$ by the truncated distance identity. Consequently (A) is controlled by the Gaussian deficit with a constant depending only on $a$. In particular, no moment assumptions on unbounded sequences of supports enter this argument.

## 2. One translation on an exhaustion

Use levels $\alpha\in(0,u(0))$, $U_\alpha=\{v_t>\alpha\}$, $r_\alpha=\sqrt{|U_\alpha|/\pi}$, suppressing $t$. On compact interior level intervals these radii converge uniformly to the inverse radius of $u$. In fact the distribution functions are squeezed by those of $u$ at $\alpha\pm\delta$ with additive error $\|v_t^*-u\|_2^2/\delta^2$. First let $t$ tend to zero and then $\delta$ to zero. Strict monotonicity is justified below. All radii here are eventually bounded below.

Write $a_\alpha(z)=|U_\alpha\triangle(z+B_{r_\alpha})|$ and $d_{\alpha\beta}=\inf_z(a_\alpha(z)+a_\beta(z))$. The infimum over rational centers is the same, hence measurable. Integration of (A) yields $\iint_{I^2}d^2\le C_I t^2$ on each compact interval $I$. Fix one positive-length interval $I_0$. Choose $\beta\in I_0$ with $\int_{I_0} d_{\alpha\beta}^2\,d\alpha=O(t^2)$ and $z_t$ within $|t|$ of optimal in the value of $a_\beta$. Then $a_\beta(z_t)=O(|t|)$. For radii in $[a,1]$ the discrepancy between two translates is comparable to $\min(1,|z-z'|)$, uniformly, by slicing through the central half of the disk. For any $z$ compare it to a nearly optimal pair center by this observation. It gives
$$
 a_\alpha(z)\le C_I(d_{\alpha\beta}+a_\beta(z)).
$$
Integrate first with the chosen $\beta$ on $I_0$, then average the inequality squared over $\beta\in I_0$ for each larger $I$. The same $z_t$ gives $\int_I a_\alpha(z_t)^2\,d\alpha=O_I(t^2)$ on every such $I$. Translate once and put $F_\alpha=1_{U_\alpha}-1_{B_{r_\alpha}}$.

## 3. Passing to the limit without a graph assumption

Restrict to $I^2$ and any compact scale interval $T$ of positive length inside $(0,\infty)$. All estimates until exhaustion are local to these intervals. The two linear losses in the isotropic disk expansion are nonnegative. For instance, with $G=e^{-|z|^2/\rho^2}$ and $\phi_s=G*1_{B_s}$, the first one is
$$
 \int |F_\alpha(x)|\,|\phi_s(|x|)-\phi_s(r_\alpha)|\,dx .
$$
It dominates a constant times the same integral with weight $\min(1,||x|-r_\alpha|)$, uniformly. Indeed $\phi'_s(r)=-s g_1<0$ at positive $r$, and the far part follows by monotonicity. The cross term is bounded in absolute value by $\|F_\alpha\|_1\|F_\beta\|_1$. Integrating and using the previous step gives
$$
 \int_I\int |F_\alpha|\min(1,||x|-r_\alpha|)\,dx\,d\alpha=O(t^2).
$$

On the shell $||x|-r|<\eta=\sqrt{|t|}$ use the signed coordinate $w=(|x|^2-r^2)/2$ with $r=r_\alpha$. Let $m_+,m_-$ be the two nonnegative masses per angle of $|F_\alpha|$ on the two sides in $dw$. Put $A_t=(m_+-m_-)/(tr)$. The absolute first moment in $w$ is at least
$(m_+^2+m_-^2)/2\ge(m_+-m_-)^2/2$ by unit density. Hence $A_t$ is bounded in $L^2(I\times S^1)$, with no star-shapedness assumption. Discarded mass integrated in $\alpha$ is $O(t^2/\eta)$. The angular mean tends to zero in $L^1(I)$ by area balance. A diagonal weak limit $A$ on a countable exhaustion therefore has zero angular mean almost everywhere.

For clarity write the complete restricted lower estimate. All radii on its right now have their limiting values $r=r(\alpha),s=r(\beta)$, with $A_\alpha=A(\alpha,\cdot)$. Divide the restricted integral of $J_t$ by $t^2$. Its lower limit is at least the integral, with the same measure $d\alpha\,d\beta\,d\rho/\rho^4$, of
$$
\begin{aligned}
 d_{rs} &+\tfrac12rs g_1(\|A_\alpha\|_2^2+\|A_\beta\|_2^2)\\
 &-rs\iint A_\alpha(\theta)G(r e_\theta-s e_\varphi)A_\beta(\varphi)\,d\theta\,d\varphi\\
 &-r p_{rs}\int A_\alpha c-s p_{sr}\int A_\beta c .
\end{aligned} \tag{B}
$$
Here $c=\cos(4\theta)$ and the angular integrals have ordinary, unnormalized measure.

* On the shell the radial loss per $|w|$ is $s g_1/r+O(\eta)$. Apply the first-moment inequality, discard the nonnegative off-shell loss and use weak lower semicontinuity with uniformly convergent weights.
* In the cross term the off-shell cost after division is $O((t^2/\eta)|t|/t^2)$. Projecting the remainder to the moving circles costs $O(\eta)$ by the bounded gradient and the integrated $L^1$ bound. After scale integration the resulting two-variable operators converge in Hilbert–Schmidt norm by uniform convergence of radii. A compact operator maps weakly convergent sequences to strongly convergent ones. This is why the product converges despite only weak convergence of the shell densities.
* With $P$ the linear kernel in the submitted note, the single-shell terms cost $O(|t|/\eta+\eta)$ to project. The double-shell term costs $O(|t|)$. The constant disk contribution at order one vanishes by angular averaging. In order two replacing both sets by disks costs $O(|t|)$ and the uniform cubic kernel remainder costs $O(|t|)$ after scaling.

For each nonzero mode $j$ the unforced quadratic matrix is proportional to the matrix with diagonal $g_1$ and off-diagonal $-g_j$. It is positive semidefinite since $0<g_j\le g_1$ (the positive Bessel integrals in §3 of the submission). Thus (B) dominates the nonnegative $J(a(r),a(s))$ of (3) with $a(r)=\pi^{-1}\int A(u(r),\theta)c(\theta)d\theta$. First take a subsequence realizing the global lower limit. Use that one subsequence for every compact restriction. Discard the nonnegative deficit outside each restriction **before** expanding. Monotone convergence of the projected $J$ on exhaustion and $H_0(v_t^*)\ge\lambda$ give
$$
 \liminf_{t\to0}(m_t-h_t^{3/2}\lambda)/t^2\ge M .
$$
No uniform Taylor bound down to scale zero on moving competitors is used.

## 4. The energy space and the outer trace

We include the precise radial input. Boundedness follows by comparison with the full-space Riesz potential of $\lambda u$. The kernel is proportional to $|x|^{-1}$, locally in $L^{4/3}$, and $u\in L^4$ by the Sobolev embedding. The potential has finite homogeneous energy since $\widehat u$ is bounded near zero and $|k|^{-1}$ is locally integrable there. The positive part of the difference is an admissible disk test and gives the comparison. Interior smoothness follows by local elliptic regularity. Apply [Ros-Oton and Serra, Corollary 1.6](https://arxiv.org/abs/1207.5985) with $s=1/2$ and right side $\lambda u$. This gives continuity of $u/\sqrt{1-r}$ at the boundary and $|u'|\le C(1-r)^{-1/2}$. For the derivative bound use a nonintegral exponent $1<\beta<3/2$, comparing a difference quotient on a segment of length comparable to $1-r$ with the derivative. The quotient at the edge is positive. Indeed $|D|\sqrt{(1-r^2)_+}$ is constant on the disk (the degree-zero disk identity of the proposal). Add a sufficiently large nonnegative smooth bump in $B_{1/2}$ so the sum has negative image on $3/4<r<1$, and scale the sum below $u$ on $B_{3/4}$ for comparison. The positivity of $u$ in the interior follows from the integral equation at a zero.

Rearrangement and simplicity give radial monotonicity. Since $u$ vanishes continuously at the edge, $-\partial_1u$ is an integrable odd function without a boundary measure. It solves the eigen-equation in the open disk by distributional commutation. On the right half-plane it is nonnegative and nonzero somewhere. At any interior zero on that side the integral operator gives a strictly negative value by pairing each point with its reflection. Thus $-u'(r)>0$ for $0<r<1$.

Put $d\nu=r(-u')dr$. We have $d\nu\le Cr^2dr$ at zero by smoothness. In $x=1-r$ we have $d\nu\le Cx^{-1/2}dx$ at the edge. The successive masses $m_j$ of $D_j=(2^{-j-1},2^{-j})$ satisfy $m_j\asymp2^{-j/2}$ by subtracting the values of $u$ at the endpoints. This uses the positive limiting quotient, with no lower derivative estimate near the edge.

The quadratic part $Q$ of (4) integrates, up to a fixed positive factor,
$$
 K(r,s)(a(r)-a(s))^2+T(r,s)(a(r)^2+a(s)^2)
$$
against $d\nu(r)d\nu(s)$, with $K=\int g_4\rho^{-4}d\rho$ and $T=\int(g_1-g_4)\rho^{-4}d\rho$. Both are nonnegative. Write $R=\max(r,s)$ and $d=|r-s|$. For comparable radii ($d<R/2$),
$$
 K\le C/(Rd^2),\qquad T\le C R^{-3}(1+\log(R/d)).
$$
Also $K\ge c/(Rd^2)$ if $d/R$ is sufficiently small. In fact integrating the Gaussian in scale first gives the kernel $(\sqrt\pi/4)(d^2+2rs(1-\cos\theta))^{-3/2}$ against $\cos(4\theta)$ or $\cos\theta-\cos(4\theta)$. The latter vanishes quadratically. For the lower estimate the integral on $|\theta|<d/R$ has the required size, while the negative part lies away from zero and costs $O(R^{-3})$. For noncomparable pairs both kernels are at most $CR^{-3}$. In particular $T$ is integrable against the two measures. Near the edge the logarithmic singularity is integrable by setting $x=X^2,y=Y^2$, and at the center the powers $r^2s^2$ suffice.

Pointwise nonnegativity of $J$ for all multiples of a displacement gives $|\ell|\le 2\sqrt{q d_{rs}}$ for its linear term. Thus $q\le2J+2d_{rs}$ and the integrated linear functional is continuous in $Q^{1/2}$ because $C_0\int d_{rs}=\lambda/12$. It suffices to approximate in $Q$.

First truncate at $\pm N$. The discarded function of the input is 1-Lipschitz and vanishes at zero, giving dominated convergence. For bounded displacements remove $r<\delta$ using a smooth cutoff with transition to $2\delta$ and derivative at most $C/\delta$. The original energy on the shrinking set tends to zero. The extra cost on comparable radii is bounded by
$$
 C\delta^{-2}\int_0^{4\delta}\int_0^R R^{-1} R^2 s^2\,ds\,dR=O(\delta^3).
$$
On noncomparable radii the cost is $O(\delta^3(1+|\log\delta|))$ by splitting $R$ at $4\delta$ and using the separated estimate.

Let $b_j,v_j$ be the mean and variance of the remaining function on $D_j$ with normalized measure $\nu/m_j$. For sufficiently large $j$, integrating the lower estimate for $K$ within and between consecutive intervals yields
$$
 \sum_j 2^j(v_j+|b_{j+1}-b_j|^2)\le C Q(a).
$$
Here the same-shell average squared difference is $2v_j$, and the adjacent-shell average dominates the squared difference of means. Cauchy–Schwarz gives a limit $b$ of the means. More precisely, for $e_j=2^{j/2}|b_{j+1}-b_j|$,
$$
 2^{j/2}|b_j-b|\le\sum_{k\ge0}2^{-k/2}e_{j+k}.
$$
The triangle inequality in $\ell^2$ bounds the norm on the left by $(2+\sqrt2)\|e\|_2$. Subtract $b$ times a smooth cutoff equal to one near the edge and zero near the center. This has finite energy by the kernel estimates. The resulting $z$ satisfies
$$
 \int_{x<1/4}|z|^2 x^{-3/2}\,d\nu<\infty
$$
since the contribution on $D_j$ is at most $C2^j(v_j+|b_j-b|^2)$ for large $j$.

Let $\eta$ be one for $x<\delta$, zero above $2\delta$ with Lipschitz constant $C/\delta$. In $Q(\eta z)$ the potential and the terms containing the original differences tend to zero by domination. The extra term is controlled by the integral of $z(r)^2$ against $d\nu(r)$ times
$$
 \int K(r,s)|\eta(x)-\eta(1-s)|^2\,d\nu(s)
 \le C\begin{cases}
 \delta^{-3/2}&x\le4\delta,\\
 \sqrt\delta/x^2&4\delta<x<1/4,\\
 \sqrt\delta&x\ge1/4 .
 \end{cases}
$$
In the first range use the cutoff slope for $y=1-s<8\delta$ and integrate $Cy^{-5/2}$ further out to $1/2$. The distant part is bounded. In the other two ranges only $y<2\delta$ contributes. The bound is dominated by $C(1+x^{-3/2})$ and tends pointwise to zero. Thus we can remove $z$ near the edge. On compact interior intervals $\nu$ has a strictly positive smooth density and the difference energy is locally equivalent to the $H^{1/2}$ seminorm up to $L^2$ terms. Mollify on a larger interior interval, using positive separation from its complement to control the exterior interactions. Add back the single smooth trace cutoff. This proves the desired density.

## 5. Recovery

For such a smooth $a$, extend its constant end smoothly beyond the disk and cut it off at large radius. The stream function $ra(r)\sin(4\theta)/4$ generates a smooth area-preserving flow. Its radial velocity is $a(r)\cos(4\theta)$. The transported disk is an admissible open set and transport preserves the norm. For fixed $a$ the Gaussian deficit has second coefficient (3) by the shell expansion. To integrate it, change variables back first, using the equal kernel masses and the square increment $(u(x)-u(y))^2/2$. The flow and its first two time derivatives have bounded spatial derivatives. Its chord length stays comparable to $|x-y|$. Consequently the second differentiated kernels are bounded by $C_a(1+Y)^m e^{-c_aY}$ with $Y=|x-y|^2/\rho^2$. Their $\rho^{-4}d\rho$ integral costs at most $C_a|x-y|^{-3}$, integrable against the squared increment. At fixed scale the equivalent level calculation is justified by the bounded level range and disk areas. Hence $\limsup(m_t-h_t^{3/2}\lambda)/t^2\le {\cal M}(a)$ for each test. Taking the infimum **after** this limit, using §4, matches §3.

For the disk comparison take the interior tests alone. Their first variations $-u'a\cos(4\theta)$ are dense in the fourth cosine sector of the disk form space. Indeed inward dilation followed by mollification and angular projection gives smooth tests, whose mode vanishes as $O(r^4)$ at zero. Cutting it off there costs $o(1)$ even in $H^1$, and division by $-u'$ is now smooth. For these paths the second energy coefficient is the disk Hessian with its linear forcing as in §6 of the submission. Minimizing on this dense subspace produces the fixed-disk resolvent coefficient. Together with the fixed ellipse reduction this verifies the two infima giving (1). No decimal value of the penalty is asserted.

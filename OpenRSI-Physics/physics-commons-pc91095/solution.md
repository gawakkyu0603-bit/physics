# The logarithmic correction for two-stage Brownian resetting

## Result

For the exact setting of [PC-91095, Zhang and Cui, #9621](https://github.com/OpenRSI-Foundation/physics-commons/issues/9621), I obtain
$$
 J_M-1\asymp M^2\exp(-2\pi\sqrt{6M}).
$$
In particular the requested limit exists and equals **2**. Constants in the comparison do not depend on M. This is a two-sided bound with a bounded remainder on the log scale, without a claim of convergence of the prefactor.

### Normalization and prior result

Write $s>0$ for the square root of the rate. The success probability and mean time used per attempt at fixed target $x$ are
$$
 g_s(x)=(1+sx/2)e^{-sx},\qquad a_s(x)=[2-(2+sx/2)e^{-sx}]/s^2.
$$
Indeed the Laplace transform of the first hit at rate $r=s^2$ for Brownian motion of variance $2t$ is $e^{-sx}$, from the bounded hitting ODE $f''=rf$ with value 1 at the target. Apply $1-r\partial_r$ to this transform and to $(1-e^{-sx})/r$, using the clock survival $(1+rt)e^{-rt}$. All expectations differentiate by exponential domination. By $a_s''=-g_s$, $a_s(0)=a_s'(\infty)=0$, the mean time for a finite positive sum $G=\sum w_j g_{s_j}$ is
$$
 J(G)=2\int_0^\infty e^{-2x}\frac{\int_0^\infty\min(x,y)G(y)\,dy}{G(x)}\,dx.
$$
Here one renews at fixed target before averaging, and common rescaling of the weights is free. The continuous mixture $G_*(x)=\int_1^\infty 2s^{-3}g_s(x)\,ds=e^{-x}$ follows by differentiating $-s^{-2}e^{-sx}$. With $q(x)=e^xG(x)$ and $K(x,y)=\min(x,y)e^{-x-y}$, symmetrization and $2\iint K=1$ give
$$
 J(G)-1=\iint K(x,y)\frac{(q(x)-q(y))^2}{q(x)q(y)}\,dx\,dy. \tag{1}
$$
These reductions are from [the proposal, Sections 1–2](https://github.com/DelicateNorman/brownian-two-stage-reset/blob/50e37807567bc97ad1cb99c69d40c13227726976/proof.tex). That note gives the leading term with an $O(\log M)$ remainder. We use its quadratic mesh and logarithmic potential, changing the endpoint treatment and the norm estimates, and replacing its matrix rank bound by a dual test.

The resetting background includes [Evans and Ray](https://arxiv.org/abs/2410.01941) and [Radice](https://arxiv.org/abs/2201.01829). For context on strip products in quadrature and quadratic meshes see [Goda, Kazashi and Tanaka](https://arxiv.org/abs/2401.07196) and [Darrow](https://arxiv.org/abs/2612.31705). We derive the estimates needed here directly.

## Lower bound

Put $D=\pi\sqrt{6M}$ and $T=D/3$. Throughout the proof $D$ is sufficiently large. Write $\eta^2=J(G)-1$. We may assume $\eta\le D^2e^{-D}$, since otherwise the desired lower bound holds. Choose $y\in[1,2]$ for which the inner integral in (1) is at most $\eta^2$, and set $U=G/q(y)$, $f=U-e^{-x}$. Direct substitution gives
$$
 \int_0^\infty \min(x,1)|f|^2/U\,dx\le C\eta^2. \tag{2}
$$
Let $b=e^{-D/2}$. From $U\le |f|^2/U+2e^{-x}$,
$\int_0^b x U\,dx\le C b^2$. Thus $U\le C$ on $[b,\infty)$ by monotonicity.

### Dual tests on a strip

Let $d_0=\pi/2$, $S=\{z=t+iv:|v|<d_0\}$ and $\tau=d_0-|v|$. For the distinct log nodes $t_j=\log s_j$ define
$$
 B(z)=\prod_j\tanh((z-t_j)/2),\qquad R(t)=\sum_j\operatorname{sech}(t-t_j).
$$
Then
$$
 |B(z)|^2\le \exp[-c\tau R(t)],\quad
 V(t)=-\log |B(t)|^2,\quad
 \int_\mathbb R V\le\pi^2 M. \tag{3}
$$
Indeed each modulus squared is $(\cosh(t-t_j)-\cos v)/(\cosh(t-t_j)+\cos v)$. The real logarithmic loss per node is $k(u)=2\log\coth(|u|/2)$, with integral $\pi^2$ by the odd exponential series in #9621, Section 5.

Consider $H=B^2\phi$, with $\phi$ nonnegative on the real line. Our choices below extend holomorphically to a neighborhood of the closed strip, with exponential decay faster than $e^{-2|t|}$ at infinity for fixed $D$. Define
$$
 I_p(\lambda)=\iint_S \tau^p |e^{\lambda z} H(z)|^2\,dt\,dv.
$$
We claim
$$
 2\int_0^\infty e^{-3t}H(t)\,dt
 \le C\eta \left[I_2(0)+I_1(-1/2)+b^2 I_2(1)\right]^{1/2}. \tag{4}
$$

Here are details of the test construction. Use Fourier transform $\widehat h(\xi)=\int e^{-i\xi t}h(t)\,dt$, and
$K_0(t)=e^t(1+e^t/2)e^{-e^t}$. Its transform at $\zeta=\xi+i\lambda$ is
$$
 \widehat K_0(\zeta)=\Gamma(1-i\zeta)(3-i\zeta)/2 .
$$
For $-1/2\le\lambda\le1$ this is nonzero, with modulus comparable to
$(1+|\xi|)^{3/2+\lambda}e^{-d_0|\xi|}$ by Stirling's formula. Let $\widehat v_0=\widehat H/\widehat K_0$. The quotient decreases exponentially in $\xi$ for each fixed configuration uniformly in this closed range of $\lambda$, since the contour for $H$ shifts slightly beyond the strip. Thus the inverse transform defines $v_0$ with $K_0*v_0=H$, and shifting the inverse contour shows that $e^{\lambda t}v_0$ has Fourier transform the quotient at $\xi+i\lambda$. Constants used only to justify shifts may depend on the configuration.

By Plancherel along horizontal lines,
$$
 I_p(\lambda)\asymp \int |\widehat H(\xi+i\lambda)|^2
 e^{\pi|\xi|}(1+|\xi|)^{-p-1}\,d\xi
$$
for $p=1,2$, by integration of $\tau^p e^{-2v\xi}$ over $|v|<d_0$. Consequently
$$
 \|v_0\|_2^2\le C I_2(0),\quad
 \|e^{-t/2}v_0\|_2^2\le C I_1(-1/2),\quad
 \|e^t v_0\|_\infty^2\le C I_2(1).
$$
The last estimate uses the one-dimensional $H^1$ bound, multiplying the squared integrand by $1+\xi^2$ before applying Sobolev embedding.

Set $h(x)=v_0(-\log x)$. The convolution identity becomes
$\int h(x)g_s(x)\,dx=H(\log s)/s$ over the positive half-line. Thus $h$ annihilates $U$ and pairing it with $G_*$ yields the left side of (4). These pairings are absolutely integrable, including the continuous mixture by Tonelli applied to $|h|$. In fact $h=O(x)$ near zero and belongs to $L^2(dx)$. In the weighted dual norm $\int |h|^2 U/\min(x,1)$, use $|h|\le Cx I_2(1)^{1/2}$ below $b$, the first norm estimate on $[b,1]$ and the second above 1. This and (2) prove (4).

### Why the node density matters

Write $\sigma(z)=(1+e^{-z})^{-1}$. On the closed strip $|\sigma(t+iv)|\le\min(1,e^t)$. For $0\le u\le T$ apply (4) with
$\phi(z)=[\sigma(z-u)\sigma(u-z)]^6$. Its three area terms before the factor $b^2$ are bounded respectively by $C,Ce^{-u},Ce^{2u}$. On $[u,u+1]$ the real window is bounded below by a fixed positive constant. Since
$\int_u^{u+1} V(t)\,dt\le C R(u)$ by the integrable log singularity and exponential tails of $k$, Jensen's inequality gives
$$
 c e^{-3u-C R(u)}\le C\eta\le C D^2 e^{-D}.
$$
Hence $R(u)\ge c(T-u)$ for $0\le u\le T-C_1\log D$, with $C_1$ large and fixed. For $t<0$ we also have $R(t)\ge cD e^t$ by comparison with $R(0)$.

Now take
$$
 \phi(z)=\left(\frac{1+T-z}{D}\right)^2[\sigma(z)\sigma(T-z)]^6.
$$
We show the bracket in (4) is $O(D^{-2})$. At each $t$, integration in $v$ using (3) costs at most $C(1+R(t))^{-p-1}$ times the squared supremum of the weighted window. On $[0,T-C_1\log D]$ this gives for $I_2(0)$ and $I_1(-1/2)$ respectively the integrable majorants
$$
 CD^{-4}(1+T-t),\qquad CD^{-4}e^{-t}(1+T-t)^2.
$$
Their integrals are $O(D^{-2})$. On $t<0$ use $(1+R)^{-p-1}\le C D^{-p-1}e^{-(p+1)t}$ and the left exponential cutoff. On $[T-C_1\log D,\infty)$ discard the product bound entirely, obtaining $O(D^{-4}(1+\log D)^5)$ from the polynomial and right cutoff. Finally $b^2 I_2(1)\le C b^2 e^{2T}$ is exponentially small.

On the real interval $[0,T]$ the mean of $\log\phi$ is bounded below uniformly, since the mean of $\log((T-t)/D)$ is $-1-\log 3$. By Jensen and (3),
$$
 \int_0^T e^{-3t}H(t)\,dt
 \ge cT\exp\{-3T/2-\pi^2 M/T\}=cT e^{-D}.
$$
Equation (4) now gives $\eta\ge c D^2e^{-D}$.

## Upper bound

Here $D$ is a freely chosen large parameter and $T=D/3$. Use
$$
 s=1+e^t,\quad F(z,x)=\frac{2e^z}{(1+e^z)^3}g_{1+e^z}(x),
 \qquad G_*(x)=\int_{\mathbb R} F(t,x)\,dt.
$$
The additive 1 is important. It permits a full strip up to $|\Im z|=\pi/2$ and allows every node on the negative half-axis to be compressed later at linear cost in $D$. Measure errors in
$$
 \|f\|_{\mathcal H}^2=\int_0^\infty x e^x |f(x)|^2\,dx.
$$

### Contour with a quadratic phase

Take $\Theta(z)=(Dz-3z^2/2)/\pi^2$, $d=\pi/2-1/D$. Choose $a\in[-D-1,-D]$, $b_1\in[(D-20)/3,(D-10)/3]$ with half-integer phase (the phase increments exceed one). Sum over real nodes with $a<t<b_1$ and $\Theta(t)\in\mathbb Z$:
$$
 G_0(x)=\sum_t \frac{F(t,x)}{\Theta'(t)}.
$$
All coefficients are positive and $\Theta'(t)\ge10/\pi^2$. The identity
$$
 G_0(x)=\frac1{2\pi i}\oint\pi\cot(\pi\Theta(z))F(z,x)\,dz
$$
on the positively oriented rectangle $[a,b_1]+i[-d,d]$ follows from residues. Indeed $\Im\Theta(t+iv)=v(D-3t)/\pi^2$, so no other poles occur. This step follows the contour method in Zhang and Cui, Section 7, inspired by Darrow.

For $|v|\le d$ one has
$$
 \|F(t+iv,\cdot)\|_{\mathcal H}\le
 \begin{cases}C e^t,&t\le0,\\
 C e^{-3t}(\cos v)^{-2},&t\ge0.
 \end{cases} \tag{5}
$$
For $t\ge0$, factor out $e^{-x}$, bound $|1+e^z|$ between $e^t$ and $2e^t$, and substitute $x e^t\cos v$ in the squared norm. The other case follows from $\Re e^z\ge0$. The real tails thus cost $O(e^{-D})$. On each vertical edge $\Re\Theta$ differs from its real half-integer value by at most $3/8$, so the cotangent stays bounded and the vertical integrals cost $O(D^2e^{-D})$. The constant parts $\mp i$ of the cotangents on the upper and lower edges give the average of the two horizontal integrals, which can be shifted back to the real interval with the same vertical edge bound.

### Plancherel on the horizontal edges

On either horizontal edge let $m(t)$ be the cotangent minus its constant part. Then
$$
 |m(t)|\le C\exp[-2d(D-3t)/\pi]\le C e^{-D+3t}
$$
uniformly for $a\le t\le b_1$, since $D-3t\le4D+3$. On the negative half use (5) directly. For $0\le t\le b_1$ use $x=e^u$ so the norm is the $L^2(du)$ norm after multiplication by $x e^{x/2}$. For $v=\pm d$ the resulting expression for $m(t)F(t+iv,x)$ is
$$
 e^{-x/2}\sum_{j=1}^2 c_j(t) K_{j,v}(u+t),\qquad
 K_{j,v}(y)=e^{jy}\exp(-e^{y+iv}),
$$
where $A(z)=2e^z/(1+e^z)^3$, $c_1=m A(z)e^{-t}$, $c_2=m A(z)(1+e^z)e^{-2t}/2$. Both coefficients are bounded by $C e^{-D}$ and their $L^2$ norms on this interval by $C\sqrt D e^{-D}$. Moreover
$$
 \widehat K_{j,v}(\xi)=\Gamma(j-i\xi)e^{-iv(j-i\xi)},\qquad
 \sup_\xi|\widehat K_{j,v}(\xi)|\le C D^{j-1/2}
$$
by the Laplace integral and Stirling's formula, since $\pi/2-|v|=1/D$. The integral in $t$ is a convolution with reflected coefficient, up to the bounded factor $e^{-x/2}$. By Plancherel its norm is at most $C D^2e^{-D}$. This saves a power over integrating the pointwise norm along the full horizontal edge. Together the estimates prove
$$
 \|G_0-G_*\|_{\mathcal H}\le C D^2 e^{-D}. \tag{6}
$$

### Compression and the nonlinear denominator

The positive weights of $G_0$ have bounded sum. In fact the mesh spacing from a node to its successor is comparable to $1/\Theta'(t)$ by the quadratic formula and the uniform lower bound on the derivative, with the endpoint half-steps treated in the same way. Indeed, for a node $t$ let $t'$ be the next node or the right endpoint for the final node. The phase increment is 1 or $1/2$. Monotonicity of the derivative gives $1/(2\Theta'(t))\le t'-t\le \pi^2/10$. These disjoint intervals suffice to bound the sum by the integral up to a constant. The spacings are bounded, and $A(t)$ has bounded logarithmic derivative on the real axis, so comparison with its integral proves the assertion.

Compress all nodes $t\le0$ by matching the moments of $s=1+e^t$ through order $N=\lceil100D\rceil$ with at most $N+1$ positive atoms on $[1,2]$. This follows from the finite convex hull theorem applied to the normalized weights and the first through Nth powers, or by removing atoms along linear dependencies. Write $G_1$ for the result. In the complex $s$ disk $|s-3/2|\le3/4$, $g_s$ is uniformly bounded in $\mathcal H$ by $\Re s\ge3/4$. Taylor approximation and moment matching therefore give
$\|G_1-G_0\|_{\mathcal H}\le C(2/3)^N$.
On $0\le x\le4D$, applying the same estimate to $e^x g_s$ pointwise gives
$$
 e^x |G_1(x)-G_0(x)|\le C(1+D)e^D(2/3)^N=o(1).
$$
On this range $e^xG_0(x)$ is bounded below by a positive constant. Indeed the interval
$[-\log(1+x)-1,-\log(1+x)]$ lies inside $[a,0]$. It contains at least $cD$ nodes with $\Theta'(t)\le CD$, $A(t)\ge c/(1+x)$, and $e^x g_s(x)\ge c(1+x)$.

Finally set $G=G_1+e^{-D}g_1$, retaining (6) for $G$. We have $q=e^xG\ge c$ up to $4D$, and globally
$$
 e^{-D}\le q(x)\le C(1+x)
$$
because $s\ge1$ and $g_s$ decreases in $s$. In (1) the square $[0,4D]^2$ contributes at most $C\|G-G_*\|_{\mathcal H}^2$ by bounding the squared difference by twice the sum of squared deviations from 1 and using $\int K(x,y)dy\le x e^{-x}$. On the complement use $(q(x)-q(y))^2/(q(x)q(y))\le q(x)/q(y)+q(y)/q(x)\le C e^D(2+x+y)$. It contributes at most $C e^D\iint_{\max(x,y)>4D}K(x,y)(2+x+y)\,dx\,dy=O((1+D)^2e^{-3D})$. Thus $J(G)-1\le C D^4e^{-2D}$.

The positive half-mesh costs at most $\Theta(T)+1=D^2/(6\pi^2)+1$ nodes. Including compression and the extra atom gives at most $D^2/(6\pi^2)+100D+4$. Taking $D=\pi\sqrt{6M}-C_0$ with fixed $C_0>300\pi^2$ fits the budget for all sufficiently large $M$. Normalize weights to obtain physical probabilities. Combining with the lower bound,
$$
 \log(J_M-1)=-2\pi\sqrt{6M}+2\log M+O(1).
$$

# A sharp level-set formula for the fourth-order critical-area penalty

**Yohtaro Soga** (Independent researcher)

## 1. Result and conventions

Consider [Physics Commons PC-91128, proposal #9905](https://github.com/OpenRSI-Foundation/physics-commons/issues/9905). For the lowest stiffness with symbol $|k|(1+e\cos(2\arg k))$, write $E(e),L(e)$ for the infima on ellipses and on bounded open patches of area $\pi$, respectively. In each case the slip is real, normalized in $L^2$, in $H^{1/2}(\mathbb R^2)$ and zero almost everywhere outside the patch.

**The limit exists.** The value, specified below by converging upper and lower bounds, is
$$
 \boxed{\displaystyle
 \lim_{e\downarrow0}\frac{(E(e)/L(e))^2-1}{e^4}
       =\frac{225}{8\lambda}\,(M_0-M).}                         \tag{1}
$$
Here $\lambda$ is the ground energy of $A=|D|$ on the unit disk, $M$ is a scalar quadratic minimization on the radii of its level sets, and $M_0$ imposes zero displacement at the outer boundary. Section 7 gives a way to evaluate (1) without imposing a trace in the computation. No decimal evaluation of the limit is claimed.

The [fixed note of Zhang and Cui](https://github.com/DelicateNorman/fault-ellipse/blob/56693b26687e34f37344e300f747c2d591b60dc4/proof.md), Sections 4–11 and 15, supplies the angular reduction, the disk result for ellipses and positive lower and upper bounds for the penalty. We use that reduction. In their normalization set $c(\theta)=\cos(4\theta)$ and
$$
 H_t(v)=\frac1{4\pi}\iint\frac{(v(x)-v(y))^2}{|x-y|^3}
 (1+t c(\arg(x-y)))\,dx\,dy .
$$
Write $m_t$ for its unrestricted minimum value in the sense of an infimum and $b_t$ for the fixed-disk value. It suffices to find the limit of $(b_t-m_t)/t^2$ and multiply by $225/(8\lambda)$, since the stretch leaves $t=-15e^2/4$ to leading order. Our main step treats arbitrary measurable slip levels by positive rearrangement deficits. There is no regularity or attainment hypothesis on optimal patches.

## 2. Nonnegative contributions at every scale

Let $u$ denote the positive normalized radial ground state on the disk. Set $d\mu(r)=-u'(r)\,dr$ on $(0,1)$. Some facts about this measure are recorded below. Write $B_r$ for the centered disk of radius $r$ and $I_K(U,V)=\int_U\int_V K(x-y)\,dy\,dx$. For $\rho>0$ put
$$
 y=|z|^2/\rho^2,\quad G(z)=e^{-y},\quad
 K_t(z)=\exp\{-y(1+tc(\arg z))^{-2/3}\}.
$$
The rearrangement $K_t^*$ is $\exp(-y/h_t)$ where $h_t$ is the circular mean of $(1+t c)^{2/3}$. Thus $h_t=1-t^2/18+O(t^4)$. With $c$ evaluated at $\arg z$ the first coefficients are
$$
 K_t=G+tP+t^2 R+O(t^3),\qquad K_t^*=G+t^2 S+O(t^3),
 \quad P=\tfrac23 y c G,\quad R=\tfrac19(2y^2-5y)c^2G,\quad S=-yG/18.
$$
All coefficient kernels extend continuously at zero. The remainders are uniform even in $y\ge0$, by exponential decay.

For $v\ge0$ put $U_\alpha=\{v>\alpha\}$ and $r_\alpha=(|U_\alpha|/\pi)^{1/2}$. Let $v^*$ be its symmetric decreasing rearrangement. Define the nonnegative deficit
$$
 J_t(\alpha,\beta,\rho)=I_{K_t^*}(B_{r_\alpha},B_{r_\beta})
                    -I_{K_t}(U_\alpha,U_\beta).
$$
The Riesz rearrangement inequality gives the sign. Since
$\int_0^\infty \rho^{-4}K_t(z)\,d\rho=\sqrt\pi(1+t c)/(4|z|^3)$,
$$
 H_t(v)=h_t^{3/2} H_0(v^*)+
 C_0\iiint J_t\,d\alpha\,d\beta\,\frac{d\rho}{\rho^4},
 \qquad C_0=2/\pi^{3/2}.                                       \tag{2}
$$
Indeed, at each scale the pure square terms agree after rearrangement. Expand the cross term by layers, then integrate. All separate energies at fixed scale are finite for $L^2$ data. The difference in (2) is integrated with its nonnegative sign.

## 3. The scalar minimizations

Use angles with ordinary Lebesgue measure and $e_\theta=(\cos\theta,\sin\theta)$. For $0<r,s<1$ put
$$
\begin{aligned}
 g_j &=\int_0^{2\pi}G(r e_0-s e_\theta)\cos(j\theta)\,d\theta,\\
 p_{rs}&=\int_{B_s}P(r e_0-z)\,dz,\qquad
 d_{rs}= I_{S-R}(B_r,B_s),\\
 q(a,b)&=\frac{\pi rs}{2}\big[g_4(a-b)^2+(g_1-g_4)(a^2+b^2)\big],\\
 J(a,b)&=d_{rs}+q(a,b)-\pi(rp_{rs}a+sp_{sr}b).
\end{aligned}                                                     \tag{3}
$$
The dependence on $\rho,r,s$ is suppressed. Define
$$
 {\cal M}(a)=C_0\iiint J(a(r),a(s))\,d\mu(r)\,d\mu(s)\,\frac{d\rho}{\rho^4},
 \qquad M=\inf_a {\cal M}(a),                                    \tag{4}
$$
where $a$ ranges over real measurable functions. Define $Q$ by the same integral with $q$ in place of $J$. Let $M_0$ denote the infimum restricted to smooth compactly supported functions on $(0,1)$. We prove
$$
 m_t=h_t^{3/2}\lambda+t^2 M+o(t^2),\qquad
 b_t=h_t^{3/2}\lambda+t^2 M_0+o(t^2).                             \tag{5}
$$

To see (3), displace the circles normally by $t a c(\theta)$ and $t b c(\theta)$, preserving each area exactly. The coefficient of $t^2$ in the deficit is $J(a,b)$. In the radial area coordinate $w=(|x|^2-r^2)/2$ the signed shell has mass $t r a c(\theta)+O(t^2)$ per angle. The constant part of the disk potential cancels by area. The radial derivative of $G*1_{B_s}$ at radius $r$ is $-s g_1$ by boundary integration. The resulting loss is $\pi rs g_1 a^2/2$, plus its counterpart at $s$. The shell cross term contributes $-\pi rs g_4 ab$. The potential of $P$ on the circle is $p_{rs} c(\theta)$ by rotation and reflection. This proves (3) and $J\ge0$. For arbitrary zero-mean displacements the same expansion splits into orthogonal sine and cosine modes. The unforced terms have the corresponding $g_j$ in place of $g_4$ and are nonnegative by the isotropic rearrangement inequality. Only the cosine of order four is forced. Also $0<g_4<g_1$, since $g_j=2\pi e^{-(r^2+s^2)/\rho^2} I_j(2rs/\rho^2)$ with $I_j$ the modified Bessel function. For example the integral representation with density proportional to $e^{zx}(1-x^2)^{j-1/2}$ on $(-1,1)$ gives $I_{j+1}(z)/I_j(z)$ as its mean of $x$ by integration by parts.

The constant contribution is integrable with $C_0\int d_{rs}=\lambda/12$, using the measures of (4). Here and below coefficient extraction under the integral for smooth transports follows from this argument. Use the flow $\Phi_t$ of a smooth compactly supported divergence-free field, applied to all levels of $u$. The coefficient of the deficit is computed by changing variables back before differentiation. The two Gaussian kernels have equal integrals and the flow preserves area, so the integrated cross difference can equally be written as one half the difference of the square-difference forms with kernels $K_t(\Phi_t x-\Phi_t y)$ and $K_t^*(x-y)$. Through two derivatives the kernels are bounded by $C(1+y_0)^m e^{-c_0 y_0}$ with $y_0=|x-y|^2/\rho^2$ and some $c_0>0$, using uniform bi-Lipschitz bounds and $|\partial_t^j(\Phi_t x-\Phi_t y)|\le C|x-y|$ for $j=1,2$. Integrating this bound in scale gives $C'|x-y|^{-3}$. The same domination holds before combining levels by writing the square as the product of two differences of nested level indicators and integrating their absolute product, which gives $(u(x)-u(y))^2$. For a zero field this proves the constant identity by (2) and radiality. In particular the linear part of (3) is bounded in absolute value by $2\sqrt{d_{rs}q}$, by nonnegativity under arbitrary scaling. Thus (4) is finite precisely for finite $Q$ and is continuous in its norm.

## 4. Compactness of arbitrary levels

We give details of the radial facts used here. Rearrangement and simplicity give radial monotonicity. The disk ground state is bounded, for example by comparison with the whole-space potential $A^{-1}(\lambda u)$, finite uniformly by $H^{1/2}\subset L^4$ and local integrability of $|x|^{-4/3}$ in two dimensions. The comparison follows by testing with the positive part of the difference, which vanishes off the disk and has finite energy. Interior smoothness follows by bootstrapping the local elliptic equation (one may also use harmonic extension with constant Robin condition). The boundary results of [Ros-Oton and Serra, Theorem 1.2 and Corollary 1.6](https://arxiv.org/abs/1207.5985) give a continuous quotient $u/\sqrt{1-r}$ near the boundary and $|u'|\le C(1-r)^{-1/2}$. Its limiting quotient is positive by the fractional Hopf lemma. Alternatively, to compare from below, add to a small multiple of $\sqrt{1-r^2}_+$ a nonnegative smooth bump supported in $B_{1/2}$. Its fractional Laplacian is strictly negative with a uniform margin on $3/4<r<1$ and that of the square root is constant there. Scale down the combined barrier to fit beneath $u$ on the inner disk and compare on the annulus.

In fact $-u'(r)>0$ for $0<r<1$. The derivative $-\partial_1 u$ is integrable, odd, nonnegative on the right half-plane and solves the same equation in the disk, by commutation in distributions. At an interior zero in the right half-plane its fractional Laplacian would be strictly negative by pairing reflected points. Thus we may use either level $\alpha\in(0,u(0))$ or inverse radius $r=r(\alpha)$, with positive integration measure $d\mu$. Near zero $|u'|\le Cr$ by smoothness.

Choose normalized nonnegative competitors $v_t$ within $o(t^2)$ of the infimum. This is possible by taking absolute values. We have $H_t(v_t)\le\lambda+o(t^2)$ and $H_{2t}(v_t)\ge h_{2t}^{3/2}\lambda$ by (2). Linearity gives $H_0(v_t)\le\lambda+O(t^2)$. Thus $v_t^*\to u$ in $L^2$ by the disk gap, and the integrated isotropic deficit is $O(t^2)$. The radii $r_{t,\alpha}$ converge uniformly to $r(\alpha)$ on compact interior level intervals, by strict continuity of the limiting distribution and monotonicity. All level integrations below use ordinary Lebesgue measure unless explicitly changed to radii.

On each such interval $I$, after a single translation for each $t$, we claim
$$
 \int_I |U_{t,\alpha}\triangle B_{r_{t,\alpha}}|^2\,d\alpha=O_I(t^2).
                                                                    \tag{6}
$$
Here $U_{t,\alpha}=\{v_t>\alpha\}$. To prove it, write the isotropic Gaussian on $1\le\rho\le2$ by layers of balls of radius $l$, with weight $(2l/\rho^2)e^{-l^2/\rho^2}$. For $r,s$ in a compact positive radius interval, take $l$ in a fixed small window around $\max(r,s)$, narrower than half the minimum radius. These triples are uniformly strictly admissible. [Christ, Theorem 1](https://arxiv.org/abs/1706.02007) bounds the Riesz deficit below by a constant times the squared distance in symmetric difference to a triple of homothetic ellipses with compatible centers. For $U,-V,B_l$ this controls
$$
 \inf_z \big(|U\triangle(z+B_r)|+|V\triangle(z+B_s)|\big)^2 .
$$
Indeed if the third ellipse differs from the ball by mass $\eta$, reflection in its center shows that two translated balls at twice the center offset differ by at most $2\eta$. Thus for small $\eta$ that offset is $O(\eta)$, and the centered ellipse differs by $O(\eta)$. Dilation transfers this error to both radii and compatibility gives a common center up to $O(\eta)$. For large errors bounded areas suffice.

Integrate this bound in both levels. Fix a reference interval of positive length and first obtain (6) there by choosing one reference level with pair integral $O(t^2)$. A center fitting that level to within $O(|t|)$ works in the integrated estimate for all the others. Indeed two fits to the same ball radius control the distance of the translated balls at any radius in the compact range by a uniform factor, by the formula for translated balls or slicing. For any larger interval use pairs with one level in the reference interval, averaging the triangle inequality with the already chosen center. This proves the common choice in (6).

## 5. The lower bound

Restrict both levels to $I$ and scale to a compact interval $T\subset(0,\infty)$ of positive length. The excluded deficit in (2) is nonnegative. Suppress $t$ on the levels and radii, and set $F_\alpha=1_{U_\alpha}-1_{B_r}$. The integrated isotropic deficit bounds
$$
 \int_I\int |F_\alpha(x)|\min(1,||x|-r|)\,dx\,d\alpha=O_{I,T}(t^2). \tag{7}
$$
Indeed the two linear losses from $G*1_{B_s}$ are nonnegative and control the displayed moment uniformly by strict radial decrease and the nonzero derivative at the boundary. The integrated product of errors is $O(t^2)$ by (6).

Keep the signed shell mass per angle only where $||x|-r|<\eta_t=\sqrt{|t|}$ and divide by $t r$. Denote the result by $a_t(\alpha,\theta)$. Its $L^2(I\times S^1)$ norm stays bounded. In area coordinate $w$ the first absolute moment on either side is at least half the squared mass on that side, by filling next to zero at density one. This proves the assertion by (7). The discarded mass integrated over levels is $O(t^2/\eta_t)$, hence any weak limit $a$ has mean zero in angle by equality of areas. Take one weakly convergent subsequence on an exhaustion by compact intervals, starting with a subsequence realizing the lower limit.

Expand the restricted deficit and divide by $t^2$. The Gaussian linear losses off the retained shell can be dropped. On the shell their lower bound for the first variable is
$$
 (1-o(1))\,\frac{rs g_1}{2}\int a_t(\alpha,\theta)^2\,d\theta,
$$
by the same moment inequality and the derivative in Section 3. The weights converge uniformly to their limiting values. Use weak lower semicontinuity on these terms. In the product of errors replace each kernel argument by its radial projection on the moving circle. This costs $o(1)$ after scaling by uniform continuity and (6)–(7), including the discarded tails. The resulting quadratic term converges under weak convergence since the integrated limiting kernel is bounded on the compact product, hence Hilbert-Schmidt. The single-shell terms from $P$ converge by weak convergence and the same projection estimate. Its two-shell term vanishes after scaling. The disk terms converge to $d_{rs}$ and every higher remainder vanishes by bounded areas and (6).

Consequently the restricted lower limit is bounded below by the integrated second variation of Section 3 for $a$. Dropping all modes except its fourth cosine leaves $J(A(r),A(s))$, where
$A(r)=\pi^{-1}\int a(u(r),\theta)c(\theta)\,d\theta$.
Exhaust the levels and scales using nonnegativity. Since $H_0(v_t^*)\ge\lambda$, this proves the lower bound in (5) for $m_t$.

## 6. Why a single outer displacement suffices

For any smooth $a$ vanishing near zero and constant near one, extend smoothly with compact support beyond one. Use the divergence-free field with stream function $ra(r)\sin(4\theta)/4$, taking radial velocity $r^{-1}\partial_\theta$ of this function. Its flow transports $u$ to an admissible competitor with unchanged distribution and displacement $a(r)c(\theta)$. Section 3 gives coefficient $\mathcal M(a)$ in (5). We show that these tests exhaust (4).

Write $d\nu=r\,d\mu$. Up to positive fixed factors the kernels of the difference and potential terms of $Q$ against $d\nu(r)d\nu(s)$ are
$$
 K(r,s)=\int g_4\,\rho^{-4}d\rho,\qquad T(r,s)=\int(g_1-g_4)\,\rho^{-4}d\rho.
$$
Both are positive. They are angular integrals against $(r^2+s^2-2rs\cos\theta)^{-3/2}$ times $\sqrt\pi/4$, with factors $\cos(4\theta)$ and $\cos\theta-\cos(4\theta)$ respectively. For $r,s>1/2$ off the diagonal,
$$
 K\le C|r-s|^{-2},\quad T\le C(1+|\log|r-s||),\quad
 K\ge c_1 |r-s|^{-2}\ \text{for small } |r-s|.
$$
Compare with $((r-s)^2+\theta^2)^{-3/2}$ near angle zero and use boundedness elsewhere. The second angular factor vanishes quadratically there. More generally for $s/2<r<2s$ scale the upper estimates by replacing $|r-s|$ by $|r-s|/s$ and multiplying by $s^{-3}$. For radii separated by a factor of two both kernels are bounded by $C\max(r,s)^{-3}$.

First clip a finite-energy displacement at heights $\pm N$. The remainder tends to zero in $Q$ by dominated convergence since the remainder map is a contraction fixing zero. For bounded displacements cut off the center with a smooth factor zero below $\delta$, one above $2\delta$, of derivative $O(1/\delta)$. The potential and original difference terms on shrinking sets vanish by integrability. For the extra cutoff difference use $d\nu\le Cr^2dr$ near zero. On $r,s\le4\delta$ with comparable radii the squared cutoff difference removes $|r-s|^{-2}$ at cost $C/\delta^2$, giving $O(\delta^3)$. Noncomparable pairs with one radius below $2\delta$ cost $O(\delta^3(1+|\log\delta|))$ by the separated bound.

At the outer edge put $x=1-r$. We have $d\nu\le Cx^{-1/2}dx$, and its mass on $D_j=(2^{-j-1},2^{-j})$ is comparable to $2^{-j/2}$ by the positive boundary quotient. In particular the logarithmic kernel is integrable there against both measures. Let $b_j$ be the $\nu$-average of the displacement on $D_j$ and $v_j$ its variance. Restricting the difference term to equal and adjacent shells gives
$$
 \sum_{j\ge j_0}2^j(v_j+|b_j-b_{j+1}|^2)<\infty .
$$
Indeed $K$ is bounded below there by a constant times $2^{2j}$. Consequently $b_j\to b$ and $\sum 2^j |b_j-b|^2<\infty$, by summing increments with the summable convolution weights $2^{-k/2}$, $k\ge0$. Subtract $b$ times a smooth cutoff equal to one near the edge and zero near the center, itself of finite $Q$. The remainder $z$ satisfies
$$
 \int_{x<1/4}|z|^2 x^{-3/2}\,d\nu <\infty.
$$
It can be cut off to zero at the edge. Indeed take $\eta_\delta(x)$ one up to $\delta$, zero above $2\delta$, with derivative bounded by $C/\delta$. In the energy of $\eta_\delta z$ the only new term is bounded up to a constant by
$$
 \int |z(r)|^2\,d\nu(r)\int K(r,s)
       |\eta_\delta(x)-\eta_\delta(1-s)|^2\,d\nu(s).
$$
For $x\le4\delta$ the inner integral is $O(\delta^{-3/2})$ by integrating $\min(\delta^{-2},|x-y|^{-2})y^{-1/2}$ in $y=1-s$ near the edge. For $4\delta<x<1/4$ it is $O(\sqrt\delta/x^2)$, and further inside $O(\sqrt\delta)$. Dominated convergence applies.

The remaining compactly supported interior functions can be smoothed. On every compact interior interval the measure has a smooth density bounded above and below by positive constants and the kernel estimates give the usual local $H^{1/2}$ norm after including $L^2$. Mollification on a slightly larger interval therefore works, with the separated tail controlled by the squared $L^2$ error. Adding back the smooth outer displacement proves density and the unrestricted upper bound in (5).

For compactly supported interior displacements the variation of the transported function is $v=-u'a c$. The coefficient of $t^2$ in its energy is
$$
 \mathcal M(a)-\lambda/12
 =\langle v,(A-\lambda)v\rangle+2\langle v,V_4u\rangle,
$$
where $V_4$ is the polarized form derivative. Differentiate the normalized path, smooth in the form domain since motion is confined to the interior. These $v$ are dense in angular sector four with cosine parity. Indeed project smooth compact disk tests onto this mode and cut off the origin, where they vanish to fourth order. Divide their radial factors by $-u'$ on the remaining annulus. Density in the disk form domain follows by inward dilation and mollification. Thus $M_0=\lambda(1/12-\chi)$ with the disk resolvent $\chi$ of Section 11 of the proposal. This proves the second assertion of (5) without any assumption on arbitrary competitors at the disk edge.

## 7. Effective brackets

Here is a stopping algorithm. Implicit regularity constants from Sections 4–6 are not inputs.

**Disk data.** Use the polynomial identity and gaps from Section 7 of the proposal, based on [Dyda, Kuznetsov and Kwaśnicki](https://arxiv.org/abs/1509.08529). The zero-exterior functions $\sqrt{1-r^2}$ times the indicated sector polynomials have $A$-images spanning the sector polynomials inside the disk. Consequently they are a graph core in each sector, since $A$ has bounded inverse and the images are $L^2$-dense. Enumerate normalized radial trials $w$ with rational coefficients before normalization, positive mean and rational $l\in(2,2.02)$. The residual $\eta=\|(A-l)w\|_{L^2(B_1)}$ is computable by polynomial and beta integrals. Search for arbitrarily small residual. Then
$$
 |\lambda-l|\le\eta,\qquad
 \|w-u\|_2\le\sqrt2\,\eta/(9\pi/8-l),
$$
for sufficiently small residual, say $\eta<0.001$, using the radial gap and positive mean bound in Sections 7–8 of the proposal. Also $\|A(w-u)\|_{L^2(B_1)}\le 2\eta+l\|w-u\|_2$, giving an energy bound by Cauchy-Schwarz. At every computable interior radius the value of $u$ is computable by bracketing with inner and outer annular averages using monotonicity, letting their widths go to zero and the $L^2$ error go to zero faster than the square root of their areas. This computes interval masses of $\mu$ away from the endpoints.

To evaluate $M_0$, the interior function $f=V_4u$ is computed in $L^2$ by Section 9 of the proposal applied to $\lambda u$. The order-changing Hankel product there depends on the input only at smaller radii and is a contraction on the disk by zero extension and unitarity, with the multiplier factor $1/15$ for $V_4$. Thus approximation by polynomials gives explicit error bounds. For any cosine-four polynomial trial $z$ times the square root, set
$$
 h(z)=\lambda/12+\langle z,(A-\lambda)z\rangle+2\langle f,z\rangle .
$$
The bounds $h(z)-\|(A-\lambda)z+f\|_2^2/(315\pi/256-\lambda)\le M_0\le h(z)$ converge by the same graph-core search.

**Lower bounds for $M$.** Restrict (4) to $r,s\in[1/j,1-1/j]$ and $\rho\in[1/j,j]$, $j\ge3$. The restricted infima increase to $M$. Indeed their approximate minimizers have bounded $L^2(d\mu)$ norms on each fixed interior interval by $J\ge q/2-d_{rs}$ and strict positivity of $g_1-g_4$. Diagonal weak compactness and lower semicontinuity of the convex integral on each smaller box give a limit with full cost no greater than the limit of the infima.

For each box, integrate out $\rho$ in (3) and (4), including $C_0$. Enclose the resulting continuous coefficients on a rectangular mesh by interval integration. The Gaussian kernels and $P,R,S$ are computable uniformly, using their vanishing angular contributions at zero with bound $O(y)$ there and rescaling disks to unit disks. Write the integrated $q$ as $A_1(a-b)^2+A_2(a^2+b^2)$. Find a rational $m>0$ below $\min A_2$ by refinement. If $D$ bounds the integrated constant term over the whole box and $V$ is the mass of the radius interval, a minimizing function has $\|a\|_2^2\le 2D/(m V)$ by comparison with zero. If every coefficient (including the constant and both linear coefficients) has uniform error $\delta$, the integrated error for such a function is bounded by
$$
 \delta\,(2V^2+7V\|a\|_2^2).
$$
Use rational step coefficients retaining positive quadratic weights. Cell averaging lowers their integral by Jensen, so the infimum is a finite positive quadratic minimization with computable cell masses. Subtract the displayed allowance for a lower bound. Letting the mesh error vanish for each box gives the exact restricted infimum, since step minimizers have uniformly bounded norms as well, by the positive diagonal weight and bounded linear coefficients.

**Upper bounds for $M$.** Enumerate smooth displacements of Section 6, for example polynomials with rational coefficients between smooth fixed cutoffs at rational radii and rational outer constants. These suffice by $C^1$ approximation with collars fixed and the kernel estimates. Evaluate the coefficient by the square-difference formula of Section 3, now integrated in scale first. In detail, with velocity $X$ and acceleration $Y=DX\,X$, expand
$$
 |Z_t|^{-3}\big(1+t c(\arg Z_t)\big),
 \qquad Z_t=x-y+t(X(x)-X(y))+t^2(Y(x)-Y(y))/2 .
$$
Integrate the quadratic coefficient against $(u(x)-u(y))^2/(4\pi)$ and add $\lambda/12$. For a bound on the coefficient divided by $|x-y|^{-3}$ use $20(1+\|DX\|_\infty^2+\|DY\|_\infty)$, obtained by differentiating the radial power and using $|c'|\le4$. Derivative bounds for the compact smooth fields can be obtained directly, for example using cutoffs constructed from $\exp(-1/x)$ on $x>0$, extended by zero. With this bound $B$, replacing $u$ by a trial $w$ costs at most $B\sqrt{H_0(u-w)}(\sqrt\lambda+\sqrt{H_0(w)})$. For $w$ integrate on increasing bounded boxes excluding a shrinking diagonal strip. The missing error is at most $B$ times the difference between the known $H_0(w)$ and the included nonnegative isotropic integral, which tends to zero. This provides certified upper bounds with arbitrarily small evaluation error.

Dovetail these searches, retaining the best bounds. With positive lower bound on $\lambda$, interval substitution in (1) stops at every prescribed positive tolerance. The construction addresses the limiting coefficient, without asserting an effective modulus for the original small-$e$ limit.

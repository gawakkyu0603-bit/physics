# Signed point probes have the same leading count as positive probes

For [PC-91131](https://github.com/OpenRSI-Foundation/physics-commons/issues/9993) the answer is
$$
 \boxed{\displaystyle\lim_{\epsilon\downarrow0}\epsilon N_*(\epsilon)
     =\frac{\pi}{4\sinh 1}=\tau.}
$$

I use the field reduction and positive-weight construction of [Zhang and Cui's fixed note](https://github.com/DelicateNorman/ion-cover/blob/b999d3d7c231ed0698e89630fa61bd56b0d62fe0/proof.md), abbreviated ZC, especially §§4–10 and §13. The new step is a uniform bound for high moments of a real atomic measure. No spacing or lower bound on the total weight is required.

## 1. A moment bound

Put $r=e^{-2}$ and let
$$
 p_k=\sum_{j=1}^N c_j e^{-ikx_j},\qquad
 F(z)=\sum_{k\ge1}p_k z^k
     =\sum_j c_j\frac{e^{-ix_j}z}{1-e^{-ix_j}z},\qquad
 B=\max_{|z|=r}|F(z)|.
$$
The positions are distinct modulo $2\pi$ and the weights real and not all zero. Then $B>0$ by the Vandermonde matrix for $k=1,\ldots,N$. Reality gives
$$
 F(1/\bar z)=-p_0-\overline{F(z)}. \tag{1}
$$

**Claim.** There are absolute constants $C,u_0>0$ such that for every such measure and $0<u<u_0$,
$$
 \max_{|z|=re^u}|F(z)|\le 3B\exp\{N(u+C u^3)\}. \tag{2}
$$

The issue is when $|p_0|$ is large relative to $B$. We test whether $F$ reaches magnitude $|p_0|/2$ by a specified radius. If it does, reflection supplies a second circle for estimating the growth up to that radius. Otherwise, a rational function of modulus one on the unit circle has all its interior poles sufficiently far from $|z|=r$. Jensen's formula then pays for their effect.

## 2. Annular estimate

In the coordinates $z=r e^{u+i\theta}$, $0<u<H$, write $G_H(u,d;\theta)$ for the Green function with a unit logarithmic pole at height $d$, angle zero. For $u\le d$ it is
$$
 G_H(u,d;\theta)=\frac{u(H-d)}H+
 2\sum_{j\ge1}\frac{\sinh(ju)\sinh(j(H-d))}{j\sinh(jH)}\cos(j\theta).
$$
For $u>d$ interchange $u,d$. This is the unequal-height version of ZC §14. Indeed, each Fourier mode vanishes at the ends and solves the harmonic equation off $u=d$. The constant mode has derivative jump $-1$ and each cosine mode jump $-2$, giving $-\Delta G_H=2\pi\delta_{(d,0)}$. Equivalently near $u=d$ subtract the series with coefficients $e^{-j|u-d|}/j$. The differences are smooth with locally exponentially decaying coefficients. That subtracted series is $-\log|1-e^{-|u-d|+i\theta}|$, whose cusp $|u-d|/2$ cancels the one in the constant mode.

If a meromorphic function has moduli bounded by $b_0,b_H>0$ on the two boundaries, and poles of heights $d_j$ in the annulus repeated by multiplicity, then
$$
 \log |f(z)|\le(1-u/H)\log b_0+(u/H)\log b_H+
                  \sum_j G_H(u,d_j;0). \tag{3}
$$
Subtract the Green functions at the actual pole angles from $\log|f|$ and use subharmonicity. Replacing angle differences by zero increases the bound, by positivity of the Fourier coefficients. All functions used here are rational without boundary poles.

Write
$$
 P_H(d)=\frac{H-d}H+2\sum_{j\ge1}
                 \frac{\sinh(j(H-d))}{\sinh(jH)}.
$$
Then $G_H(u,d;0)=uP_H(d)+O(u^3)$ uniformly for $2\le H\le4$ and $1\le d<H$. Indeed the hyperbolic ratio is at most $e^{-jd}$ and one may use the Taylor remainder for $\sinh(ju)$ with $0<u<1/2$.

## 3. First passage

If $|p_0|\le 2B$, (1) bounds $F$ at height four by $3B$. Its poles are at height two and number at most $N$. Equations (3) and $P_4(2)\le 1/2+2/(e^2-1)<.82$ imply (2).

Now take $|p_0|>2B$ and put $\sigma=21/20$. Suppose that at some height at most $\sigma$ the maximum of $|F|$ is at least $|p_0|/2$. By continuity there is a first such height $s\in(0,\sigma]$. Put $H=4-s$ and $L=\log(3|p_0|/(2B))$. Reflection at height $s$ bounds the modulus by $3|p_0|/2$ at height $H$. At a maximizing point at height $s$, (3) implies
$$
 L-\log 3\le (s/H)L+N G_H(s,2;0),
 \qquad
 L/H\le\frac{\log 3+N G_H(s,2;0)}{H-s}.
$$
Use this at height $u$ in (3) on the same annulus. The constant contribution $u\log 3/(H-s)$ is at most $\log 3$. The coefficient of $Nu$ in the bound, apart from $O(u^2)$, is
$$
 \begin{aligned}
 \gamma(s)&=P_H(2)+\frac{G_H(s,2;0)}{H-s}\\
 &=\frac12+\sum_{j\ge1}
   \left(2+\frac{\sinh(js)}{j(2-s)}\right)
      \frac{\sinh(j(2-s))}{\sinh(j(4-s))}. \tag{4}
 \end{aligned}
$$
Section 5 gives $\gamma(s)<.996$ on this interval, proving (2) in the first-passage case.

## 4. When the threshold is never reached

In the remaining case $|F|<|p_0|/2$ throughout $|z|\le re^\sigma$ by the maximum principle. Set
$$
 q=\frac{F}{F+p_0}.
$$
Equation (1) gives $|q|=1$ on the unit circle. At a pole of $F$ the quotient has a removable singularity with value one, and elsewhere on that circle $\Re F=-p_0/2$. After cancellation the degree of $q$ is at most $N$ by clearing the simple denominators of $F$.

List the zeros and poles of $q$ in the unit disk as $\alpha_i$ and $\beta_j$, with multiplicities, and denote their counts by $n,m$. In particular
$$
 n+m\le N,\qquad d_j=\log(|\beta_j|/r)>\sigma .
$$
Indeed $q$ is a constant of modulus one times a quotient of Blaschke products with these zeros and poles. Divide by that quotient and apply the maximum principle to the remainder and its reciprocal. Each interior pole accounts for an exterior zero, including infinity if the pole is zero, so the degree is $n+m$.

Let $b=\max_{|z|=r}|q(z)|\le2B/|p_0|$. For each factor $(z-\alpha)/(1-\bar\alpha z)$ the mean log modulus on this circle is $\log\max(r,|\alpha|)$ by Jensen's formula, including by continuity when $|\alpha|=r$. Thus
$$
 \log b\ge -2n+\sum_j (2-d_j). \tag{5}
$$
Apply (3) to $q$ with $H=2$, $b_0=b$ and $b_H=1$. The linear growth coefficient is bounded by
$$
 -\frac12\log b+\sum_j P_2(d_j)
 \le n+ \sum_j 2\sum_{k\ge1}
           \frac{\sinh(k(2-d_j))}{\sinh(2k)}
 \le n+.985m\le N .
$$
The constant Fourier terms of the pole corrections cancel against (5). The numerical inequality is in §5. Therefore $|q|\le b\exp\{Nu+O(Nu^3)\}$. Finally $|F|=|q||F+p_0|\le(3/2)|p_0||q|$ at these small heights. This proves (2) uniformly even when the weights almost cancel.

## 5. Elementary numerical inequalities

All decimals here denote rationals. The short standard-library checker `check.py` verifies the inequalities using the exponential series through degree 24 with the tail bounded by the next term divided by $1-x/26$ at $0<x\le4$. In particular
$$
 e^{-2}<.136,\quad e^{-1.05}<.350,\quad e^{-.95}<.387,\quad
 \sinh(.95)/\sinh(2)<.304 .
$$
Consequently the inner-pole oscillatory contribution in §4 is at most
$$
 2\left(.304+\frac{.350^2}{1-.350}\right)<.985,
$$
using the hyperbolic ratio bound for $k\ge2$.

For (4) the following rows give a lower bound $D$ for $2-s$, upper bounds $A,J$ for $\sinh s,\sinh(2-s)/\sinh(4-s)$, and an upper bound $v$ for $e^{-(2-s)}$. The ratio decreases with $s$ since $\sinh x/\sinh(x+2)$ increases in $x$.

| Range | $D$ | $A$ | $J$ | $v$ |
|---|---:|---:|---:|---:|
| $0\le s\le .95$ | 1.05 | 1.100 | .133 | .350 |
| $.95\le s\le1.05$ | .95 | 1.254 | .120 | .387 |

For $j\ge2$ use the ratio bound $e^{-2j}$ and $\sinh(js)\le e^{js}/2$. In either row (4) is at most
$$
 \frac12+(2+A/D)J+\frac{2(.136)^2}{1-.136}
 +\sum_{j=2}^4\frac{v^j}{2jD}+\frac{v^5}{10D(1-v)}<.996.
$$

## 6. Consequence for the field problem

In ZC §§4–10 put $z_k=-ik r^{|k|}p_k$ and
$$
 M=\|z\|_2=\left(2\sum_{k\ge1}k^2r^{2k}|p_k|^2\right)^{1/2}.
$$
Cauchy–Schwarz gives $B\le(\sum_{k\ge1}k^{-2}/2)^{1/2} M$. For every fixed $\eta>0$ choose a small fixed $u>0$ with $Cu^2<\eta$. By (2) and Cauchy's estimate,
$$
 r^k|p_k|\le C' M e^{-u(k-(1+\eta)N)}\quad(k\ge1). \tag{6}
$$

Recall the field estimates of ZC. The difference $P_\infty-P_\epsilon$ is $z^*Jz$. For fixed $t_0<\tau$ the restriction to $0<|k|\le t_0/\epsilon$ is uniformly positive definite for small $\epsilon$, by ZC (8). The whole form satisfies ZC (9) with weight $W_k=e^{C_2\epsilon|k|}$. These follow from the locally limiting symbol $2e^{2t\cos\theta\cosh 1}\cos(2t\sin\theta\sinh 1)$ and the off-diagonal bounds of ZC §§6–9.

Take any fixed $0<c<\tau$, and choose $\eta>0$ and $t_0$ such that $(1+\eta)c<t_0<\tau$. If $\epsilon N\le c$, then for $k>t_0/\epsilon$ one has $k-(1+\eta)N\ge(1-(1+\eta)c/t_0)k$. By (6) and reflection $p_{-k}=\bar p_k$, the squared norm of the weighted tail divided by $M^2$ tends to zero, bounded by a constant times $\sum_{k>t_0/\epsilon} k^2 e^{-\delta k}$ for some fixed $\delta>0$. The weighted low part has norm at most $e^{C_2t_0}M$. Hence the low part contributes at least a fixed positive multiple of $M^2$ and all terms involving the tail are $o(M^2)$. No reversal is possible. This proves $\liminf\epsilon N_*\ge\tau$.

Conversely ZC §13 places a finite negative packet of the limiting symbol near $K=\lfloor t/\epsilon\rfloor$ for any $t>\tau$. Positive trigonometric quadrature realizes the prescribed moments through $K+\lceil\sqrt K\rceil$ on at most $K+\lceil\sqrt K\rceil+1$ probes, with negligible weighted tail. These probes are allowed here, so $\limsup\epsilon N_*\le\tau$. The two bounds prove the result.

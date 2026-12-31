# Mean separation time for asymmetric superdiffusive elephant walks

**Theorem.** In [Physics Commons PC-91567](https://github.com/OpenRSI-Foundation/physics-commons/issues/15710), fix $0<\alpha_1,\alpha_2<1$ with $\alpha_1\ne\alpha_2$ and $\beta=\sqrt{\alpha_1\alpha_2}>1/2$. With the two independent fair first steps and the simultaneous update in the question, write
$$
 \sigma_c=\inf\{n\ge1:|X_n-Y_n|\ge2c\}.
$$
There are constants $0<C_1<C_2<\infty$ depending only on the parameters such that, for all sufficiently large integers $c$,
$$
 C_1 c^{3-2\beta}\le\mathbb E\sigma_c\le C_2 c^{3-2\beta}.
$$

[Aguech, Shibata and Shirai](https://arxiv.org/pdf/2609.39455v1#page=2) analyze the diffusive separation regimes. [Mohamed, open question 8.5, pages 31–32](https://arxiv.org/pdf/2612.09061v1#page=31) gives the superdiffusive prediction, describes an upper estimate conditional on a local limit theorem and asks for a matching lower bound. We prove the order by direct comparison in the lattice recursion. We need no local limit assumption and do not claim a limiting constant.

The proof uses an upper bound on point masses with Gaussian decay in the stable direction and a matching lower bound in a central square. These estimates concern the unrestricted walk. To use the lower bound for survival, we control paths which exit and return. A separate block estimate controls the entire late tail.

## 1. Coordinates and concentration

Write $z=(x,y)$, $Z_n=(X_n,Y_n)$ and
$$
 M=\begin{pmatrix}0&\alpha_1\\\alpha_2&0\end{pmatrix},
 \quad r=\sqrt{\frac{\alpha_2}{\alpha_1+\alpha_2}},
 \quad s=\sqrt{\frac{\alpha_1}{\alpha_1+\alpha_2}},
 \quad u=rx+sy,\quad v=rx-sy .
$$
These coordinates have unit gradient and are linearly independent. The conditional mean increment is $MZ_n/n$, so $u$ and $v$ have drift multipliers $1+\beta/n$ and $1-\beta/n$ respectively. Write $u_n=u(Z_n)$ and $v_n=v(Z_n)$. Constants $C,\kappa>0$ may change from line to line and may depend on the fixed parameters.

For either coordinate, each centered increment has conditional moment generating function bounded by $e^{\lambda^2/2}$ for every real $\lambda$. Indeed the steps of the two walkers are conditionally independent, and the centered contributions have range lengths $2r,2s$. Apply Hoeffding's lemma and $r^2+s^2=1$. The same estimate holds at time one.

Put
$$
 L_\pm(m,j)=\prod_{i=m}^{j-1}(1\pm\beta/i),\qquad j\ge m\ge1 .
$$
By summing logarithms these are comparable to $(j/m)^{\pm\beta}$ uniformly, since the differences from $\pm\beta/i$ in the logarithms are summable. In either coordinate $w=u,v$, the quantity
$$
 w_j/L_\pm(m,j)-w_m
$$
is a sum of centered increments divided by $L_\pm(m,i+1)$ at steps $i+1$. Conditional on the history at $m$, its two-sided maximal tail over $m\le j\le b$ is at most
$$
 2\exp\left(-\frac{h^2}{2\sum_{i=m}^{b-1} L_\pm(m,i+1)^{-2}}\right)
 \quad\text{at level }h>0,\quad b>m.                              \tag{1}
$$
This follows by stopping the exponential supermartingale at the first crossing on each side and optimizing the exponential parameter. For either sign the denominator sum is $O(m)$ when $b=2m$. For the plus sign it is $O(m)$ even with $b=\infty$ since $2\beta>1$.

In particular $u_n$ has a sub-Gaussian variance bound $C n^{2\beta}$, by starting at time one and including the first signs. For $v_n$, a sharper variance bound $V_n$ is given by
$$
 V_1=1,\qquad V_{n+1}=(1-\beta/n)^2V_n+1,\qquad
 V_n\le n/(1+2\beta)+1 .
$$
The recursion follows by conditioning and the inequality by substitution and induction. Thus with $a=\beta+1/2$,
$$
 \Pr(|u_n|\ge h)\le 2e^{-\kappa h^2/n^{2\beta}},\qquad
 \Pr(|v_n|\ge h)\le 2\exp[-(a-O(1/n))h^2/n].                     \tag{2}
$$
The coefficient $a$ in the second bound will match the comparison functions below.

## 2. Point-mass bounds

Write $p_n(z)=\Pr(Z_n=z)$. The reachable sites satisfy $|x|,|y|\le n$ and $x\equiv y\equiv n\pmod 2$. Every such site has positive probability since both signs always have positive conditional probability. We claim
$$
 \begin{aligned}
 p_n(z)&\le C n^{-a}e^{-\kappa v^2/n} &&\text{at all sites},\\
 p_n(z)&\ge C^{-1}n^{-a} &&\text{at reachable sites with } |u|,|v|\le\sqrt n .
 \end{aligned}                                                    \tag{3}
$$

For a destination site $z$, the forward transfer acting on a function of the preceding position is
$$
 (\mathcal P_n f)(z)=\sum_{d=(i,j)\in\{-1,1\}^2} w_n(z,d) f(z-d),\qquad
 w_n(z,d)=\frac{(1+i\alpha_1(y-j)/n)(1+j\alpha_2(x-i)/n)}4 .
$$
In particular $p_{n+1}=\mathcal P_n p_n$. We will only use comparison by this formula in an interior region where all four predecessors are reachable.

### 2.1 Local comparison

Take $\delta=\min(\beta-1/2,1-\beta)/100>0$. Use the two functions
$$
 E_n^{\eta,d_0}=n^{-a}\exp[-b_n v^2/n-d_0 u^2/n^{2\beta}],
 \qquad b_n=a+\eta n^{-\delta},
$$
where $(\eta,d_0)=(-1,0)$ for $F_n$ and $(+1,1)$ for $G_n$. We use the region
$$
 \mathcal R_n=\{|u|\le n^{\beta+2\delta},\ |v|\le n^{1/2+\delta}\}.
$$
It lies in $|z|=o(n)$, so at time $n+1$ all four predecessors of points of the right parity there are reachable for large $n$.

For either choice write $E_n=E_n^{\eta,d_0}$. Uniformly on $\mathcal R_n$,
$$
 \frac{E_{n+1}-\mathcal P_n E_n}{E_n}
 =\eta n^{-1-\delta}
  +\left[\eta(\delta-2a)n^{-\delta}-2n^{-2\delta}\right]\frac{v^2}{n^2}
  +O(n^{-1-2\delta}).                                             \tag{4}
$$

Here are details of the error control. The transfer weights have exact moments
$$
 \begin{aligned}
 \sum w_n &= 1+\beta^2/n^2,\\
 \sum d\,w_n &= Mz/n-\beta^2z/n^2,\\
 \sum ij\,w_n &=-(\alpha_1+\alpha_2)/n+\beta^2xy/n^2.
 \end{aligned}
$$
The diagonal second moments equal the zeroth. On the region and its bounded spatial enlargement, $\nabla\log E_n=O(n^{-1/2+\delta})$, its Hessian is $O(n^{-1})$ and higher spatial derivatives of the logarithm vanish. The third spatial derivatives of $E_n$ relative to $E_n(z)$ are therefore $O(n^{-3/2+3\delta})$ along each unit step in the two coordinates. The off-diagonal second moment is $O(n^{-1}+n^{2\beta-2+4\delta})$ and multiplies a relative derivative of order $O(n^{-1+2\delta})$. Thus
$$
 \frac{\mathcal P_n E_n}{E_n}
 =1-\frac{Mz\cdot\nabla\log E_n}{n}
   +\frac{\Delta E_n}{2E_n}+O(n^{-1-2\delta}).
$$
Here $Mz\cdot\nabla u=\beta u$, $Mz\cdot\nabla v=-\beta v$. The Laplacian term equals
$$
 -b_n/n+2b_n^2v^2/n^2
 +O(n^{-2\beta+4\delta}+n^{-\beta-1/2+3\delta}).
$$
The last error includes the mixed gradient product because $u,v$ need not be orthogonal. Both powers are $O(n^{-1-2\delta})$ by the choice of $\delta$.

Extending the formula in the time variable to $[n,n+1]$, the first two logarithmic derivatives are $O(n^{-1+4\delta})$ and $O(n^{-2+4\delta})$. Taylor expansion in time gives
$$
 \frac{E_{n+1}}{E_n}
 =1-\frac an+[a+\eta(1+\delta)n^{-\delta}]\frac{v^2}{n^2}
      +2\beta d_0\frac{u^2}{n^{2\beta+1}}+O(n^{-2+8\delta}).
$$
Subtracting cancels the growing-coordinate drift exactly at first order. The remaining quadratic coefficient is as in (4), since $2a=1+2\beta$.

For $F_n$ the coefficient of $v^2/n^2$ in (4) is positive for large $n$, and for $G_n$ it is negative. Also $E_{n+1}/E_n\to1$ uniformly here. Let $h_N^\pm=1$ and
$$
 h_{n+1}^\pm=h_n^\pm(1\pm 4 n^{-1-\delta})\quad(n\ge N).
$$
For $N$ large both sequences stay between $1/2$ and $2$ by summability. Formula (4) gives
$$
 h_{n+1}^+F_{n+1}\ge\mathcal P_n(h_n^+ F_n),\qquad
 h_{n+1}^-G_{n+1}\le\mathcal P_n(h_n^- G_n)
 \quad\text{on }\mathcal R_n .                                   \tag{5}
$$

### 2.2 Global comparison

Outside $\mathcal R_n$ at time $n+1$ the upper estimate $p_{n+1}\le C F_{n+1}$ follows from (2). Indeed if $|v|>n^{1/2+\delta}$, the gain in the exponent from replacing $a-O(1/n)$ by $a-(n+1)^{-\delta}$ is at least a positive constant times $n^\delta$, absorbing the factor $(n+1)^a$. Otherwise $|u|>n^{\beta+2\delta}$, giving an upper bound $2e^{-\kappa n^{4\delta}}$ while $F_{n+1}\ge (n+1)^{-a}e^{-C n^{2\delta}}$. Increasing one fixed multiplier to handle time $N$, we obtain $p_n\le C h_n^+F_n$ by induction using (5) inside. This proves the first part of (3).

For the lower bound use
$$
 Z_n^{\rm low}=\big(h_n^-G_n-e^{-6}h_n^+F_n\big)_+
$$
as a function of position. Where this is positive,
$$
 u^2/n^{2\beta}+2n^{-\delta}v^2/n<6
$$
because $h_n^-\le h_n^+$. Thus the positive support at time $n+1$ lies inside $\mathcal R_n$ for all sufficiently large $n$. There the second inequality in (5) minus $e^{-6}$ times the first gives
$Z_{n+1}^{\rm low}\le\mathcal P_n Z_n^{\rm low}$,
since the preceding positive part can only raise the right side. Take $N$ large enough that this support property holds throughout and the time-$N$ support of the correct parity lies inside the reachable square. Its sites have strictly positive probabilities, so one fixed positive multiple of $Z_N^{\rm low}$ is below $p_N$ on that parity. Induction proves the same lower bound for all later times. On the central square in (3), $G_n/F_n\ge e^{-3}$ and $F_n\ge e^{-a}n^{-a}$, proving (3) after adjusting constants for finitely many initial times.

## 3. Upper bound through time $c^2$

For each fixed integer difference $d=x-y$, the coordinate $v=(r-s)y+rd$ runs along a lattice of nonzero spacing $|r-s|$ when $y$ varies. This is where asymmetry is essential. Uniformly in the shift, summing the Gaussian in (3) over such a lattice costs at most $C\sqrt n$. Hence
$$
 \Pr(\sigma_c>n)\le \Pr(|X_n-Y_n|<2c)\le C c n^{-\beta}.          \tag{6}
$$
Since $\beta<1$, the sum of the survival probabilities up to time $c^2$ is $O(c^{3-2\beta})$, including time zero.

## 4. Survival lower bound by excluding returns

Let $\mathcal A_n=\{|u_n|,|v_n|\le\sqrt n\}$. It contains order $n$ reachable sites for large $n$, since the linear coordinate map is invertible and the original lattice has mesh two at fixed parity. Thus (3) gives
$$
 \Pr(\mathcal A_n)\ge \kappa n^{1/2-\beta}.                       \tag{7}
$$
We prove a matching survival lower bound at $n=\lfloor\theta c^2\rfloor$ for a sufficiently small fixed $\theta>0$.

Let $h>0$ be a constant such that $|u|,|v|\le hc$ implies $|x-y|<2c$. For either sign let $K\ge1$ bound $L_\pm(m,j)$ above on $m\le j\le2m$, uniformly in $m$. Fix $b=h/(3K)$, and choose $\theta$ small enough that $\sqrt n\le bc/2$. For $1\le m\le n$ let $E_m$ be the event of some visit to $|X_j-Y_j|\ge2c$ with $m\le j\le\min(2m,n)$. We claim, with constants independent of $\theta$ in this range and $\theta\le1$,
$$
 \Pr(E_m\cap\mathcal A_n)\le C c m^{-\beta} e^{-\kappa c^2/m}.     \tag{8}
$$

Split according to the position at $m$.

* If $|u_m|>bc$, the event $\mathcal A_n$ forces
$|u_n/L_+(m,n)-u_m|\ge|u_m|/2$
because $L_+(m,n)\ge1$. At $m=n$ this case is impossible. Otherwise (1) gives a conditional bound $2e^{-\kappa u_m^2/m}$ even for arbitrarily large $n/m$. Multiply by (3) and sum. Saving half the exponent in $u$ and summing a two-dimensional Gaussian in the invertible coordinates $u,v$ gives
$$
 C m^{1-a}e^{-\kappa c^2/m}\le C c m^{-\beta}e^{-\kappa c^2/m},
$$
using $\sqrt m\le c$.
* If $|u_m|\le bc$ but $|v_m|>bc$, save half the Gaussian exponent in (3). The sum of the remaining Gaussian over $|u|\le bc$ is at most $C c\sqrt m$. Indeed each strip $j\sqrt m\le v<(j+1)\sqrt m$ with $|u|\le bc$ has at most $C(c+1)(\sqrt m+1)$ lattice sites by covering each site by a disjoint unit square and enlarging the coordinate rectangle by fixed amounts. Sum the Gaussian bounds on these strips. This again gives (8).
* If both coordinates have modulus at most $bc$, then $E_m$ requires one of the two normalized deviations in (1) to exceed $bc$ by time $2m$, because $2Kbc<hc$. The conditional probability is at most $4e^{-\kappa c^2/m}$. The initial mass of this case is at most $C c m^{-\beta}$ by the same strip sum.

Take $m=1,2,4,\ldots$ up to $n$. All exit times through $n$ are covered. Writing $w=c^2/n$ and summing (8) backwards over these dyadic times gives
$$
 \frac{\Pr(\sigma_c\le n,\ \mathcal A_n)}{n^{1/2-\beta}}
 \le C\sqrt w\sum_{j\ge0}2^{\beta j}e^{-\kappa w 2^j}.
$$
This tends to zero as $w\to\infty$. Fix $\theta$ sufficiently small so the upper bound is less than half the constant in (7). Subtracting yields
$$
 \Pr(\sigma_c>n)\ge \tfrac12\kappa n^{1/2-\beta}.
$$
Hence $n\Pr(\sigma_c>n)$ gives the desired lower bound on the expectation, of order $c^{3-2\beta}$.

## 5. Entire late tail

We show that at every deterministic time $t\ge c^2$ there is a uniformly positive conditional probability of being outside the strip at time $t+m$ for a fixed block length $m=K_0 c^2$, with $K_0$ a sufficiently large integer. This argument takes place on the original unrestricted process, including its continuation after an exit.

Write the centered one-step noise as
$\xi_{i+1}=Z_{i+1}-(I+M/i)Z_i$
and put $e=(1,-1)^\mathsf T$. Given the history through $t$, the future difference has the representation
$$
 X_{t+m}-Y_{t+m}=d+\sum_{i=t}^{t+m-1} b_i^\mathsf T\xi_{i+1},
 \qquad b_i^\mathsf T=e^\mathsf T\prod_{j=i+1}^{t+m-1}(I+M/j),    \tag{9}
$$
where $d=e^\mathsf T\prod_{j=t}^{t+m-1}(I+M/j)Z_t$ is known at $t$. All coefficients are deterministic. Their norms are at most $C_{K_0}$ by the two eigenmode products and $(t+m)/t\le1+K_0$. On the last half of the block the norms are at least a constant independent of $K_0$, because both eigenmode products and their inverses are uniformly bounded for time ratios at most two, in one fixed invertible basis.

The conditional covariance of each noise increment is diagonal, with entries at least $1-\max(\alpha_1,\alpha_2)^2>0$. Martingale orthogonality thus gives a conditional variance at least $\kappa_0 m$ for the sum in (9), where $\kappa_0$ does not depend on $K_0$ (take $m\ge2$). The conditional moment generating bound for a linear combination with coefficients $b_i$ has variance proxy $\|b_i\|^2$, by the same independence argument as in section 1. The resulting sub-Gaussian tail gives a conditional fourth moment at most $C_{K_0}m^2$ for the centered sum by integration.

With $Y=(X_{t+m}-Y_{t+m})^2$, denoting conditional expectation by $\mathbb E_t$, it follows that
$$
 \mathbb E_tY\ge d^2+\kappa_0 m,\qquad
 \mathbb E_tY^2\le C_{K_0}(d^2+m)^2 .
$$
Choose $K_0$ large enough that $\kappa_0 K_0\ge8$. The conditional Paley–Zygmund inequality at half the mean gives
$$
 \Pr(Y\ge4c^2\mid\mathcal F_t)\ge p_0>0
$$
uniformly in the initial history. Indeed the ratio of the squared mean to the second moment is bounded below independently of $d,t,c$.

Consequently $\Pr(\sigma_c>t+m)\le(1-p_0)\Pr(\sigma_c>t)$ for $t\ge c^2$. Summing by blocks, using (6) at $c^2$, gives
$$
 \sum_{j\ge c^2}\Pr(\sigma_c>j)
 \le\frac{K_0 c^2}{p_0}\Pr(\sigma_c>c^2)
 \le C c^{3-2\beta}.
$$
Together with sections 3 and 4 this proves the theorem.

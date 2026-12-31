# Two time scales for the critical diamond

For [PC-91627](https://github.com/OpenRSI-Foundation/physics-commons/issues/15868), write
$$
 p=(\sqrt5-1)/2,\quad b=1-p=p^2,\quad \zeta=4b,\quad
 r=\frac{\log 2}{\log\zeta},\qquad \alpha=2(r-1).
$$
Here $r=1.63527\ldots$ and $\alpha=1.27055\ldots$. Use observation units, so that at depth $k$ each bond redraws at rate $\zeta^{-k}$. Let $q_k(T)$ be the probability of conduction throughout $[0,T]$ in stationarity.

**Theorem.** For each $\beta<\beta_*=\alpha r/(1+\alpha r)=0.67508\ldots$ there are positive constants $c,C$ such that
$$
 q(T)=\lim_{k\to\infty}q_k(T)\le C\exp(-cT^\beta),\qquad T\ge1.
$$
In particular $\beta=2/3$ works. This does not decide positivity of the exponential rate.

**Prior result.** [The prior submission #16066](https://github.com/OpenRSI-Foundation/physics-commons/issues/16066) already proves existence and a constructive asymptotic equivalent. Its §3 establishes an upper bound with exponent $\alpha/(1+\alpha)=0.55958\ldots$ by estimating a stationary predictor and sampling at separated times. We use its predictor method. The new ingredients are a sharp gate inequality, splitting only the atypically large predictors until they cross depth-dependent thresholds, and controlling a second conditional prediction by monotonicity. The first sample grid must contain many high predictors if success is to persist without a large martingale deviation. A single bad prediction on this grid is insufficient.

## 1. The one-sided gate inequality

Put $H(x)=1-(1-x_1x_2)(1-x_3x_4)$. We claim
$$
 (H(x)-p)_+^r\le \tfrac12\sum_{i=1}^4(x_i-p)_+^r,\qquad x\in[0,1]^4. \tag{1}
$$
Equivalently the factor on the power mean is $\zeta$ since $\zeta^r=2$. The exponent in that formulation is optimal by $x=(1,1,p,p)$.

Raise inputs below $p$ to $p$ and average within each branch. This increases the products and decreases the right-hand side. The two resulting pairs have values $p+u,p+xu$ respectively for $0\le x\le1$, $0<u\le b$, excluding the trivial case. We must show
$$
 \frac{H-p}{u}
   =2b(1+x)+A(x)u-2px(1+x)u^2-x^2u^3
   \le(1+x^r)^{1/r},\qquad A(x)=p(1+x^2)-4bx .
$$
For $x\le9/40$ the derivative in $u$ is nonnegative. It is minimized at $u=b$, $x=9/40$, since $A$ decreases. There it exceeds $0.02$. At $u=b$ the ratio equals 1.

For $x\ge9/40$, $x<1$, the three terms following $2b(1+x)$ are at most
$$
 \frac{A(x)_+^2}{8px(1+x)}
 \le 0.115(1-x)^2 .
$$
Indeed $A(x)/(1-x)=p(1-x)-(4b-2p)x/(1-x)$ decreases, so the coefficient after division by $(1-x)^2$ is maximized at $9/40$. Both numerical comparisons follow directly from $0.61803<p<0.61804$. On the other hand for $M=((1+x^r)/2)^{1/r}$,
$$
 M-(1+x)/2\ge (r-1)(1-x)^2/8 .
$$
The function $s^r$ has second derivative at least $r(r-1)$ on $(0,1]$ and first derivative at most $r$. Apply the two bounds to its midpoint Jensen gap. Since $r>13/8$ and $\zeta>3/2$, multiplication by $\zeta$ gives a coefficient above $0.115$. This proves (1), including $x=1$ by continuity. The convenient bounds $13/8<r<5/3$ follow by checking $\zeta^{13}<2^8$ and $\zeta^5>2^3$.

## 2. Predictors and a comparison for increasing functions

Let $f_d$ be the conducting indicator at depth $d$, $P_u$ the stationary Markov semigroup on configurations in its own observation units, and $Y_u=P_uf_d$. Means below use stationary product measure. We need the uniform estimates
$$
 \Pr(Y_u-p\ge z)\le C\exp(-cz^2u^\alpha),\qquad
 \mathbb E e^{\theta(Y_u-p)}\le\exp(C\theta^2u^{-\alpha})
 \quad (1\le u\le\zeta^d,\ z,\theta\ge0).                           \tag{2}
$$
Here and throughout, positive constants can change from line to line. We include the argument extending the predictor estimate of #16066 §3 to variable thresholds.

Write $a=4b^2=\zeta^{-\alpha}$. If four independent inputs have mean $p$ and variance $pb\,s$, the normalized variance of $H$ is $S(s)=\sum_{i=1}^4 c_i s^i$ with nonnegative coefficients, $S(1)=1$, $S'(1)=\zeta$, $c_1=a$. This follows by expanding the multilinear gate in centered inputs and taking squared coefficients, or by the explicit formula
$$
 S(s)=\big(1-2(1-p^2)^2+[1-2p^2+(p^2+pb s)^2]^2-p^2\big)/(pb).
$$
Every level takes one independent group of four descendant predictors into the predictor above them by $H$. A single bond starts with normalized variance $e^{-2u/\zeta^d}$.

Take $n=\lfloor\log_\zeta u\rfloor$ and $m=d-n$. Let $V_j$ be the predictor at level $m+j$ counting upwards from the bottom, so $V_n=Y_u$. Its normalized variance is $S^{\circ(m+j)}(e^{-2u/\zeta^d})$. After $m$ iterations this is uniformly below one. Indeed $1-S(1-x)\ge\zeta x/(1+C x)$ on $[0,1]$ by the derivative at zero of the left side and positivity for $x>0$. Iterate the reciprocal inequality and use $\zeta^{-m}/(1-e^{-2u/\zeta^d})=O(1)$. On the resulting interval $[0,s_*]$ with $s_*<1$, $S(s)\le\eta s$ for some $\eta<1$, and $S(s)\le as(1+C s)$. The product of the correction factors is bounded by geometric summability. Thus $\operatorname{Var}V_j\le C a^j$.

Set $W_j=((V_j-p)_+/a^{j/2})^r$. Its mean is bounded uniformly since $r<2$. By (1),
$$
 W_{j+1}\le\gamma\sum_{i=1}^4 W_{j,i},\qquad \gamma=2^{r-2}<1,
$$
with independent copies on the right. There exists $\delta>0$ with $\mathbb E e^{\delta W_j}\le2$ for all $j$. Indeed $W_0\le1$, and the inductive bound gives $\mathbb E e^{\delta W_{j+1}/\gamma}\le16$. Use $e^x-1\le x^{1-\gamma}e^x$ for $x\ge0$ and Hölder to bound the next excess over 1 by $(\delta \mathbb E W_{j+1})^{1-\gamma}16^\gamma\le1$ for small fixed $\delta$.

Iterating yields $\mathbb E\exp(\delta\gamma^{-l}W_n)\le2^{4^l}$ for $0\le l\le n$. For $y=z a^{-n/2}$ at least a fixed large $K$ and $z\le1$, take $l=\lfloor\log_2(y/K)\rfloor\le n$. Markov's inequality bounds the tail by $\exp(4^l[\log2-\delta(y/2^l)^r])\le e^{-c y^2}$. Bounded $y$ only changes $C$, and $z>1$ is trivial. This proves the first part of (2). For $U=Y_u-p$, $\sigma=u^{-\alpha/2}$, use
$$
 e^{\theta U}\le 1+\theta U+\tfrac12\theta^2 U^2 e^{\theta U_+}.
$$
The variance bound and the first tail estimate give $\mathbb E[U^2 e^{\theta U_+}]\le C\sigma^2 e^{C\theta^2\sigma^2}$ by completing the square in the exponent. Since $\mathbb E U=0$ this implies the second estimate, increasing $C$ if necessary.

For any nondecreasing $K$-Lipschitz function $\phi$ and $v\ge0$ set
$$
 Z=P_v\phi(Y_u),\qquad B=K Y_{v+u}-Z .
$$
Both are increasing in the starting bits by the common-redraw coupling and monotonicity of $x\mapsto Kx-\phi(x)$. By positive association of product measure, for $\theta\ge0$,
$$
 \mathbb E e^{\theta(Z-\mathbb E Z)}
 \le\mathbb E e^{\theta K(Y_{v+u}-p)}
 \le\exp(C\theta^2 K^2(v+u)^{-\alpha})\quad (1\le v+u\le\zeta^d).    \tag{3}
$$
Indeed the two centered exponentials for $Z,B$ are increasing, and the second has mean at least one.

## 3. Decomposing the high predictors

Choose any $1<v<r$ and put
$$
 s=T^{1/(1+\alpha v)},\quad L=\log s,\quad N=\lfloor T/s\rfloor .
$$
Work at large $T$ and then sufficiently large depth $k$ that $\zeta^k\ge 4T$. At each of the $N$ times $js$, $0\le j<N$, the conditional probability of success one step later is $Y_s$ of the current configuration. The actual next indicators minus these predictors are martingale differences bounded by one. Thus outside an event of probability $\le e^{-c N}$, persistence requires the predictors to have mean at least $p+b/2$. In particular the mean of their positive deviations to power $r$ is at least $(b/2)^r$.

At depth $h$ down from the root write $R=\zeta^h$. Each of the $n_h=4^h=R^{2r}$ subtrees has its own time divided by $R$. At any fixed sample its predictor $Y_{s/R}$ has positive deviation $y=(Y_{s/R}-p)_+$. Define
$$
 w_h=L^2(R/s)^{\alpha/2},\qquad d_h=w_h/L.
$$
Stop at depth $H$ equal to the first $h$ with $w_h\ge1$. Then $H=O(L)$, $R\le s$ throughout, and $w_h$ is bounded. For $1\le h\le H$ put
$$
 \phi_h(x)=\min\{1,(2(x-p)/d_h-1)_+\}.
$$
Its Lipschitz constant is $2/d_h$ and its stationary mean at $Y_{s/R}$ is at most $Ce^{-cL^2}$ by (2).

Start with a root whose deviation exceeds $w_0$ and split any node with deviation above its current threshold by (1). At the next depth $h$, ignore children with $y<d_h$. Their contribution to the right of (1) is at most $2d_h^r$, hence at most $C L^{-r}$ times the parent's $r$th power since successive $w_h$ have constant ratio. A child with $d_h\le y\le w_h$ contributes at most $w_h^r\phi_h(Y_{s/R})$ before the factor $1/2$. Continue splitting the children with $y>w_h$. The cumulative multiplicative cost is at most $(1-C L^{-r})^{-H}=O(1)$ because $r>1$. There are no continuing children at $H$.

Allow the omitted small roots a cost $w_0^r=o(1)$ per sample. Sum over the samples, extending all nonnegative stopped sums to all subtrees at that depth. For some $1\le h\le H$ we must therefore have
$$
 \frac1{N n_h}\sum_{j=0}^{N-1}\sum_{i=1}^{n_h}
       \phi_h(Y_{s/R}^{(i)}(js/R))\ \ge\
        \delta_h:=\frac{c_0}{L R^r w_h^r}.                         \tag{4}
$$
Here the time in parentheses denotes evaluation on the stationary configuration of that subtree. The denominator uses $2^{-h}n_h=R^r$ and $c_0>0$ is sufficiently small. Discard depths with $\delta_h>1$. At all remaining depths the stationary mean of each summand is below $\delta_h/4$ since $\delta_h\ge c/(L s^r)$.

## 4. Conditioning on a second time scale

Fix a surviving depth. Put $m=\lceil R s^{v-1}\rceil$, $t=ms$, and split the sample indices into residue classes modulo $m$. We have $R s^v\le t\le 2R s^v$. For a class of length $J$, $J\ge cT/t$ since $R\le s$ and $T=s^{1+\alpha v}$ with $\alpha>1$. Some class must satisfy (4) with the same threshold.

In a fixed class, condition successively on the full configuration one class step earlier. One may extend the stationary chains to negative times for the first step. Conditional on that configuration the $n_h$ summands at a given step are independent, bounded by one and nonnegative. Their conditional means are copies, evaluated on the preceding configuration, of
$$
 Z=P_{t/R}\phi_h(Y_{s/R}).
$$
The probability that (4) holds on the class while the sum of all conditional means is at most $J n_h\delta_h/2$ is at most $e^{-cJ n_h\delta_h}$. Indeed $\mathbb E(e^X\mid\mathrm{past})\le\exp((e-1)\mathbb E(X\mid\mathrm{past}))$ for $0\le X\le1$, and the successive compensated exponentials have product expectation at most one. Otherwise some preceding configuration has average conditional mean over the subtrees above $\delta_h/2$.

At that fixed preceding time the subtrees are independent in stationarity. Their conditional means have expectations below $\delta_h/4$. Apply (3) with Lipschitz constant $2/d_h$ and optimize the exponential Markov bound. The probability of this second alternative at the specified time is at most
$$
 \exp\left[-c n_h\delta_h^2 d_h^2((s+t)/R)^\alpha\right].
$$
The range restriction in (3) holds since $s+t\le4T\le\zeta^k$. No independence between consecutive preceding times is required.

Finally the two exponents satisfy, uniformly in the surviving depth,
$$
 \begin{aligned}
 J n_h\delta_h
 &\ge c T s^{-v} R^{r-1}w_h^{-r}/L
 \ge c T s^{r-1-v}L^{-1-2r},\\
 n_h\delta_h^2 d_h^2((s+t)/R)^\alpha
 &\ge c L^{-4} w_h^{2-2r}s^{\alpha v}
 \ge c L^{-4}s^{\alpha v}.
 \end{aligned}
$$
For the first inequality on the second step use $\alpha/2=r-1$ and $R\le s$, so $R^{r-1}(s/R)^{r(r-1)}\ge s^{r-1}$. As $v<r$, the first bound dominates $T/s=s^{\alpha v}$ for large $s$. Taking the union over depths, classes and sample times costs a polynomial factor only. Including the first martingale bound and passing to the depth limit yields
$$
 q(T)\le C\exp[-c\, T^{\alpha v/(1+\alpha v)} /(\log T)^4]
$$
for large $T$. Let $v$ be fixed sufficiently close to $r$ for the claimed exponent. In particular $v=8/5$ gives $\alpha v>2$ since $r>13/8$. Absorbing the logarithmic loss gives the stated $2/3$ bound.

# A uniform weak-contrast comparison for periodic trapping

## Result and scope

In [PC-91547, proposal 15648](https://github.com/OpenRSI-Foundation/physics-commons/issues/15648), write $m_i=1+v_i$ for a positive periodic sequence with period $n$, with $\sum_{i=0}^{n-1}v_i=0$. Set $\eta=\max_i|v_i|$. Starting at phase $i$ with probability $m_i/n$, the walk waits an exponential time of mean $m_i$ on each visit and then steps left or right with equal probabilities. The displacement $X_t$ is measured on the line. Let $B_t$ be the rate-one homogeneous walk and put

$$
 F_k(t)=\mathbb E(|X_t|-k)_+^2-\mathbb E(|B_t|-k)_+^2 .
$$

**Theorem.** For every period and every nonconstant sample the following assertions hold.

1. The coefficient $Q_k(t)$ of $\epsilon^2$ in $F_k(t)$ for $m_i=1+\epsilon v_i$ is strictly positive for every integer $k\ge1$ and every $t>0$. In fact the Taylor coefficients of $e^t Q_k(t)$ at zero are nonnegative, with a positive leading coefficient. Formula (6) below gives a quantitative lower bound.
2. For every integer $k\ge2$ one has $F_k(t)>0$ for **all** $t>0$ if $\eta\le 10^{-6}/k^3$. Independently, $F_k(t)>0$ for $t\ge k^2$ if $\eta\le10^{-7}$.
3. For a fixed period $n\ge5$, the single condition $\eta\le 10^{-6}/(n-1)^3$ gives strict comparison simultaneously for every integer $k\ge1$ and every $t>0$.

The constants are conservative. A [separate extension](extension.md) removes the contrast constraint in an explicit large-time central regime. The unrestricted finite-contrast problem remains open in this argument. For $v=0$ the laws agree exactly.

The starting identities and final reduction are from Zhang and Cui, [*Displacement beyond a threshold in a periodic trap model*, fixed source, Sections 2–4](https://github.com/DelicateNorman/periodic-trap-displacement/blob/644e8c06ca718f574ecd4f01c87ddaba2aa336cf/proof.md) (denoted ZC). Their proofs include all times for periods at most four, short and long times for each fixed sample, and finite certificates for further words. The estimates below treat arbitrary real profiles and all periods. In particular the smallness condition in part 2 is independent of the period.

## 1. Reduction and quadratic term

Let $D f(x)=(f(x+1)+f(x-1))/2-f(x)$, $V=\operatorname{diag}(v_i)$, $M=I+V$, $R=(sM-D)^{-1}$ and $R_0=(sI-D)^{-1}$ on the line. Brackets denote spatial averaging, $[K](x)=n^{-1}\sum_{i=0}^{n-1}K_{i,i+x}$. Throughout, $s>0$ initially, and a tilde denotes the time Laplace transform. By ZC (3)–(5),

$$
 F_k(t)=\tfrac12\{H_t(k-1)-H_t(k+1)\},\qquad
 \widetilde H=[R-R_0]/s^2=[R_0 V R V R_0]. \tag{1}
$$

For the last identity expand the resolvent twice. The first-order term vanishes by the mean-zero assumption. To recall the normalization, the displacement resolvent is $[MRM]$ and $s^2 MRM=sM+D+DRD$. Consequently the displacement law difference equals $D^2H_t$. Applying $D^2$ to the one-sided test $(x-k)_+^2$ gives masses $1/4,-1/4$ at $k-1,k+1$ and symmetry doubles their contribution.

Write $H^{(2)}_t$ for the coefficient of $\epsilon^2$ under the scaling above. Its transform is $[R_0 V R_0 V R_0]$. The coefficient also follows from the clock expansion in Section 3 below. Write $p_j(t)=\Pr(B_t=j)$ and set

$$
 z=1+s,\qquad C=\sqrt{z^2-1},\qquad \rho=z-C.
$$

The homogeneous resolvent has kernel $\widetilde p_j=\rho^{|j|}/C$, by the difference equation with a unit source. Use the frequencies $q=2\pi j/n$ modulo $2\pi$, with Fourier coefficients $b_q=n^{-1}\sum_i v_i e^{iqi}$. The average $n^{-1}\sum_i v_i v_{i+x}$ equals $\sum_{q\ne0}|b_q|^2\cos(qx)$. We fold each frequency into $0<q\le\pi$ by reflection, retaining the weights of both members of a pair. Thus $Q_k=\sum_q|b_q|^2 Q_{k,q}$, where

$$
 \widetilde Q_{k,q}
 =\frac{\rho^k}{C^2}
  \sum_{j\in\mathbb Z}(k-j)\rho^{|j|+|k-j|-k}\cos(jq).
 \tag{2}
$$

Indeed the two outer homogeneous kernels in (1) convolve to $-\partial_s\widetilde p$. The centered difference of that convolution at $l$ is $l\widetilde p_l$, as follows by differentiating $(\widetilde p_{l-1}-\widetilde p_{l+1})/2=\operatorname{sgn}(l)\rho^{|l|}$.

For a fixed $q$ write $a=\cos(q/2)$, $b=\sin(q/2)$, $x=a^2$, $d=z^2-x$ and $A_k=(1-\cos(kq))/(4b^2)$. The closed form of (2) is

$$
 \widetilde Q_{k,q}
 =\rho^k\left[
   \frac{z}{2Cd}\left(k+\frac{ab\sin(kq)}{d}\right)
   +\frac{A_k}{d}\left(1+\frac{2a^2 b^2}{d}\right)
 \right]. \tag{3}
$$

For details, the terms $0\le j<k$ in the sum in (2) give $k/2+A_k$. Set $r=\rho^2$ and $U=r e^{iq}$. The remaining terms give

$$
 k\Re\frac{U}{1-U}+
 \Re\left[(1-e^{ikq})\frac{U}{(1-U)^2}\right].
$$

Use $1+2\Re(U/(1-U))=zC/d$ and
$U/(1-U)^2=((2z^2-1)\cos q-1+2izC\sin q)/(8d^2)$. This yields (3).

## 2. A positive series and its lower bound

For series in $w=1/z$ write $\preceq$ for coefficientwise order. All the expansions in this section converge for $0<w<1$. In particular $\rho=(1-\sqrt{1-w^2})/w$ has nonnegative coefficients. The key bound is

$$
 (1-x)\frac{z}{C d^2}\ \preceq\ 2\frac{z}{C d}. \tag{4}
$$

To see this put $c_j=4^{-j}\binom{2j}{j}$,
$D_j=\sum_{l=0}^j c_{j-l}x^l$ and
$E_j=\sum_{l=0}^j(l+1)c_{j-l}x^l$.
The quotient $z/(Cd)$ has coefficients $D_j$ at degrees $2j+2$ and $z/(Cd^2)$ has coefficients $E_j$ at degrees $2j+4$. The list $c_j,c_{j-1},\ldots,c_0$ is increasing. Each prefix average is at most its full average $(2j+1)c_j/(j+1)=2c_{j+1}$, using $\sum_{i=0}^j c_i=(2j+1)c_j$ by induction. Weighting by the decreasing sequence $1,x,\ldots,x^j$ therefore gives $(1-x)D_j\le 2c_{j+1}(1-x^{j+1})\le2c_{j+1}$ by summation by parts.

For every $j\ge0$,

$$
 (1-x)E_j\le 2D_{j+1}.
$$

Indeed the case $j=0$ follows from $2D_1=1+2x$. For induction use $E_j=D_j+xE_{j-1}$ and the prefix estimate to get $(1-x)E_j\le2c_{j+1}+2xD_j=2D_{j+1}$. This proves (4).

For $\sin(kq)<0$, set $y=kq$. We have $-\sin y\le 2y/9$. This is immediate for $y\ge9/2$. On $\pi\le y\le9/2$ use
$-\sin y=\cos(3\pi/2-y)\le1-4(3\pi/2-y)^2/\pi^2$ by concavity of sine on $[0,\pi/4]$ applied to the half angle. The maximum of the resulting quadratic minus $2y/9$ is $1-\pi/3+\pi^2/324<0$. Hence $2(a/b)|\sin(kq)|\le8k/9$ in the adverse case. For either sign $(a/b)|\sin(kq)|\le 2k$ using $a/b\le2/q$.

Define the nonnegative comparison kernel $B_{k,q}$ by

$$
 \widetilde B_{k,q}=\frac{\rho^k z}{Cd},\qquad
 B_{k,q}(t)=\int_0^t p_k(t-u)g_q(u)\,du,\qquad
 g_q(u)=e^{-u}\cosh(a u).
$$

The transform formula follows by convolution. Equations (3)–(4) give

$$
 \frac{k}{18}\widetilde B_{k,q}\preceq
 \widetilde Q_{k,q}\preceq
 5 k^2\widetilde B_{k,q}. \tag{5}
$$

The first term of (3) is between $k/18$ and $5k/2$ times $\widetilde B_{k,q}$. The second is nonnegative and at most $5 A_k\widetilde B_{k,q}$ since $1\preceq z/C$ and (4) applies. Use $A_k\le k^2/2$. The upper constant $5$ follows for all $k\ge1$.

A power $w^j$ for $j\ge1$ inverts to $e^{-t}t^{j-1}/(j-1)!$. These series invert term by term by nonnegativity and Laplace uniqueness, with local uniform convergence by their radii of convergence in $w$. Thus $e^t Q_k(t)$ has the asserted coefficient signs, including a positive coefficient at degree $k+1$. Writing $B_k=\sum_q|b_q|^2 B_{k,q}$, we obtain

$$
 \frac{k}{18}B_k(t)\le Q_k(t)\le5k^2 B_k(t),\qquad B_k(t)>0. \tag{6}
$$

## 3. Clock remainder for $0<t\le k^2$

We use elementary properties of $p_l(v)=e^{-v} I_l(v)$, where for $l\ge0$ the power series is $I_l(v)=\sum_{j\ge0}(v/2)^{2j+l}/(j!(j+l)!)$. The probabilities are decreasing in $l\ge0$. Indeed $d_l=p_l-p_{l+1}$ satisfies the heat equation on $l\ge0$ with $d_{-1}=-d_0$. Its bounded generator plus $2I$ has nonnegative entries and the initial data are nonnegative. Direct differentiation gives

$$
 p_{l-1}-p_{l+1}=2l p_l/v,\qquad
 p_l'=(l/v-1)p_l+p_{l+1}\le (l/v)p_l .
 \tag{7}
$$

We will need $p_k$ increasing on $[0,k^2]$. The series gives $v^2 I_k''+v I_k'=(v^2+k^2)I_k$. Thus $Y=v I_k'/I_k$ satisfies $Y'=(v^2+k^2-Y^2)/v$. The function $Y-v$ starts at $k>0$ in the limit at zero. It cannot first reach zero at $0<v<k^2$ since there its derivative at a zero would be $k^2/v-1>0$. This proves the assertion.

The clock formula ZC (3) integrates the Jensen gap of $(t-\int_0^u m_{i+B_r}\,dr)_+$ over operational time $u$, with a uniform average over initial phases $i$ and the indicator $B_u=l$. It follows directly by Laplace transformation as the killed rate-one walk has resolvent $R$. Given $N$ jumps by time $u$, the fractions of the $N+1$ holding intervals (including the final incomplete one) are uniform on the simplex, independent of the jump signs and of $u$. Thus the physical clock through $u$ is $u(1+Z)$ where $Z$ is a weighted average of visited $v_i$ with these fractions. It satisfies $|Z|\le\eta$ and has phase average zero for each realization.

With $S_N$ the embedded simple walk, let $\mathbb E_N$ include signs, fractions and a uniform initial phase. Integration over $u$ now gives

$$
 H_t(l)=\sum_{N\ge0}\mathbb E_N
 \left[{\bf1}_{S_N=l}\{f_N(1+Z)-f_N(1)-Zf_N'(1)\}\right],
 \quad
 f_N(g)=\int_0^\infty(t-gu)_+e^{-u}\frac{u^N}{N!}\,du .
$$

The second derivative at $g>0$ is
$f_N''(g)=e^{-t/g}t^{N+2}/(N!g^{N+3})$.
In particular

$$
 H^{(2)}_t(l)=\sum_{N\ge0}h_{N,l}(t),\qquad
 h_{N,l}(t)=\mathbb E_N[{\bf1}_{S_N=l}Z^2]\,
                 \frac{e^{-t}t^{N+2}}{2N!}. \tag{8}
$$

Analytic differentiation near zero contrast is justified by the factorial on compact time intervals. The transform of (8) agrees with the resolvent expansion in Section 1, either by direct integration or by differentiating under the time transform at a fixed $s>0$ on a sufficiently small contrast interval. For the latter, the second-derivative sum is bounded by a constant times $t^2 e^{O(|\epsilon|)t}$ there. In particular $H^{(2)}_t(l)\le \eta^2 t^2 p_l(t)/2$ and tends to zero at spatial infinity. Hence

$$
 H^{(2)}_t(k-1)=2\sum_{j\ge0}Q_{k+2j}(t)\ge H^{(2)}_t(k+1).
$$

We estimate the sum for $0<v\le 2k^2$. By (7) and spatial monotonicity,

$$
 \begin{aligned}
 \sum_{l\ge k} l^2 p_l(v)
 &=\frac{v}{2}\Big(k p_{k-1}(v)+(k+1)p_k(v)
                         +2\sum_{l\ge k+1}p_l(v)\Big)\\
 &\le \left(k^2+v(k+1/2)+v^2/k\right)p_k(v)
 \le 8 k^3 p_k(v).
 \end{aligned}
$$

Here $\sum_{l\ge k+1}p_l\le k^{-1}\sum_{l\ge k+1} l p_l
=v(p_k+p_{k+1})/(2k)$. By (6), summing under the positive convolution against $g_q$ gives

$$
 H^{(2)}_v(k+1)\le H^{(2)}_v(k-1)\le 80 k^3 B_k(v)
 \qquad(0<v\le 2k^2). \tag{9}
$$

Suppose now $k\ge2$, $t\le k^2$ and $\eta\le 10^{-6}/k^3$. For $|u|\le\eta$ and $X=|N-t|/k$,

$$
 \left|\log\frac{f_N''(1+u)}{f_N''(1)}\right|
 \le 2\eta (|N-t|+3)+2t\eta^2
 \le 2k\eta(X+2).
$$

Indeed the logarithm equals
$-(N-t+3)\log(1+u)+t[u/(1+u)-\log(1+u)]$, and the absolute derivative of the expression in brackets is at most $4|u|$ here. The relative error of the second derivative is at most $8 k\eta e^X$, by $|e^L-1|\le|L|e^{|L|}$, $2k\eta\le1/4$ and $(X+2)e^{-3X/4}\le2$.

Use Taylor's integral remainder, (8) and $e^X\le\sum_{h=\pm1/k}e^{h(N-t)}$. For either $l=k-1,k+1$ this yields

$$
 |H_t(l)-H^{(2)}_t(l)|
 \le 8 k\eta\sum_{h=\pm1/k}
 e^{t(e^h-1-h)-2h}H^{(2)}_{te^h}(l).
$$

The exponential factors are at most $e^2<8$, since $e^h-1-h\le h^2$ for $|h|\le1/2$. For $h<0$, $B_k(te^h)\le B_k(t)$ by monotonicity of $p_k$ up to $k^2$ in the convolution. For $h>0$ change variables $u=e^h u'$ in that convolution. Then $g_q(e^h u')\le g_q(u')$ and $p_k(e^h v)\le e^{kh}p_k(v)$ by (7), so $B_k(te^h)\le e^{(k+1)h} B_k(t)\le5 B_k(t)$. Both times are below $2k^2$. Taking half the difference in (1), using (9) and (6), we conclude

$$
 |F_k(t)-Q_k(t)|
 \le 8 k\eta\cdot8\cdot(1+5)\cdot80 k^3 B_k(t)
 \le 552960\,\eta k^3 Q_k(t) < Q_k(t). \tag{10}
$$

## 4. A period-independent bound for $t\ge k^2$

Write $\lambda(\theta)=1-\cos\theta$ and $\lambda_q=\lambda(q)$. We first bound (6) from below. For $t/2\le u\le t$, $k\ge2$ and $t\ge k^2$, (7) gives

$$
 p_k(u)\ge p_0(u)\prod_{l=1}^k(1+2l/u)^{-1}
 \ge p_0(u)e^{-k(k+1)/u}
 \ge \frac{1}{120\sqrt t}.
$$

Indeed $k(k+1)/u\le3$, and integrating $e^{-u\lambda(\theta)}$ on $|\theta|\le t^{-1/2}$ in the Fourier integral for $p_0$ gives $p_0(u)\ge e^{-1/2}/(\pi\sqrt t)$. Also $g_q(u)\ge e^{-\lambda_q u}/2$ because $1-a\le2(1-a^2)=\lambda_q$. Therefore

$$
 Q_k(t)\ge \frac{k\sqrt t}{8640}
       \sum_{q\ne0}\frac{|b_q|^2}{1+t\lambda_q}.
 \tag{11}
$$

Here $\int_0^{t/2} g_q(u)\,du\ge t/[4(1+t\lambda_q)]$, using $1-e^{-y}\ge y/(1+y)$.

To estimate the remainder, on the cyclic cell with normalized Euclidean inner product define

$$
 D_\theta f(i)=\tfrac12(e^{i\theta}f(i+1)+e^{-i\theta}f(i-1))-f(i),
 \qquad T=(sM-D_\theta)^{-1},\qquad T_0=(sI-D_\theta)^{-1}.
$$

In the exponentials $i$ denotes the imaginary unit. For $s>0$, testing (1) on the plane wave $e^{i\theta j}$ and averaging the initial phase gives

$$
 \widetilde F_k(s)-\widetilde Q_k(s)
 =\int_{-\pi}^{\pi}
 \frac{\sin(k\theta)\sin\theta}{(s+\lambda(\theta))^2}
 \langle v,(T-T_0)v\rangle\,\frac{d\theta}{2\pi}.
 \tag{12}
$$

The outer resolvents act on the constant cell vector. The inner product for a real sequence has the same value at opposite angles by transposition. In (12) and below take both signed frequencies in the cell Fourier sum. All factors extend analytically off the nonpositive real axis, since $-M^{-1/2}D_\theta M^{-1/2}$ is positive semidefinite.

Consider $s$ with $|\arg s|\le 2\pi/3$ and put $r=|s|>0$. Then $|s+\lambda|\ge(r+\lambda)/2$ for $\lambda\ge0$. Assume $\eta\le1/4$. Since $\|sT_0\|\le 2$,

$$
 \begin{aligned}
 |\langle v,(T-T_0)v\rangle|
 &\le \frac{r\eta}{1-2\eta}\|T_0^*v\|\|T_0v\|\\
 &\le 4\eta\sum_q\frac{|b_q|^2}{|s+\lambda(\theta+q)|}.
 \end{aligned}
$$

This uses $T-T_0=-s T_0 V(I+sT_0V)^{-1}T_0$ and Fourier diagonalization. Put $A=r+\lambda(\theta)$ and $L=r+\lambda(\theta+q)$. We have $r+\lambda_q\le2(A+L)$ by the triangle inequality for chord lengths on the circle, and $|\sin(k\theta)\sin\theta|\le2k\lambda(\theta)$. In (12) we obtain the bound

$$
 \begin{aligned}
 |\widetilde F_k-\widetilde Q_k|
 &\le64\eta k\sum_q |b_q|^2
     \int_{-\pi}^{\pi}\frac{1}{A L}\,\frac{d\theta}{2\pi}\\
 &\le256\eta k\sum_q\frac{|b_q|^2}{(r+\lambda_q)\sqrt r}.
 \end{aligned} \tag{13}
$$

Indeed $1/(AL)\le 2(1/A+1/L)/(r+\lambda_q)$ and the average of $1/A$ is $1/\sqrt{r(r+2)}$.

Invert on the two rays $\arg s=\pm2\pi/3$, $r\ge1/t$, joined by the circular arc $r=1/t$ through the positive real axis. This is a deformation of a vertical inversion line to the right of $1/t$. The closed region between the contours avoids the spectrum, (13) gives $O(r^{-3/2})$ on large connecting arcs, and $\Re s$ there is bounded above by the vertical line's real part. Thus the discarded integrals tend to zero. The functions being inverted are continuous with at most polynomial growth by their probabilistic definitions and (8).

On the rays use $r+\lambda_q\ge1/t+\lambda_q$ and scale $y=rt$. The dimensionless factor from the rays and arc together is bounded by

$$
 \frac1\pi\int_1^\infty y^{-1/2}e^{-y/2}\,dy+\frac{2e}{3}
 \le \frac{2e^{-1/2}}{\pi}+\frac{2e}{3}<\frac52 .
$$

Consequently

$$
 |F_k(t)-Q_k(t)|
 \le640\eta k\sqrt t\sum_q\frac{|b_q|^2}{1+t\lambda_q}
 \le 5529600\,\eta Q_k(t). \tag{14}
$$

This is strictly below $Q_k(t)$ for $\eta\le10^{-7}$ and also for $\eta\le10^{-6}/k^3$ with $k\ge2$. This proves part 2 together with (10).

## 5. All thresholds at a fixed period

Apply part 2 to $2\le k<n$. ZC Theorem 1 supplies strict positivity at $k=1$. To make clear how the finite list suffices, ZC Theorem 3 gives $F_{k+n}=\nu_n*F_k+\nu_k^0*F_n$ for $k\ge1$ and $F_n(t)>0$. The auxiliary hitting laws in that theorem start from a **uniform** phase. The hitting time over one full period is the homogeneous first-passage path with its clock changed by the periodic means. Its phase-averaged clock is the homogeneous one, so Jensen's inequality for $(t-u)_+$ gives the sign at $n$ by ZC (6). It is strict on paths with a suitably long initial hold and a rapid sequence of forward steps. Both convolution measures charge every positive open interval. Induction therefore gives part 3.

All estimates are analytic. No finite numerical test is used to infer the sign at untested parameters.

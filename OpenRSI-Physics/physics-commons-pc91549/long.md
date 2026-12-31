# Uniform long-time convexity and extreme ranks

Continue the notation of [the short-time proof](short.md). All results below are analytic. No upper time cutoff is evaluated numerically.

**Theorem.** There is a finite $T$ such that $t_r''(v)>0$ whenever $t_r(v)\ge T$, simultaneously for every $r\ge0$. Consequently there are $0<v_-<v_+<1$ such that every quantile outside $(v_-,v_+)$ has strictly positive curvature on the entire half-line. There is also a $\delta>0$ such that **every** independent rank mean with $k/N\le\delta$ or $(N-k+1)/N\le\delta$ is strictly convex on the entire rate half-line, allowing infinity at zero in the problem's sense.

## 1. Strict curvature of the reciprocal decay rate

Use $r=F(y)=y^2/(1-e^{-y})$ and $\lambda=r e^{-y}$. For $y>0$ put $u=(\log r)'=2/y-1/(e^y-1)>0$, where primes on these functions mean $y$ derivatives. With $f=1/\lambda=e^y/r$,

$$
 \frac{f''F'-f'F''}{fr}=u(1-u)(1-2u)-u',
 \qquad -u'=\frac{2}{y^2}-\frac{1}{4\sinh^2(y/2)}>\frac{1}{y^2}.
$$

The first term is nonnegative unless $1/2<u<1$. In that range its magnitude is bounded by $1/(6\sqrt3)$ by differentiation. This suffices for $y\le16/5$ since $25/256>1/(6\sqrt3)$. Otherwise $u<2/y<5/8$ and $y<4$. Thus $u(1-u)(2u-1)\le1/16<1/y^2$. This proves $(d/dr)^2(1/\lambda)>0$ for all $y>0$.

For $y$ in any compact subinterval of $(0,\infty)$ the pole formula (6) in [the fixed note](https://github.com/DelicateNorman/resetting-quantile-curvature/blob/fd4d6b6c8a69bf05a60193b502c6aa73dc953f40/proof.md) gives

$$
 L(t,r)=\log Q_r(t)=-\lambda t+\log(2y/F')+O(e^{-ct})
$$

for some $c>0$, including all mixed derivatives through order two of the error. Indeed $D\ge u^2$ in the cut integral, and the logarithmic derivatives in the rate of $D$ are bounded uniformly by its polynomial dependence on the rate with nonnegative coefficients. Polynomial factors from differentiation are absorbed by the exponential. At the level through $(t,r)$ this gives

$$
 \frac{t_r''(v)}{t}
 =\lambda\frac{d^2}{dr^2}(1/\lambda)+o(1)
$$

uniformly on that compact interval, by using $t_r'(v)=-L_r/L_t$ and differentiating once more. The limiting expression is strictly positive.

## 2. Simultaneously vanishing rate and diverging time

The problem here is that the pole approximation loses its uniform error as $y\to0$. Let $k=t^{-1/2}$ temporarily, $x=y/k$, $g=e^{-x^2}/\sqrt{\pi}$, $E=\operatorname{erfc}(-x)$ and $G=g+xE$. We use equations (7) and (10) of the fixed note, writing $p=F'$ and

$$
 q=e^{\lambda t}p Q_r(t)=kG+\int_0^\infty e^{-t(y^2+u^2)}u^2 R(y,u)\,du .
$$

For $0\le y\le1$ the first two $y$ derivatives of $R$ and $R$ itself are bounded on $u\ge0$. In detail, for bounded $u$ the divided-difference formula (10) writes $R=(2/\pi)P/d$ with analytic numerator and denominator. The denominator is $D/(u^2+y^2)>0$ off the origin and equals one at the origin. The numerator uses divided differences of entire functions at $u^2,-y^2$, which are analytic even at coincident arguments by their power series. For $u\ge1$ use $R=(2/\pi)[p\sin u/(uD)-1/(u^2+y^2)]$ and $D\ge u^2$. The first two $y$ derivatives of $D$ are bounded there by the explicit expression for $D$. This also gives the one-sided derivatives at $y=0$ by dominated convergence.

Consider any sequence $t\to\infty$, $y\to0$ including $y=0$. The following bounds hold without restrictions on $x$:

$$
 \begin{aligned}
 q &= k G+O(k^3g),\\
 t q_t &= -kg/2 +O(k^3g(1+x^2)),\\
 t^2 q_{tt} &= (kg/2)(x^2+3/2)+O(k^3g(1+x^2)^2),\\
 q_y &= E+ O(k^2g(k+x)),\\
 q_{yy}&=2g/k+O(kg(1+x^2)),\\
 t q_{ty}&=xg+O(k^2 g(1+x^2)(k+x)).
 \end{aligned}
$$

Indeed $G'=E$, $E'=2g$. Each differentiated remainder is estimated by changing variables $u=kw$ **after** differentiation. Each $t$ derivative multiplied by $t$ introduces a factor bounded by $x^2+w^2$. A $y$ derivative on the exponential contributes $-2x/k$, and two such derivatives contribute $(4x^2-2)/k^2$. The remaining Gaussian moments in $w$ are finite.

As $k^2(1+x^2)=k^2+y^2\to0$, the relative errors in the first three lines vanish. Hence $q q_{tt}>q_t^2$ eventually, since the ratio of the leading terms is $2(G/g)(x^2+3/2)\ge3$. In particular $L_{tt}>0$. Also $G\ge G(0)>0$ and every fixed power of $x$ times $g$ is bounded. The remaining estimates and $L=-\lambda t-\log p+\log q$ give derivatives in $y$ at fixed $t$,

$$
 L_y=-\lambda' t+O(\sqrt t),\quad L_{yy}=O(t),\quad
 L_{yt}=-\lambda'+O(t^{-1/2}),\quad
 L_t=-\lambda+O(1/t)<0 .
$$

Here $\lambda'(0)=p(0)=1$ and all derivatives of $F$ used above remain bounded near zero by removability. Thus $h=-L_y/L_t<0$ eventually, and $|h|/t\to\infty$. It follows that

$$
 L_{yy}-(p'/p)L_y+2hL_{yt}+h^2L_{tt}>0
$$

eventually, because the first pair is $O(t)$, the third term is asymptotic to $2|h|$, and the last is nonnegative. Dividing by $-p^2 L_t>0$ proves positive quantile curvature along every such sequence.

If no $T$ as in the theorem existed, there would be a sequence of failures at $t\to\infty$. By the short-time and high-rate theorem we could assume $r<40000$, and pass to a subsequence with $y$ tending to a finite limit. Sections 1 and 2 exclude respectively a positive limit and zero. This proves existence of $T$.

## 3. Extreme quantiles and ranks

Take $T>1$, increasing it if necessary. For $r\le40000$ survival obeys $Q_r(T)\ge e^{-40000T}Q_0(T)>0$ by the event with no reset. Thus $v_+=1-e^{-40000T}Q_0(T)$ and $v_-=e^{-400}\operatorname{erfc}(5)$ suffice by the two time regimes and the uniform high-rate result.

For clarity the rank argument does not require a prior justification of differentiating an improper integral. Let $c(r,v)=t_r''(v)$, continuous for $r\ge0$, $0<v<1$, by the locally differentiable renewal series and the strictly positive hitting density. Write $J=[v_-,v_+]$. Negative values are confined to the compact rectangle $[0,40000]\times J$, so $c\ge-M$ globally for some finite $M>0$. On each of the fixed intervals $I_-=[v_-/4,v_-/2]$ and $I_+=[(1+v_+)/2,(3+v_+)/4]$ the function $c$ has a common positive lower bound $m$ for $0\le r\le40000$.

The beta weight $w_{k,N}$ is proportional to $v^{k-1}(1-v)^{N-k}$. When $k/N$ is small,

$$
 \frac{\sup_J w_{k,N}}{\inf_{I_-}w_{k,N}}
 \le (4/v_-)^{k-1}
 \left(\frac{1-v_-}{1-v_-/2}\right)^{N-k}.
$$

This tends to zero uniformly as the allowed upper bound on $k/N$ decreases to zero, since then $N\ge1/(k/N)$. For $k/N$ near one the analogous bound is

$$
 \frac{\sup_J w_{k,N}}{\inf_{I_+}w_{k,N}}
 \le \left(\frac{2v_+}{1+v_+}\right)^{k-1}
        \left(\frac{4}{1-v_+}\right)^{N-k}.
$$

This second bound tends uniformly to zero as the allowed upper bound on $(N-k+1)/N$ tends to zero, which also forces $N\to\infty$. This is the reason for the $+1$ in the upper-rank condition.

Choose $\delta$ so small that in either respective case $M\int_J w_{k,N}<m\int_{I_\pm}w_{k,N}$. Then $\int_0^1 c(r,v) w_{k,N}(v)\,dv>0$ for every rate, as an extended integral. For any finite chord $r_0<r_1$ and $r\in(r_0,r_1)$ the linear interpolant minus the quantile equals

$$
 \int_{r_0}^{r_1}
 \frac{(\min(r,u)-r_0)(r_1-\max(r,u))}{r_1-r_0}
 c(u,v)\,du .
$$

This identity follows by two integrations by parts. Integrate against $w_{k,N}$ and interchange the integrals using the global lower bound $-M$ and Tonelli's theorem after adding $M$. The result is strictly positive. The beta integral is exactly the independent rank mean, which is finite at every positive rate. If the zero-rate endpoint has infinite mean the strict chord conclusion is automatic. This proves the theorem.


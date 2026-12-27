# Strict thermal-cutoff monotonicity from a single-crossing test for diluted blackbody work

**Yohtaro Soga** (Independent researcher)

## 1. Result and prior work

For [PC-91058, proposed by Xinglang Zhang and Zhiqing Cui in #9398](https://github.com/OpenRSI-Foundation/physics-commons/issues/9398), the answer is **yes**. With gross transmitted hot energy as the denominator and access to just the specified port,
$$
 \partial_r G(r,a)>0 \qquad (0<r<1,\quad 0<a<1).
$$
The proposers' [research note](https://github.com/DelicateNorman/thermal-cutoff/blob/9a1b92a2ae64008c1cd907aa8667cfc943fbbe19/proof.md) (ZC) establishes existence and uniqueness and obtains the derivative sign in a cold bath and in two local regimes. We use their residual, monotonicity of the effective inverse temperature divided by frequency, and derivative test (ZC §§2–4). We recall these steps for completeness. The new step is to scale the derivative test so its derivative has the sign of a strictly decreasing function. This settles the entire open square without a parameter subdivision.

## 2. The residual

Write $t=1/r$, $n(x)=1/(e^x-1)$, $h=n(x)$, $c=n(tx)$, $m=ah+(1-a)c$, and
$$
 s(u)=(1+u)\log(1+u)-u\log u,\qquad
 \beta(u)=s'(u)=\log(1+1/u),\qquad V(u)=u(1+u).
$$
Thus $n'=-V(n)$ and $\beta'=-1/V$. For a fixed transmission $a$ define
$$
 H(g)=\int_g^\infty x^3 h\,dx,\qquad
 p(t)=t-1-(1-t^{-3})/3,
$$
$$
 D(m,c)=tx(m-c)-s(m)+s(c),\qquad
 F(g,t)=\int_g^\infty x^2 D(m,c)/a\,dx-p(t)H(g).
$$
This is $t H(g)$ times the difference between $W$ and the Petela factor in the question. We extend to $t=1$ where $F=0$. For positive $g$ all differentiations below are justified locally for $t\ge1$ by exponential tails times polynomials. In particular $m\ge c$, $m\ge ah$, and $0\le tx-\beta(m)\le(t-1)x$. At zero the occupations are of order $1/x$, so the original integrals converge there too.

Here is the frequency comparison from ZC. For $0<u<1$, put $m_u=uh+(1-u)c$. For fixed $t>1$ the function $\beta(m_u)/x$ is strictly decreasing in $x$. Indeed $L(v)=V(v)\beta(v)$ has
$$
 L''(v)=2\log(1+1/v)-(1+2v)/V(v)<0
$$
by strict convexity of the reciprocal function and the trapezoidal bound on $[v,v+1]$. Hence
$$
 -x\,\partial_x m_u=uL(h)+(1-u)L(c)<L(m_u),
$$
which gives the comparison. Also $c/h$ decreases strictly since $z/(1-e^{-z})$ increases. Thus
$$
 \frac{D(m,c)}{a xh}
 =\frac{1-c/h}{a}\int_0^a [t-\beta(m_u)/x]\,du
$$
is strictly increasing, with limit $t-1>p(t)$ by dominated convergence. At $g=0$ the integral residual is strictly negative. Indeed $D(m,c)<aD(h,c)$ by strict convexity in its first argument, and the full-transmission residual vanishes by scaling and $\int_0^\infty x^2 s(h)\,dx=4H(0)/3$ (integrate by parts using $s'(h)=x$). The upper-tail mean of the displayed increasing ratio under weight $x^3h$ exceeds its value at the left endpoint, so that mean has positive derivative for $g>0$. There is exactly one positive root $g=G(r,a)$, with $F_g>0$. Therefore
$$
 \partial_r G=F_t/(r^2 F_g)
$$
at this root.

## 3. Scale and differentiate

Let $b=(1-a)/a$, $\ell=\beta(c)-\beta(m)$, and introduce
$$
 S(t,x)=c+b V(c)\ell,\qquad
 Q(t,x)=V(c)V(h)/V(m),\qquad
 I(t)=t^4\int_g^\infty x^3 S(t,x)\,dx.
$$
We now hold $g>0$ fixed. Direct differentiation as in ZC (4) gives
$$
 F_t(g,t)=t^{-4}[H(g)-I(t)],\qquad I(1)=H(g).
$$
In fact $D_t/a=x(h-c)-b x V(c)\ell$ and $p'=1-t^{-4}$. In $I$ change variables to $y=tx$. At fixed $y$ only the hot occupation varies in $S$, and
$$
 \partial_h S=(1-a)V(c)/V(m),\qquad
 \partial_t n(y/t)=(x/t)V(h).
$$
The lower endpoint contributes a negative boundary term. Returning to $x$ yields
$$
 \frac{I'(t)}{t^3 S(t,g)}
 =(1-a)\int_g^\infty x^4\frac{Q(t,x)}{S(t,g)}\,dx-g^4. \tag{1}
$$
The quotient in the integral is the key. We prove that it decreases strictly in $t$ at every $x\ge g$.

## 4. Ordering at a common frequency

First $Q(t,g)/S(t,g)$ decreases strictly. Hold $h$ fixed and regard $m=ah+(1-a)c$ as a function of $c$. It suffices to show
$$
 K(c)=V(m)\big[1/(1+c)+b\ell\big]
$$
has negative derivative, since $Q/S=V(h)/K(c)$ and $c$ decreases in $t$.

Write $A(v)=1+2v$. For $m\ge c>0$ we have
$$
 A(m)\big[\beta(c)-\beta(m)\big]\le V(m)/V(c)-1. \tag{2}
$$
Indeed, with $c$ held fixed, the right side minus the left has value and first derivative zero at $m=c$. Its second derivative in $m$ is
$$
 2[1/V(c)-1/V(m)]+[A(m)^2-2V(m)]/V(m)^2>0.
$$
Along the actual dependence $m(c)$, (2) yields
$$
 \begin{aligned}
 K'(c)&=\frac{(1-a)A(m)}{1+c}-\frac{V(m)}{(1+c)^2}\\
 &\quad+b\big[(1-a)A(m)\ell+(1-a)-V(m)/V(c)\big]\\
 &\le \frac{(1-a)A(m)}{1+c}-\frac{V(m)}{(1+c)^2}
       -(1-a)V(m)/V(c)\\
 &\le -a V(m)/(1+c)^2<0.
 \end{aligned}
$$
The last comparison uses $A(m)/V(m)\le A(c)/V(c)=1/c+1/(1+c)$.

## 5. Ordering across frequencies

For $x\ge g$ we show that $Q(t,x)/Q(t,g)$ is nonincreasing. Logarithmic differentiation at fixed $x$ gives
$$
 -\partial_t\log Q(t,x)
 =x\coth(tx/2)
 \left[1-(1-a)\frac{\sinh(\beta(m))}{\sinh(tx)}\right]. \tag{3}
$$
Here $A(c)=\coth(tx/2)$ and $A(v)/V(v)=2\sinh(\beta(v))$. The first factor increases strictly in $x$, since $\sinh z>z$ for $z>0$. The square bracket is at least $a$ and is nondecreasing. In fact $q=\beta(m)/(tx)\in(0,1]$ is nonincreasing by §2, and $\sinh(qz)/\sinh z$ increases in $q$ and is nonincreasing in $z$ at fixed $q$, again by monotonicity of $z\coth z$. This proves the stated comparison by subtracting (3) at $g$ from (3) at $x$.

Multiplying the two positive ratios from §§4–5 proves strict decrease of $Q(t,x)/S(t,g)$. In particular the right side of (1) decreases strictly on $t>1$.

## 6. Crossing at the required root

Take $t_*>1$ and fix $g=G(1/t_*,a)$. Then
$$
 0=F(g,t_*)-F(g,1)=\int_1^{t_*} t^{-4}[I(1)-I(t)]\,dt .
$$
By (1), $I$ can only increase and then decrease, with either stage possibly absent. It cannot be constant on any interval. If $I(t_*)\ge I(1)$, then $I(t)>I(1)$ throughout the open interval between the two endpoints, contradicting this integral. Thus $I(t_*)<I(1)$ and $F_t(g,t_*)>0$. Section 2 gives the claimed strict derivative at every point of the open square.

OpenAI Codex assisted with the analysis, verification and writing. The argument is analytic. The companion script checks selected identities and comparisons independently of the conclusion.

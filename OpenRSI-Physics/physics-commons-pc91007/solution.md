# Rigidity of diffusing rotors with cubic memory

A solution of [Physics Commons PC-91007](https://github.com/OpenRSI-Foundation/physics-commons/issues/9008#issuecomment-8102533399)

**Theorem.** On the circle of length $2\pi$ write $e(x)=(\cos x,\sin x)$. Suppose $u>0$ is periodic and $C^{1,2}$, $A$ is $C^1$ with values in $\mathbb R^2$, and
$$
 u_t=\tfrac12 u_{xx}-\partial_x(u A\cdot e'),\qquad
 A'=\tfrac13\int_{-\pi}^{\pi}e\,u^3\,dx-A,\qquad
 \int_{-\pi}^{\pi}u\,dx=2\pi .
$$
If both $u$ and $A$ are bounded for all real times, then $u\equiv1$ and $A\equiv0$.

The question and its special cases are due to Xinglang Zhang and Zhiqing Cui. Their [supporting note](https://github.com/DelicateNorman/cosine-memory/blob/55f47506de51e5547331fc7386e9a2f6ab39ddb5/proof.md) addresses fixed rays, rigid rotation and small amplitudes in Sections 8–10. Here the direction and size of the field are unrestricted. The only computer-assisted step concerns two elementary affine functions on a half-line with two real parameters. The complete rational calculation is in [check.py](check.py).

## 1. A monotone quantity

Use the average $E f=(2\pi)^{-1}\int_{-\pi}^{\pi} f(x)\,dx$, so $Eu=1$. To retain the ordinary length normalization in the memory equation, put $k=2\pi/3$. Define
$$
 p=E(eu),\quad r=|p|,\quad M=E(e'e'{}^T u),\quad
 I=E(u_x^2/u),\quad H=E(u\log u).
$$
The matrix $M$ is positive definite with trace one. Let $s\in(0,1/2]$ be its smaller eigenvalue. At each fixed time rotate the angular coordinate so that $p=(r,0)$, with an arbitrary origin if $r=0$. Write $C=E(\cos x\,u^3)$ in this coordinate. Thus $p\cdot E(eu^3)=rC$. All time differentiations below use fixed laboratory coordinates.

The challenge is that the first moments of $u$ and $u^3$ can point in opposite directions. A narrow peak can make the cubic moment large even when it carries little mass. We use entropy dissipation to control the cost of such peaks, and a multiple of $r^2$ to reduce the loss in the field estimate. Specifically, set
$$
 L=A\cdot p-2H+\tfrac52 r^2 .
$$
Integration by parts gives $p'=-p/2+MA$ and $H'=-I/2+A\cdot p$. Hence
$$
 L'=krC+I+A^TMA+A\cdot(5Mp-\tfrac72 p)-\tfrac52 r^2.
$$
Completing the square in $A$ gives, with $B=p^TM^{-1}p$,
$$
 L'\ge krC+I-\tfrac{49}{16} B+\tfrac{25}{4}(r^2-p^TMp)
      =krC+I-c(s)B,\qquad
 c(s)=\tfrac{49}{16}-\tfrac{25}{4}s(1-s).                     \tag{1}
$$
The equality uses $\mathrm{Id}-M=(\det M)M^{-1}$. In particular $3/2\le c(s)\le49/16$.

We will prove a uniform bound
$$
 sL'\ge \eta r^2 \quad\text{for some absolute }\eta>0.       \tag{2}
$$

Two estimates on $I$ will be used. First $B\le I$, since $p=E(e'u_x)$ and Cauchy–Schwarz gives $(v\cdot p)^2\le(v^TMv)I$ for every vector $v$. Also $B\le r^2/s$. Second, choose $\theta$ so that $q=\sin^2(x-\theta)$ satisfies $E(qu)=s$. Then $E(\cos(2x-2\theta)u)=1-2s$ and $E(\sin^2(2x-2\theta)u)\le4s(1-s)$ by concavity of $q(1-q)$. Integrating by parts and applying Cauchy–Schwarz gives
$$
 sI\ge \frac{(1-2s)^2}{1-s}.                                \tag{3}
$$
The angles defining $q$ and $C$ may differ.

## 2. Two bounds for the cubic moment

The first bound will be useful when $r$ is small. Introduce the mass coordinate $y=\int_0^x u(z)\,dz$ on $[0,2\pi]$ and $w(y)=u(x(y))$. The function $w(y)\exp(i x(y)/2)$ is antiperiodic on this interval. The integral of the squared modulus of its derivative is at least one quarter of the integral of its squared modulus, by the Fourier frequencies $n+1/2$. With $E_y$ denoting the average in $y$,
$$
 E u^3=E_y w^2\le4 E_y\big(w_y^2+\tfrac14\big)=4I+1 .
$$
Since $u^3-3u+2=(u-1)^2(u+2)\ge0$, this implies
$$
 C\ge 3r-4I.                                                 \tag{4}
$$

For the second bound let
$$
 h=1-\cos x,\qquad m=1-r,\qquad f=hu.
$$
Then $Ef=m>0$, and the mass change $y=m^{-1}\int_0^x f(z)\,dz$ now gives a function $w(y)=f(x(y))$ vanishing at both endpoints. The Dirichlet inequality on $[0,2\pi]$ yields
$$
 E f^3=m E_y w^2\le4m E_y w_y^2=4m^2 E(f_x^2/f).
$$
The change is smooth in the interior. The quadratic vanishing of $f$ at each endpoint gives finite $E(f_x^2/f)$ and makes $w$ an admissible zero-trace Sobolev function. Expanding the derivative and integrating the cross term gives
$$
 E(f_x^2/f)=E(h u_x^2/u)+E((h_x^2/h-2h_{xx})u)
           =E(h u_x^2/u)+m\le2I+m .
$$
This choice of weight also gives a nonnegative polynomial. With $z=\cos x$,
$$
 W=z+\tfrac4{27}(1-z)^3=\tfrac1{27}(1+2z)^2(4-z).
$$
Consequently
$$
 C\ge E(Wu^3)-\tfrac{16}{27}m^2(2I+m).                     \tag{5}
$$

## 3. Keeping enough of the positive contribution

Write $g=(1+2\cos x)/3$, $b=E(gu)=(1+2r)/3$. We claim
$$
 E(Wu^3)\ge\max\left\{\tfrac92 b^3,\ \tfrac43 b^4/s\right\}. \tag{6}
$$
For $a\ge0$ with $b-as>0$, Hölder's inequality applied to $(g-aq)_+ u$ gives
$$
 E(Wu^3)\ge (b-as)^3/D(a)^2,\qquad
 D(a)=E\left[\frac{(g-aq)_+^{3/2}}{\sqrt W}\right].
$$
Use zero for the integrand where $W=0$. For $\phi(z)=\sqrt{(1+2z)_+/(4-z)}$ we have $D(0)=E\phi(\cos x)$. The substitution $\sin(x/2)=(\sqrt3/2)t$ on $[0,2\pi/3]$ gives
$$
 D(0)=\frac{\sqrt3}{\pi}\int_0^1
 \sqrt{1-t^2}\,(1-t^2/4-3t^4/8)^{-1/2}\,dt .
$$
The series of $(1-v/4-3v^2/8)^{-1/2}$ has nonnegative coefficients and converges at $v=1$. Its first three coefficients are $1,1/8,27/128$. For $0\le v\le1$ the remaining terms sum to at most
$(5/3-1-1/8-27/128)v^3$, since $\sqrt{8/3}<5/3$. Under the weight $4\sqrt{1-t^2}/\pi$ on $[0,1]$, the first three moments of $v=t^2$ are $1/4,1/8,5/64$ by elementary integration. Thus
$$
 D(0)^2\le\frac3{16}\left[
 1+\frac1{32}+\frac{27}{1024}
 +\frac5{64}\left(\frac53-1-\frac18-\frac{27}{128}\right)\right]^2
 <\frac29 .
$$
This proves the first part of (6).

For the other part, $g\le1$ gives
$$
 D(a)\le E\big[\phi(\cos x)(1-aq)_+^{3/2}\big]
       \le \tfrac12 E(1-aq)_+^{3/2}.
$$
Indeed $q$ is unchanged by $x\mapsto x+\pi$, and $\phi(z)+\phi(-z)\le1$ on $[-1,1]$. For $|z|\ge1/2$ this follows from the single nonzero term. For $|z|\le1/2$ squaring the desired inequality reduces it to
$$
 2\sqrt{(1-4z^2)(16-z^2)}\le 8-5z^2.
$$
The difference of the squared sides, right minus left, is $180z^2+9z^4$.

For $0<a\le1$, we have $\sqrt a\,E(1-aq)_+^{3/2}\le\sqrt a(1-a/2)\le\sqrt{8/27}$. For $a\ge1$ integrate on a quadrant and substitute $t=\sqrt a\sin(x-\theta)$ to obtain
$$
 \sqrt a\,E(1-aq)_+^{3/2}
 =\frac2\pi\int_0^1 \frac{(1-t^2)^{3/2}}{\sqrt{1-t^2/a}}\,dt
 \le\frac2\pi\int_0^1\sqrt{1-t^2}\,dt=\tfrac12 .
$$
Thus $D(a)^2\le2/(27a)$. Choosing $a=b/(4s)$ gives the coefficient $729/512>4/3$ in front of $b^4/s$, proving (6).

## 4. The scalar comparison

Set $X=sI$, $Z=sB$, and
$$
 P=\max\{\tfrac92 b^3s,\tfrac43 b^4\},\qquad
 \begin{aligned}
 F_1(Y)&=3kr^2s+(1-4kr)Y,\\
 F_2(Y)&=kr(P-\tfrac{16}{27}m^3s)+(1-\tfrac{32}{27}krm^2)Y.
 \end{aligned}
$$
Equations (1), (4), (5) and (6) imply
$$
 sL'\ge \max\{F_1(X),F_2(X)\}-c(s) Z .
$$
Since $Z\le\min\{r^2,X\}$, both slopes are at most one and $c(s)>1$, replacing $X$ by $Y=\max\{X,r^2\}$ and $Z$ by $r^2$ can only decrease the lower bound. By (3), it suffices to show
$$
 \max\{F_1(Y),F_2(Y)\}-c(s)r^2\ge\eta r^2,\qquad
 Y\ge\max\{r^2,(1-2s)^2/(1-s)\}.                             \tag{7}
$$

Use $k_0=209/100<k<21/10=k_1$, as follows for example from the alternating series for $\pi/4=\arctan(1/2)+\arctan(1/3)$. For $r\le1/10$, the first slope is at least $4/25$. If $s\ge3/10$, use $Y\ge r^2$ and
$$
 3k_0(3/10)+4/25>c(3/10)\ge c(s).
$$
If $s\le3/10$, then $Y\ge(4/10)^2/(7/10)$ and
$$
 (4/25)(4/10)^2/(7/10)>(49/16)/100\ge c(s)r^2 .
$$
These estimates have uniform positive margins in (7).

For $1/10\le r\le1$ and $0\le s\le1/2$ the following exact subdivision proves (7). The endpoints enlarge the physical domain and cause no singularity in (7). For each closed box $[l,h]\times[d,e]$ enclosing $(r,s)$ put
$$
 \begin{aligned}
 u_0&=(1+2l)/3,\qquad v_0=1-l,\\
 P_0&=\max\{\tfrac92 u_0^3d,\tfrac43u_0^4\},\\
 T&=c(d)h^2,\qquad y_0=\max\{l^2,(1-2e)^2/(1-e)\},\\
 a_1&=3k_0l^2d,\qquad b_1=1-4k_1h,\\
 a_2&=k_0lP_0-\tfrac{16}{27}k_1h v_0^3e,\qquad
 b_2=1-\tfrac{32}{27}k_1h v_0^2.
 \end{aligned}
$$
By monotonicity of the separate nonnegative factors and the decrease of $c(s)$ and $(1-2s)^2/(1-s)$ on this interval, we have $c(s)r^2\le T$, $Y\ge y_0$, and $F_i(Y)\ge a_i+b_iY$.

Require $b_2>0$. The box passes if $a_2+b_2y_0>T$. Otherwise require $a_1+b_1y_0>T$ and either $b_1\ge0$ or
$$
 (a_1-T)b_2>(a_2-T)b_1.
$$
In the last case the falling first line meets the rising second line above $T$. Every passing box therefore supplies a strictly positive uniform margin on the whole ray $Y\ge y_0$.

Starting with the stated rectangle, [check.py](check.py) bisects both intervals of every box that does not pass. The numbers of passing leaves at successive depths 2 through 9 are
$$
 1,\ 18,\ 64,\ 262,\ 512,\ 311,\ 339,\ 324.
$$
The 1,831 closed boxes cover the rectangle. The verifier uses only integers and rational arithmetic. Run it with `python -B check.py`. The minimum of these finitely many positive margins is positive and $r^2\le1$. Together with the small-$r$ estimates this proves (7), hence (2).

## 5. Both ends of the time axis

The assumed bounds make $L$ bounded, since $u\log u$ extends continuously to zero. By (2), $L$ is nondecreasing. On each infinite half of the time axis its continuous nonnegative derivative has finite integral. There are sequences tending to $+\infty$ and to $-\infty$ along which $L'\to0$.

On either sequence (2) implies $r\to0$ and $B\le r^2/s\le L'/\eta\to0$. By (1) and (4),
$$
 (1-4kr)I\le L'+c(s)B .
$$
It follows that $I\to0$. Since $\int |u_x|\,dx\le2\pi\sqrt I$ and $Eu=1$, we have $u\to1$ uniformly on both sequences. Hence $H\to0$ there and boundedness of $A$ gives $L\to0$ at both ends. Monotonicity forces $L\equiv0$.

Finally (2) gives $r=0$ everywhere. The exact derivative in Section 1 now reads $0=I+A^TMA$, so $A=0$ and $u=1$ for every time. This proves the assertion.

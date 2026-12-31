# Uniform quantile curvature at short times and high rates

Write $H=1-Q$ and $t=t_r(v)$ for the model of [Physics Commons #15653](https://github.com/OpenRSI-Foundation/physics-commons/issues/15653). The following estimates address two simultaneous limits left open by the fixed-quantile result in [Zhang and Cui, section 11](https://github.com/DelicateNorman/resetting-quantile-curvature/blob/fd4d6b6c8a69bf05a60193b502c6aa73dc953f40/proof.md). All decimal bounds in this proof denote rationals.

**Theorem.** For every $0<v<1$, the second rate derivative of $t_r(v)$ is strictly positive at each point with $t\le 1/100$ or $r\ge40000$. This includes the right derivative at zero. Hence every independent rank mean is strictly convex on $[40000,\infty)$, and each quantile with $v\le e^{-400}\operatorname{erfc}(5)$ is strictly convex on the entire rate half-line.

The last claim follows since $H(1/100,r)\ge e^{-400}\operatorname{erfc}(5)$ for $r\le40000$, by counting hits with no reset. The rank claim follows by integrating strict chords against the positive beta density of the corresponding uniform order statistic. The continuous positive density, differentiability and exponential tails at positive rates follow from the renewal expansion in sections 2–3 of the cited fixed manuscript.

## 1. The endpoint and the moving saddle

Suppose $0<t\le.01$ and $rt^2\le4$. Use the CDF expansion in the original issue. For $m\ge1$, put

$$
 f_m(u)=\frac{m e^{-m^2/(4u)}}{2\sqrt\pi u^{3/2}},\qquad
 H_m=(-1)^{m-1}\int_0^t e^{-ru} f_m(u)
 \left[\frac{(r(t-u))^{m-1}}{(m-1)!}+
 \frac{(r(t-u))^m}{m!}\right]du.
$$

Then $H=\sum H_m$. Indeed $\widehat f_m(s)=e^{-m\sqrt s}$, so summing the transformed geometric series gives $(s+r)e^{-\sqrt{s+r}}/[s(s+re^{-\sqrt{s+r}})]$ for large $s$, the renewal transform. Local convergence through two derivatives follows by the factorial denominators and the Gaussian in $m$.

Let $I=H_1$, $A=\int_0^t e^{-ru} f_1(u)\,du$, and let $\mathbb E$ denote expectation with respect to this integrand divided by $A$. Put $X=t-u$, $M=\mathbb E X$, $U=1+rM$, $I=AU$. A subscript $I$ denotes the further change of density by $(1+rX)/U$. Define

$$
 h=e^{-rt} f_1(t)/A,\quad k=h+r,\quad
 \phi(u)=(\log f_1)'(u)=\frac{1-6u}{4u^2},
 \quad a=M/t,\quad b=1-a.
$$

Both densities of $X$ have negative log second derivative at least $\kappa=(1-3t)/(2t^3)$, in the sense $-(\log p)''\ge\kappa$. We record the bounds

$$
 h M\le1,\quad \mathbb E X^2\le 2M^2,\quad
 \mathbb E X^3\le6 M^3,\quad
 \mathrm{Var}_I X\le1/\kappa,\quad
 k=\mathbb E\phi(u)\ge\phi(bt).
$$

For the first three, the survival $S(x)$ of $X$ has increasing hazard, since $S(x)/p(x)$ is the integral over $z\ge0$ of the decreasing ratios $p(x+z)/p(x)$. Thus $S(x)\le e^{-hx}$ and $S(x+z)\le S(x)S(z)$. Integrating the latter in $z$ and then against $1$ or $x$ gives the moment inequalities. For the variance, the increasing score $-(\log p_I)'$ has slope at least $\kappa$, so its covariance with $X$ is at least $\kappa\mathrm{Var}_I X$ by the independent-copy formula. Integration by parts gives this covariance as $1-\mathbb E_I X\,p_I(0)\le1$. The final identity follows by integrating the derivative of $e^{-ru}f_1(u)$, and the inequality by convexity of $\phi$ on the integration range.

Also $a\ge2.8t$. Indeed on $0\le X\le.13t$ the log slope $r-\phi(t-X)$ is at least $-1/(3t^2)$ since $.87^2>.75$. Conditioning on this interval reduces the mean. There the density divided by that of the truncated exponential of mean parameter $3t^2$ is increasing, so the conditional mean is at least $3t^2[1-z/(e^z-1)]$ with $z=.13/(3t)\ge13/3$, which exceeds $2.8t^2$. In particular

$$
 .235/b^2\le k t^2\le4+1/2.8<4.36,\qquad b>.2.
$$

## 2. A curvature inequality without Laplace inversion

Set $D=I_t/I=k/U$, $s=-I_r/I$, and $\alpha=I_{tt}I/I_t^2$. Differentiating gives

$$
 s=t-\mathbb E_I X-M/U=bt-\frac{M+r\mathrm{Var}X}{U},
 \quad I_{rt}=I-t I_t,\quad I_{tt}=Ah\phi(t).
$$

In particular $t\ge s\ge bt-M\ge t(1-2a)$ and also

$$
s/t\ge b-2.1t/a-4.3t b^2,\quad
 \alpha=\frac{\phi(t)}k\left[1-\frac r k(1-hM)\right]\le b^2,
 \quad \frac{1}{Dt}\le a+4.3t b^2<1.
$$

Here $M/U\le1/k$ since $hM\le1$, and $r\mathrm{Var}X/U\le\mathrm{Var}X/M\le2.1t^3/M$ by the same score argument as for $\mathrm{Var}_I X$.

Set $d=t-s$, $Y=hM$. Then

$$
 k(d-1/D)\ge k(M+M/U)-U=Y-(1-Y)/U.
$$

This is nonnegative when $Y\ge1/2$, and always at least $-1$. If $Y<1/2$ then $r/k=1-Y/(kM)>1-.5/(.235\cdot2.8)>.238$, so $\alpha\le.881 b^2$.

By differentiating the log of the integral,

$$
 \begin{aligned}
 B=(\log I)_{rr}
 &=\mathrm{Var}_I(X+X/(1+rX))-\mathbb E_I[X^2/(1+rX)^2]\\
 &=\mathrm{Var}_I X+(2\mathrm{Var}X-M^2)/U^2\\
 &\le\min(6M^2,\ 2.1t^3+(4.3t^2 b^2)^2).
 \end{aligned}
$$

Indeed $\mathbb E_I X^2\le6M^2$, $\mathbb E_I X\ge M$ and $\mathrm{Var}X\le M^2$.

The quantity controlling the implicit curvature of a level of $I$ is

$$
 \mathcal C= -I_{rr}/I-2s I_{rt}/I_t-s^2\alpha
 =s^2(1-\alpha)+2s(d-1/D)-B .
$$

We claim $\mathcal C/t^2>.2t$. If $a\le.1$ then $s/t\ge.8$, and the first two terms are at least $s^2(1-b^2)$. Indeed if $Y<1/2$ the extra $.119s^2 b^2$ exceeds $2s/k\le.086st b^2$. This gives $\mathcal C/t^2\ge.64(1.9a)-6a^2>.6a$.

Otherwise divide $[.2,.9]$ for $b$ at $.25,.35,.5,.65,.8$. For each resulting interval $[c,e]$ put $L=c-.021/(1-e)-.043 e^2$ and $J=.021+(.043e^2)^2$. Direct rational substitution gives $s/t\ge L>0$ and

$$
 \mathcal C/t^2\ge
 \min\{ L^2(1-e^2)-J,\ L^2(1-.881e^2)-.086 e^3-J\}>.003 .
$$

The alternatives are $Y\ge1/2$ and $Y<1/2$, respectively.

## 3. Controlling the other summands

Normalize the five entries

$$
 (I_r/t,\ tI_t,\ I_{rr}/t^2,\ I_{rt},\ t^2 I_{tt})/I
 =(A_1,A_2,A_3,A_4,A_5).
$$

Their magnitudes are bounded by $1,5/t,3,5/t,2/t^2$ respectively and $A_2>1$, by the preceding formulas and direct differentiation of the integral. Replacing $I$ in the numerator only by $H$ changes each entry by less than $\epsilon=10^{-8}t^4$. Here are details to make this numerical margin reproducible.

Use $f_m(u)/f_1(u)\le m e^{-(m^2-1)/(4t)}$ on $0<u\le t$. For each of the two monomials in the integrand put $z=r(t-u)$, so $0\le z\le4/t$. At a fixed point measure increments in $r,t$ in units $1/t,t$, respectively. Derivatives of the exponential through order two cost at most one times itself, while $z$ and its derivatives through order two cost at most $5/t$ each. The interior product rule through order two on $e^{-ru}z^j$ has at most $(j+1)^2$ terms each bounded by $e^{-ru}(5/t)^j$. For $m\ge2$ the endpoint vanishes, except at the second time derivative when $m=2$ and the extra normalized term has magnitude $t^2 r e^{-rt} f_2(t)/I\le 8h e^{-3/(4t)}$. For a mixed derivative take the rate derivative first, preserving the factor $t-u$ even in the term with $m=2$. Thus the total change is at most

$$
 \sum_{m\ge2}100m^6(5/t)^{m+1}e^{-(m^2-1)/(4t)}
 <\epsilon .
$$

After division by $t^4$ every summand increases up to $.01$, and there the ratio is below $1/2$ and twice the first term below $10^{-8}$.

Now $\mathcal C/t^2=-A_3+2A_1A_4/A_2-A_1^2 A_5/A_2^2$. Along the segment to the perturbed entries $|A_1|\le2$, $A_2\ge1/2$, $|A_4|\le6/t$, $|A_5|\le3/t^2$. The sum of the absolute partial derivatives of this rational function is below $1000/t^2$. Hence the perturbed expression remains positive. For the perturbed entries it is exactly $H_t t_r''(v)/(I t^2)$ by implicit differentiation. This proves the first region.

## 4. Beyond the saddle

In the notation of sections 1 and 4 of the fixed manuscript, set

$$
 w=e^{-y},\quad r=F(y)=y^2/(1-w),\quad
 p=F'(y),\quad \lambda=rw,\quad z=y^2t,\quad
 C=1-(1+y/2)w,\quad A=2y/p=(1-w)^2/C,\quad a=\log A .
$$

We prove strict convexity whenever $y\ge20$ and $z\ge1.9y$. This region contains the rest of the theorem. Indeed if $rt^2>4$ and either $t\le.01$ or $r\ge40000$, then $r\ge40000$, hence $y>20$ and $yt>2\sqrt{1-w}>1.9$. If $rt^2\le4$ and $r\ge40000$, then $t\le.01$.

The elementary bounds needed here are

$$
 1\le A,\qquad -yw/2\le a'\le0,\qquad 0\le a''\le yw,
 \qquad 0<p'/p\le.051,\qquad
 .9\le-\lambda'/\lambda\le1,\qquad \lambda''/\lambda\le1.
$$

They follow by substitution in

$$
 \begin{aligned}
 a'&=2w/(1-w)-(1+y)w/(2C),\\
 a''&=-2w/(1-w)^2+yw/(2C)+(1+y)^2 w^2/(4C^2),\\
 p'/p&=1/y-a',\quad \lambda'/\lambda=2/y-1/(1-w),\\
 \lambda''/\lambda&=(\lambda'/\lambda)^2-2/y^2+w/(1-w)^2,
 \end{aligned}
$$

using $y^j w\le20^j e^{-20}$ for $0\le j\le2$.

We use the pole and cut formula (6) of the fixed manuscript, whose contour derivation is in its section 4. Write

$$
 \begin{aligned}
 \mathcal L=\log Q&=a-\lambda t+\log(1+R),\\
 R&=\int_0^\infty \frac{2u\sin u}{\pi D A}e^{-z-tu^2}\,du,\quad
 D=u^2+(ru^2+r^2)\,\frac{2(1-\cos u)}{u^2}.
 \end{aligned}
$$

For $i+j\le2$ we have

$$
 |t^i\partial_t^i\partial_y^j R|\le
 20(z+2)^2 e^{-z}/\sqrt t .
$$

Indeed $D\ge u^2$, $0\le D_y/D\le2p/r\le4/y$ and $0\le D_{yy}/D\le2p'/r+2(p/r)^2\le13/y^2$, since $p\le2y$ and $p'\le 2+2y|a'|\le2.01$. For the integrand set $h=tu^2$. The first derivatives of the log of its positive variable factor $e^{-z-h}/(D A)$, in units $t$ for time and one for $y$, have magnitudes at most $z+h+1$. Its second log derivatives in the same units are bounded by $z+h+1$ using $2yt=2z/y$ and $2t=2z/y^2$. Using $|\sin u|\le u$, the differentiated integrand is bounded in magnitude by $(2/\pi)e^{-z-h} 10(z+h+1)^2$. The normalized Gaussian moments of $h,h^2$ are $1/2,3/4$, proving the bound and justifying differentiation.

This upper bound is less than $10^{-4}$ both absolutely and after division by $\lambda t\ge z e^{-y}$. Indeed the divided bound is at most $24 y\sqrt z\, e^{y-z}$, maximized at $z=1.9y,\ y=20$. For the absolute bound the expression $20y(z+2)^2 e^{-z}/\sqrt z$ has the same maximizing point. The same derivatives of $\log(1+R)$ are therefore at most $.001\lambda t$ in magnitude, by the product and chain rules.

Along the level set write $q=dt/dy=-\mathcal L_y/\mathcal L_t$. Since $|a'|/(\lambda t)\le1/3.8$ we obtain $.63<q/t<1.01$. The sign of $d^2t/dr^2$ equals the sign of

$$
 \mathcal L_{yy}+2q\mathcal L_{yt}+q^2\mathcal L_{tt}-(p'/p)\mathcal L_y,
$$

since the denominator is $-p^2\mathcal L_t>0$. Dividing this numerator by $\lambda t$ gives a lower bound

$$
 -1.001+2(.63)(.899)-.001(1.01)^2-.051(1.001)>0 .
$$

This completes the theorem.



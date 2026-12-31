# Explicit long-time cutoff and pole certificate

We prove positivity at every time $t\ge4$, and also when $4\le y\le20$ and $y^2t\ge y+20$, in the coordinates $r=F(y)$ of [the fixed manuscript](https://github.com/DelicateNorman/resetting-quantile-curvature/blob/fd4d6b6c8a69bf05a60193b502c6aa73dc953f40/proof.md). This section uses [tail.py](tail.py) and [large.py](large.py) with 90-bit real balls. It makes the cutoff of [the analytic long-time argument](long.md) explicit.

## 1. Smooth kernel bounds

Use the functions $R,D,S,W$ and divided differences from sections 4–6 of the fixed manuscript. To specify the implementation, let $v=u^2$, $z=-y^2$, $p=F'(y)$, $\lambda=r-y^2$, and

$$
 S(v)=\frac{\sin\sqrt v}{\sqrt v},\quad
 W(v)=\frac{2(1-\cos\sqrt v)}v,\quad
 D=v+(rv+r^2)W(v).
$$

The continued values at $v=0$ are used. The regularized kernel has the two equivalent expressions

$$
 R=\frac{2}{\pi}\left(\frac{p S(v)}D-\frac1{v+y^2}\right)
  =\frac{2}{\pi}\frac{p S_1-r W_1-r\lambda W_2}{1+r W(v)+r\lambda W_1}.
$$

Here subscript $j$ denotes the divided difference at $v$ and $j$ copies of $z$. The second expression removes the joint singularity. The check proves

$$
 |R|<.13,\quad |R_y|<.13,\quad |R_{yy}|<.4
 \qquad (0\le y\le4,\ u\ge0).
$$

All derivatives used in this script are ordinary derivatives with respect to $y$. Tuples are values and first two derivatives, propagated by product and quotient rules. Differentiating a divided difference $S_j$ gives $-2yj S_{j+1}$ and differentiating again gives $-2j S_{j+1}+4y^2j(j+1)S_{j+2}$, with the same rule for $W$. These follow by differentiating the repeated nodes. For boxes wholly above 2 in either variable use the first expression, with $W(u^2)=(\sin(u/2)/(u/2))^2$. For $u\ge16$ write $b=1/u\in[0,1/16]$, use $S\in b[-1,1]$, $W\in b^2[0,4]$ and factor $u^2$ from the denominators.

In the small-variable branch use the power series through degree 24 for $S,W$. The descending Horner update for the coefficients at $v,z,z,z,z$ gives the value and differences through order four. For example $v^n$ has difference $\sum_{i=0}^{n-j}\binom{i+j-1}{j-1}v^{n-j-i}z^i$ at order $j>0$. Here $|v|,|z|\le5$, so each tail is bounded by $\sum_{n\ge25} n^4 5^n/(2n+1)!<10^{-13}$, by comparison with a geometric series of ratio $1/10$.

When $y<2.6$ throughout, evaluate $F$ and its first three derivatives using $F=y+y^2/2+\sum_{n\ge1} B_{2n}y^{2n+1}/(2n)!$ through $n=36$. By the Bernoulli bound in section 10 of the fixed note, each omitted tail is bounded by $4\sum_{n\ge37}(2n+1)^3 (2.61)^{2n+1}/6^{2n}<10^{-13}$ with successive ratio below $1/4$. The code adds the stated error radii. Otherwise use $\lambda=y^2/(e^y-1)$ and its logarithmic derivatives directly. An indeterminate interval cannot pass a positive comparison.

## 2. Scaled curvature test

For $k=1/\sqrt t$, $x=y/k$, $g=e^{-x^2}/\sqrt\pi$, $e=\operatorname{erfc}(-x)$, put

$$
 q=p e^{\lambda t}Q_r(t)=k(g+xe)+\int_0^\infty e^{-t(y^2+u^2)}u^2 R(y,u)\,du .
$$

This is equation (7) of the fixed manuscript. For $0\le x\le6$ and $k\le1/2$, define $A=q/k,\ B=q_y,\ C=k q_{yy},\ D=t q_t/k,\ E=t^2 q_{tt}/k,\ J=t q_{ty}$. With $c=k^2 g\pi/4$, $h=x^2+3/2$, the following formulas are interval inclusions. Every occurrence of $R,S,T$ on the right denotes an independent symmetric interval of radius $.13,.13,.4$, respectively, for $R,R_y,R_{yy}$.

$$
 \begin{aligned}
 A&=g+xe+cR,& B&=e+c(kS-2xR),\\
 C&=2g+c(k^2T-4kx S+(4x^2-2)R),&
 D&=-g/2-chR,\\
 E&=gh/2+c(h^2+3/2)R,&
 J&=xg+c(-khS+2x(h+1)R).
 \end{aligned}
$$

Indeed differentiate first and substitute $u=kw$. The measure $k^2w^2e^{-x^2-w^2}dw$ has mass $c$, with normalized moments of $w^2,w^4$ equal to $3/2,15/4$. For $J$ the coefficient of $R$ in the integral is $2x(x^2+w^2-1)$, which can change sign. Its magnitude is bounded by $2x(x^2+w^2+1)$, giving the factor $h+1$.

Write $L=\log Q_r(t)$ as a function of $y,t$. Then

$$
 \begin{aligned}
 N=-L_t&=\lambda-k^2D/A>0,\\
 M=L_y/t&=-\lambda'+k B/A-k^2p'/p,\\
 U=L_{yy}/t&=-\lambda''+C/A-(B/A)^2-k^2(p''/p-(p'/p)^2),\\
 V=L_{yt}&=-\lambda'+k(J/A-DB/A^2),\\
 W=t^2 L_{tt}&=E/A-(D/A)^2.
 \end{aligned}
$$

All primes here mean $y$ derivatives. The strict inequality $N>0$ follows from the positive hitting density. From implicit differentiation, the sign test after multiplication by $N/t$ is

$$
 N(U-(p'/p)M)+2MV+(k^2/N)M^2W>0 .
$$

The test can drop the final term whenever $W>0$. Otherwise the code requires a positive interval lower bound for $N$. The comparison includes the right derivatives at $y=0$ via the smooth continuation.

For $x\ge6$ let $\delta=1/x$ and $k=y\delta$. Replace $k$ by $y$ **in the definitions of $A,C,D,E$ only**, so $A=q/y$, $C=yq_{yy}$, $D=t q_t/y$, $E=t^2q_{tt}/y$. Compared to the preceding scaled formulas these quantities change by factors $1/x,x,1/x,1/x$ respectively. Therefore in $M,V$ the coefficient of the term linear in $k$ becomes $k^2/y=y\delta^2$, and the middle part of $U$ becomes $\delta^2(C/A-(B/A)^2)$. All other factors retain their displayed forms.

For these rescaled values,

$$
 |A-2|,\ |B-2|,\ |C|,\ |D|,\ |E|,\ |J| <10^{-10}.
$$

For example substitute the preceding bounds, using $k\le1$, $2-e=\operatorname{erfc}(x)\le g/x$, and $\pi/4<1$. Each error is bounded by $20x^4 g$ for $x\ge6$, decreasing and below $10^{-10}$ there. Also $k^2/y\le4/36$ and $\lambda/y=y/(e^y-1)\ge4/(e^4-1)>.07$. Thus $k^2/N\le20$. The symmetric error interval for $W$ contains zero, so multiplying it by 20 covers all smaller nonnegative multipliers. The code subdivides $[0,4]\times[0,.167]$ in $(y,\delta)$, which covers this entire region. All uses of $k=0$ in interval calculations bound limits, with the actual sign required only for $t<\infty$.

## 3. Pole region

For $y\ge20$ and $t\ge4$ we already have $yt>1.9$. For $4\le y\le20$ and $t\ge4$ we have $z=y^2 t\ge y+20$. We prove that the latter inequality suffices throughout this parameter band.

Use the pole notation of [section 4 of the short-time proof](short.md). In particular $w=e^{-y}$, $A=2y/p$, $a=\log A$, and $L=a-\lambda t+\log(1+R)$, where $R$ now denotes the relative cut term. The same derivative bound

$$
 |t^i\partial_t^i\partial_y^j R|\le20(z+2)^2e^{-z}/\sqrt t,\qquad i+j\le2
$$

continues to hold. Indeed $A\ge1$, $|a'|<.15$ and $|a''|<.15$ by the formulas there, since $(1+y/2)w$, $(1+y)w$ and $yw$ decrease. Also $p\le2y$, $|p'|\le2+2y|a'|$. Thus $D_y/D\le4/y\le1$ and $|D_{yy}/D|\le 2|p'|/r+2(p/r)^2\le 12/y^2+.6/y\le.9$. With $h=tu^2$ and $z\ge24$, the same first and second log derivative bounds by $z+h+1$ follow using $2yt\le z/2$ and $2t\le z/8$. The Gaussian integration is unchanged.

Both the absolute bound and that bound divided by $\lambda t$ are less than $10^{-4}$. For the latter use $24y\sqrt z e^{y-z}$, maximal for fixed $y$ at $z=y+20$ and then at $y=20$. For the former use $20y(z+2)^2e^{-z}/\sqrt z$ with $y\le20$, $z\ge24$. Thus the same scaled derivatives of $\log(1+R)$ are bounded by $.001\lambda t$.

The predicate named pole uses $e=1/t\le y^2/(y+20)\le10$ and encloses $M=L_y/(\lambda t)$, $N=-L_t/\lambda$, $U=L_{yy}/(\lambda t)$, $V=L_{yt}/\lambda$, all with independent errors of radius $.001$. Its variables $d_1,d_2$ are $a'/w,a''/w$, and the other ratios follow from the elementary formulas in the short-time proof. Since the remaining term $tL_{tt}/\lambda$ has magnitude at most $.001$, the last sign check is

$$
 U-(p'/p)M+2VM/N+[-.001,.001](M/N)^2>0.
$$

This proves the claimed pole region together with the interval comparisons.


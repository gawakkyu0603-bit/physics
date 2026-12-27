# Counterexamples for every number of stellar points from five onwards

[PC-91141, issue 10113](https://github.com/OpenRSI-Foundation/physics-commons/issues/10113)

**The proposed bound is false.** For every integer $n\ge5$ there are two centered images with exactly $n$ positive sites each, on one line. After common scaling by $h\downarrow0$ they satisfy
$$
 P_\mu=P_\nu\quad\text{on all baselines},\qquad d\asymp_n h,\qquad
 E\asymp_n h^{2n+2}.
$$
In particular $n=5$ alone disproves the assertion. We do not determine the answer for $n=4$ or the best replacement power.

Zhang and Cui's [proposal, §§9–13](https://github.com/DelicateNorman/stellar-triples/blob/8133885c2d6afa6d1bca75c1ee9d5db45bd7fda9/proof.md) uses convolution with a reflected factor and produces positive lists with delayed odd moments by interpolation. For their sharp positive examples the two moment orders add to twice the number of sites. Our construction makes one factor signed. It cancels **different coefficients** in the two orientations so both products lose a site while retaining both moment orders.

**Scope and priority.** [Qingyun Qian, #10640](https://github.com/OpenRSI-Foundation/physics-commons/issues/10640) already disproved the original universal bound for n = 5 and 6 by signed convolution with different cancellations in the two orientations. The [proof, Sections 3–5](https://github.com/QingyunQian/OpenProblemHunter/blob/66267454e81cfe153f32b7a8f299cca3f6cec2ae/problems/PC-91141-stellar-three-photon-resolution/proof.md) also reports numerical examples for n = 7 through 10 in Section 5.2. The contribution here is a uniform analytic construction and positivity proof covering every integer n >= 5.

## 1. Interpolating weights

For an integer $m\ge2$ and nonintegral real $t$ take the sites $x_j=j-(m+t)/2$ for $0\le j\le m$, with weights
$$
 b_0=1,\qquad \frac{b_{j+1}}{b_j}
 =\frac{(m-j)(m+t-j)}{(j+1)(j+1-t)}.                               \tag{1}
$$
These are proportional to $1/(x_j\prod_{\ell\ne j}(x_j^2-x_\ell^2))$, since the denominator equals
$\tfrac12(-1)^{m-j}j!(m-j)!\prod_{\ell=0}^m(j+\ell-m-t)$.
The squares are distinct and nonzero. Interpolate $X^k$ on the nodes $x_j^2$ and compare the coefficients of degree $m$ to get
$$
 \sum_j b_j x_j^{2k+1}=0\quad(0\le k<m),\qquad
 \sum_j b_j x_j^{2m+1}\ne0 .                                        \tag{2}
$$
For the lists below the total mass is positive. Write $F_{m,t}$ for the real measure with these weights normalized to mass one. It is centered. When $0<|t|<1$ the list is strictly positive and reflection sends $F_{m,t}$ to $F_{m,-t}$, by reversal of the interpolation weights.

## 2. Losing one site in each product

Choose $a+b=n$ with $a\ge2$ and $b=a+1$ or $a+2$. Vary $u$ on the interval
$$
 u_0=\frac{a(a+5)}2\le u<U=a(a+2),\qquad
 x=1+\frac{a(a+1)}{u-a},\qquad y=\frac{b^2-u}{b+u}.
$$
We have $2<x<3$ and $0<y<1$. Indeed $x$ decreases from $1+2(a+1)/(a+3)$ to 2, and $b(b-1)/2<u_0<U<b^2$.

The raw list $A$ in (1) for $(a,x)$ starts with
$$
 A_0=1,\qquad A_1=-u,\qquad A_2=ur,\qquad
 r=\frac{a(a-1)(u+1)}{2(U-u)}\ge u+1 .
$$
Here $2(U-u_0)=a(a-1)$. All remaining coefficients are positive since the ratios after $A_2$ are positive. Thus the sum is positive. For $t=\pm y$ write $B_j(t)$ for the raw list in (1) for $(b,t)$. It is positive and
$$
 B_1(-y)=u,\qquad B_1(y)=\frac{b(b+y)}{1-y}>u,\qquad
 q=\frac{B_2(y)}{B_1(y)}=\frac{(b-1)(b-1+y)}{2(2-y)}<\frac{b(b-1)}2<u .
$$
For either sign, all ratios $B_j(t)/B_{j-1}(t)$ with $2\le j\le b$ are at most $q$, by (1).

Let $c_j(t)$ be the product coefficients of $A$ and $B(t)$, with both lists extended by zero. We have $c_0=1$, $c_1(-y)=0$, $c_1(y)>0$ and
$$
 c_2(-y)=B_2(-y)-u^2+ur>0.
$$
For $3\le j\le b+1$, the only negative term can be $-uB_{j-1}(t)$ and
$$
 c_j(t)\ge u(r-q)B_{j-2}(t)>0 .
$$
All coefficients at indices $b+2,\ldots,n$ are positive as well, since an occupied product there uses $A_i$ with $i\ge2$.

We now choose $u$ to force the remaining coefficient to vanish. It is
$$
 c_2(y)=u\{r-B_1(y)(1-q/u)\}.                                      \tag{3}
$$
As $u\uparrow U$, $r\to\infty$ and $y$ stays bounded away from one, so this is positive near $U$. At $u_0$ we have $r=u_0+1$. Since $u=b(b-y)/(1+y)$,
$$
 \frac q u=\frac{(b-1)(b-1+y)}{b(b-y)}\frac{1+y}{2(2-y)}
 <\frac{1+y}{2(2-y)},\qquad
 B_1(y)(1-q/u)>\frac{3b(b+y)}{2(2-y)} .
$$
At $u_0$ the value of $y$ increases with $b$, so
$$
 y\ge\frac{a^2-a+2}{a^2+7a+2}\ge\frac15
$$
by $4(a-1)(a-2)\ge0$. Hence at that endpoint
$$
 \frac{3b(b+y)}{2(2-y)}
 \ge \frac{(a+1)(5a+6)}6
 =u_0+1+\frac{a(a-2)}3\ge u_0+1.
$$
The strict inequality preceding this estimate proves $c_2(y)<0$ at $u_0$, including $a=2$. Continuity gives the required $u\in(u_0,U)$.

Fix such a value and form
$$
 \mu=F_{a,x}*F_{b,y},\qquad \nu=F_{a,x}*F_{b,-y}.
$$
These are centered probability measures. Of the $n+1$ potential sites, $\mu$ loses only index 2, and $\nu$ only index 1.

## 3. Scaling and observations

Map the line coordinate $z$ to $(hz,0)$ with $0<h\le1/n$. The indices $0,\ldots,n$ have shifts $(n+x+y)/2$ and $(n+x-y)/2$ subtracted before scaling. These shifts are in $[0,n]$, so the images lie in the unit disk. Between the two grids the shifts differ by $y$ modulo one. Reflecting $\nu$ instead gives difference $x$ modulo one, since the reflected shift is $n-(n+x-y)/2$. Both are nonintegral. Thus in either comparison every transport edge has length at least
$h\min(\operatorname{dist}(x,\mathbb Z),\operatorname{dist}(y,\mathbb Z))>0$.
The fixed unscaled diameter bound gives $d\asymp_n h$.

For either real factor $F$ write $\widehat F(z)=\int e^{izr}\,dF(r)$. Convolution multiplies transforms and reflection conjugates them. Consequently the pair signals of the scaled images coincide everywhere. For baselines with first coordinates $s,t$ put
$$
 Z_F=\widehat F(hs)\widehat F(ht)\widehat F(-h(s+t)).
$$
With $A'=F_{a,x}, B'=F_{b,y}$ the real triple difference is
$$
 \Re(Z_{A'} Z_{B'})-\Re(Z_{A'}\overline{Z_{B'}})
       =-2\Im Z_{A'}\,\Im Z_{B'} .
$$
For a factor of degree $m$, put $k=2m+1$. By (2) its transform has real part starting at one with quadratic errors, and imaginary part starting at degree $k$. Taylor expansion gives
$$
 \Im Z_F=
 \frac{(-1)^m h^k}{k!}\left(\int r^k\,dF(r)\right)
 \left(s^k+t^k-(s+t)^k\right)+O(h^{k+2}).
$$
This is uniform on $|s|,|t|,|s+t|\le1$, since the lists are fixed and finite. The leading coefficient is nonzero for two equal baselines $(1/2,0)$. The product therefore yields $E\asymp_n h^{2a+1+2b+1}=h^{2n+2}$. This gives $d^{2n}/E\to\infty$ at each fixed $n\ge5$.

## Appendix. An explicit five-site parameter

The following self-contained calculation specializes the proof above to the first admissible pair of degrees. The independent review in audit.md also shows uniqueness of the general parameter. For a different cancellation at seven sites, see [the initial example](https://github.com/gawakkyu0603-bit/physics/blob/e900869ae5cebe54931af94cc2351223e8cbf37f/OpenRSI-Physics/physics-commons-pc91141/solution.md).


The answer to [issue 10113](https://github.com/OpenRSI-Foundation/physics-commons/issues/10113) is **no**, already for $n=5$. We obtain $P_\mu=P_\nu$ everywhere, $d\asymp h$ and $E\asymp h^{12}$ as $h\downarrow0$. This contradicts the proposed power 10.

We use the factor reflection and odd-moment interpolation in [Zhang and Cui, §§9–13](https://github.com/DelicateNorman/stellar-triples/blob/8133885c2d6afa6d1bca75c1ee9d5db45bd7fda9/proof.md). To get past their positive-factor examples, we choose a signed factor so the two products each lose a site. The key is to cancel **different** coefficients in the two orientations.

### The factors

For $m=2,3$ use sites $x_j=j-(m+t)/2$ for $0\le j\le m$ with nonintegral $t$. Form weights by
$$
 b_0=1,\qquad \frac{b_{j+1}}{b_j}
 =\frac{(m-j)(m+t-j)}{(j+1)(j+1-t)}.
$$
They are proportional to $1/(x_j\prod_{\ell\ne j}(x_j^2-x_\ell^2))$, since the denominator is
$\tfrac12(-1)^{m-j}j!(m-j)!\prod_{\ell=0}^m(j+\ell-m-t)$.
Interpolating $X^k$ at the distinct sites $x_j^2$ and comparing leading coefficients of degree $m$ shows that
$$
 \sum_j b_j x_j^{2k+1}=0\quad(0\le k<m),\qquad
 \sum_j b_j x_j^{2m+1}\ne0 .
$$
Normalize to mass one and denote the measure by $F_{m,t}$ when the sum is positive. It is centered. Reflection sends it to $F_{m,-t}$ for the positive lists below, by reversal of these weights.

Let $u$ be the root in $(7.15,7.16)$ of $f(u)=u^3+2u^2-53u-90$. The endpoint signs are opposite and the derivative is positive there. Put
$$
 x=1+\frac6{u-2},\qquad y=\frac{9-u}{u+3},\qquad v=\frac{u(u+1)}{8-u}.
$$
Then $2.15<x<2.17$, $.17<y<.20$ and $v>u^2$, the last inequality following from $u^2-7u+1>0$. Set
$$
 A=F_{2,x},\qquad B=F_{3,y},\qquad
 \mu=A*B,\qquad \nu=A*B^- .
$$
The recurrence gives $A$ the raw list $(1,-u,v)$, of positive sum. The two lists for $t=\pm y$ at $m=3$ are strictly positive.

### The missing sites

With $b_j$ the latter raw coefficients and zero off $0,\ldots,3$, the corresponding product has coefficients
$$
 c_j(t)=b_j-u b_{j-1}+v b_{j-2},\qquad 0\le j\le5.
$$
Since $b_1=3(3+t)/(1-t)$, our choice of $y$ gives $c_1(-y)=0$ and $c_1(y)>0$. We also have $c_2(-y)=b_2-u^2+v>0$. For the opposite orientation,
$$
 \begin{aligned}
 (1-y)(2-y)c_2(y)
 &=3(3+y)(2+y)-3u(3+y)(2-y)+v(1-y)(2-y)\\
 &=\frac{24(u-3) f(u)}{(u+3)^2(8-u)}=0 .
 \end{aligned}
$$
Both endpoint coefficients are positive. For $j=3,4$ the ratio $b_{j-1}/b_{j-2}$ is at most $b_2/b_1=(2+t)/(2-t)<2$, so $c_j(t)\ge(v-2u)b_{j-2}>0$. Thus $\mu,\nu$ are centered probabilities each with exactly five sites.

### The observations

Embed the line by $r\mapsto(hr,0)$, $0<h\le1/5$, and consider the resulting images. Before scaling the sites are integers in $[0,5]$ with shifts $(5+x+y)/2$ and $(5+x-y)/2$ subtracted, respectively. These shifts lie in $[0,5]$, so the images are in the unit disk. Their grids differ by $y$ modulo one. After reflecting the second image the difference of shifts becomes $x$ modulo one. Consequently every transport edge in either comparison has length at least $.15 h$, and $d\asymp h$.

For either real factor $F$ put $V_F(z)=\int e^{izr}\,dF(r)$. Since reflection conjugates the transform, the two convolutions have identical pair data for every baseline. For baselines with first coordinates $a,b$ define
$$
 Z_F=V_F(ha)V_F(hb)V_F(-h(a+b)).
$$
The real triple difference is $\Re(Z_AZ_B)-\Re(Z_A\overline{Z_B})=-2\Im Z_A\Im Z_B$. For $F=F_{m,t}$ put $k=2m+1$. The moment identities and Taylor expansion give
$$
 \Im Z_F=\frac{(-1)^m h^k}{k!}\left(\int r^k\,dF(r)\right)
       \big(a^k+b^k-(a+b)^k\big)+O(h^{k+2}).
$$
This is uniform on $|a|,|b|,|a+b|\le1$ since the fixed lists are finite. The coefficient is nonzero at two equal baselines $(1/2,0)$. Thus $E\asymp h^{5+7}=h^{12}$, so $d^{10}/E\to\infty$.

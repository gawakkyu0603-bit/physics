# Finite certificate for the intermediate times

We use the CDF expansion of [the short-time proof](short.md), adapted from [proposal #15653](https://github.com/OpenRSI-Foundation/physics-commons/issues/15653). The two scripts [middle.py](middle.py) and [sweep.py](sweep.py) implement the following certificate in real balls. All conditions for accepting a box are strict inequalities on enclosures of entire intervals.

## 1. Coordinates and coverage

Subdivide $[2^{-7},4]$ into dyadic octaves with 16 equal subintervals per octave and discard subintervals lying below $.01$. The midpoint of a retained subinterval is $t_0=(i+1/2)2^j/16$, where $16\le i\le31$ and $-7\le j\le1$. Write

$$
 t=t_0(1+x),\quad rt_0=c+b,\quad |x|\le1/32,\quad |b|\le1/2 .
$$

Every point of that time subinterval is covered since its relative half-width is at most $1/33$. For $c$ take successive half-integers starting at $1/2$ until $rt_0$ is covered up to the integer

$$
 L=\max\left(\lceil 4.3/t_0\rceil,44,\lceil17t_0\rceil\right).
$$

The floating-point ceiling is used only to choose the mesh. The code checks coverage with slack using the weaker inequalities $100Lt_0\ge429$, $L\ge44$ and $10L\ge169t_0$. All values in these comparisons are small integers or exactly representable dyadic rationals.

Beyond these boxes, $rt_0>L$ implies $rt^2>4.29(31/32)^2>4$, $r>16.9>F(4)$ and $rt>44(31/32)$. Write $r=F(y)$ as in the short-time proof. If $y\ge20$, then $yt>2\sqrt{1-e^{-y}}>1.9$ and section 4 of that proof applies. For $4\le y\le20$, $y^2t=rt(1-e^{-y})>40\ge y+20$ and the [large-time certificate](large.md) applies. Thus the finite boxes cover all remaining points with $.01\le t\le4$.

## 2. What is expanded

Put $J=e^b H(t_0(1+x),(c+b)/t_0)$. With $z=m^2/(4t_0)$ define

$$
 g(u)=\sqrt{z/\pi}\,u^{-3/2}e^{-z/u-cu},\qquad
 C_j(x,b)=\int_0^{1+x}g(u)e^{b(1-u)}
              \frac{(1+x-u)^j}{j!}\,du .
$$

For term $m$ the contribution to $J$ is

$$
 (-1)^{m-1}\sum_{j=m-1}^{m}(c+b)^j C_j(x,b).
$$

By the chain rule, the five derivatives of $H$ in the new coordinates, multiplied by $e^b$, are

$$
 A=J_b-J,\quad D=J_x,\quad B=J_{bb}-2J_b+J,\quad
 G=J_{xb}-J_x,\quad K=J_{xx}.
$$

Since $D>0$, positive implicit curvature is equivalent to

$$
 -B D^2+2 A G D-K A^2>0.
$$

The changes in rate and time are affine with positive slopes. For fixed $b$ the sign above is that of the second rate derivative of the original quantile.

## 3. Taylor coefficients without quadrature

The code retains powers $0\le i,l\le n$ of $x^i b^l$. First calculate $U_j=\int_0^1 g(u)u^j\,du$. With $v=\sqrt z$, $h=\sqrt c$,

$$
 a=e^{-2vh}\operatorname{erfc}(v-h),\quad
 d=e^{2vh}\operatorname{erfc}(v+h),\quad
 U_0=(a+d)/2,\quad U_1=v(a-d)/(2h).
$$

For the first identity at variable upper limit $w$ replace $v\pm h$ inside the complementary error functions by $v/\sqrt w\pm h\sqrt w$, differentiate in $w$ and use the limit at zero. The second follows by $-\partial_c$. Integration of $(u^{j+1}g(u))'$ for $j\ge1$ gives

$$
 cU_{j+1}=zU_{j-1}+(j-1/2)U_j-g(1).
$$

The moment $M_j=\int_0^1(1-u)^j g(u)\,du$ is $j!$ times coefficient $j$ of the product of the series with coefficients $(-1)^l U_l/l!$ and $1/l!$. Therefore $[b^l] C_j(0,b)=M_{j+l}/(j!\,l!)$.

For $i\le j$, $[x^i]C_j=C_{j-i}(0,b)/i!$. For $i>j$ let $d=i-j-1$. Then

$$
 [x^i] C_j=\frac{d!}{i!}\,[x^d]\big(g(1+x)e^{-bx}\big)
$$

because $\partial_x^{j+1}C_j=g(1+x)e^{-bx}$. For $G_i=[x^i]g(1+x)$ start at $G_0=g(1)$ with negative indices zero. The logarithmic derivative multiplied by $(1+x)^2$ gives

$$
 (i+1)G_{i+1}=(z-c-3/2-2i)G_i-(2c+i+1/2)G_{i-1}-cG_{i-2}.
$$

Thus all retained coefficients are obtained by finite operations, using the error functions only at center parameters. The script uses 460 bits of working precision to limit loss of significance. Every computed object remains a ball.

## 4. A priori analytic tails through second derivatives

Use the complex polydisc $|x|\le R=1/4$, $|b|\le B_0=4$. Substitute $u=(1+x)v$ in the integral, $0\le v\le1$, with the principal branch of $(1+x)^{-1/2}$. This gives its analytic continuation, by the locally integrable exponential bound below. Since $\Re(1/(1+x))\ge1/(1+R)$, the exponential has modulus at most

$$
 \exp\left(B_0-\frac{z}{(1+R)v}-(c+B_0)(1-R)v\right)
$$

using $|1-(1+x)v|\le1-(1-R)v$. Keep $1/20$ of the inverse-$v$ term in the integral. Bounding its integral with weight $\sqrt{z/\pi}v^{-3/2}$ by extending the upper limit to infinity gives $\sqrt{20(1+R)}$. For the rest put

$$
 a=\frac{19}{80t_0(1+R)},\quad d=(c+B_0)(1-R),\quad
 W=(c+B_0)(1+R),\quad
 D_m=\begin{cases}am^2+d&am^2>d,\\2m\sqrt{ad}&am^2\le d.\end{cases}
$$

Here $D_m$ is the minimum of $am^2/v+dv$ on $0<v\le1$. If the branch comparison cannot certify $am^2>d$, the code uses $2m\sqrt{ad}$, always a valid lower bound. Term $m$ is bounded on the full polydisc by

$$
 U_m^*=\sqrt{20(1+R)/(1-R)}\ e^{B_0-D_m}
 \left(\frac{W^{m-1}}{(m-1)!}+\frac{W^m}{m!}\right).
$$

As a function of real $m$, $D_m$ has slope at least $2\sqrt{ad}$. Hence after reaching an index $m$ with $2We^{-2\sqrt{ad}}<m$ the sum starting there is bounded by $2U_m^*$. The target in the program only selects how many terms to include. Every omitted term is charged using this bound.

Write $s=(1/32)/R$, $u=(1/2)/B_0$ and $V=\sum_{i<m} U_i^*$. For $0\le j\le2$, normalized derivative weights for a geometric Taylor series sum to at most $2/(1-s)^3$, and the part beyond index $n$ is at most

$$
 T_n(s)=(n+2)(n+3)s^{n-1}/(1-s)^3.
$$

Indeed bound the falling factorial at $n+1+l$ by $(n+2)(n+3)(l+1)(l+2)/2$ and sum. By Cauchy's coefficient bound and a union bound on discarded degrees, the error in $\partial_x^i\partial_b^j J$ is at most $R^{-i} B_0^{-j}\Delta$ for $0\le i,j\le2$, where

$$
 \Delta=\frac{8U_m^*}{(1-s)^3(1-u)^3}
 +V\left(\frac{2T_n(s)}{(1-u)^3}+\frac{2T_n(u)}{(1-s)^3}\right).
$$

The five derivative balls therefore receive additional radii $\Delta$ times $1+1/B_0$, $1/R$, $(1+1/B_0)^2$, $(1+1/B_0)/R$ and $1/R^2$ respectively. No sign assumption on any omitted coefficient is used.

## 5. Strict comparison

For each interval of $b$, evaluate the retained coefficient polynomials in that interval to get five polynomials in $x$ with ball coefficients. Add each error ball to the corresponding constant coefficient. This is legitimate pointwise even when the unknown errors vary with $x$. Form the determinant polynomial before interval evaluation in $x$ to reduce cancellation. A box passes only when its lower bound is strictly positive. When subdivision is used, both halves must pass. If the test fails, the program may increase the degree and retry the full box, otherwise it reports failure. Only the final successful run is used for certification.


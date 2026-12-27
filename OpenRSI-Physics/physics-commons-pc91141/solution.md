# Seven stars disprove the three-photon stability bound at identical pair data

[PC-91141, issue 10113](https://github.com/OpenRSI-Foundation/physics-commons/issues/10113)

**The answer is no.** We give two centered seven-point images on a line. After a common contraction by $h$, their pair signals agree everywhere, their distance up to inversion is comparable to $h$, and their real triple discrepancy is comparable to $h^{16}$. This contradicts the proposed power $14$ for $n=7$.

We use the convolution flip and the odd-moment interpolation idea of Zhang and Cui's [proposal, §§9–13](https://github.com/DelicateNorman/stellar-triples/blob/8133885c2d6afa6d1bca75c1ee9d5db45bd7fda9/proof.md). In their positive examples, the two moment orders add up to twice the number of sites. Our construction uses a signed factor to cancel one site in **both** images while keeping both orders. We verify the signals directly.

## 1. A family of centered factors

For degree $m$ and real parameter $t$ put $x_j=j-(m+t)/2$ for $0\le j\le m$. Assume the $x_j$ are nonzero with distinct squares. Define a list starting at $b_0=1$ by
$$
 \frac{b_{j+1}}{b_j}
 =\frac{(m-j)(m+t-j)}{(j+1)(j+1-t)}.                              \tag{1}
$$
The parameters below are nonintegral. These weights are proportional to
$$
 \frac{1}{x_j\prod_{\ell\ne j}(x_j^2-x_\ell^2)}.
$$
Indeed the denominator equals $\tfrac12(-1)^{m-j}j!(m-j)!\prod_{\ell=0}^m(j+\ell-m-t)$, giving (1). Interpolating $X^k$ on the nodes $x_j^2$ and comparing the coefficients of $X^m$ shows
$$
 \sum_j b_j x_j^{2k+1}=0\quad(0\le k<m),\qquad
 \sum_j b_j x_j^{2m+1}\ne0.                                       \tag{2}
$$
For the lists used here the total mass is positive. Normalize each to mass one and call the resulting real measure $F_{m,t}$. Reflection through zero sends it to $F_{m,-t}$ whenever both unnormalized lists have positive endpoints, by the same interpolation weights. In particular (2) centers each measure.

## 2. Two simultaneous cancellations

Let
$$
 u=\frac{3+\sqrt{649}}4,\qquad v=30+5u,\qquad
 x=1+\frac6{u-2},\qquad y=\sqrt{\frac{4u-26}{4+u}} .
$$
We have $7<u<57/8$, $2.1<x<2.2$ and $0.4<y<0.5$. The required nodes for $(m,t)=(2,x),(5,\pm y)$ meet the hypotheses of (1), since $m+t$ is nonintegral. Set
$$
 A=F_{2,x},\qquad B=F_{5,y},\qquad
 \mu=A*B,\qquad \nu=A*B^-.
$$
For $A$ the raw list is $(1,-u,v)$. In fact $2(x+2)/(x-1)=u$ and
$(x+2)(x+1)/((x-1)(x-2))=v$ by $2u^2-3u-80=0$. Its sum is positive. Both lists of degree five are strictly positive by (1).

For $t=\pm y$, write $b_j$ for the raw degree-five coefficients and extend by zero outside $0,\ldots,5$. The product coefficients before normalization are
$$
 c_j=b_j-u b_{j-1}+v b_{j-2}\qquad(0\le j\le7).
$$
The design condition is $c_2=0$ at both signs. Indeed
$$
 \begin{aligned}
 (1-t)(2-t)c_2
 &=10(5+t)(4+t)-5u(5+t)(2-t)+v(1-t)(2-t)\\
 &=(260-40u)+(90+15u-3v)t+(40+10u)t^2\\
 &=0 .
 \end{aligned}                                                     \tag{3}
$$
The linear term vanishes by the choice of $v$, and the remaining terms vanish by the choice of $y^2$.

Every other coefficient is positive. We have $c_0=1$ and $b_1=5(5+t)/(1-t)>15>u$. For $2\le j\le5$ the ratios $b_j/b_{j-1}$ decrease in $j$ by (1) and are bounded by $b_2/b_1=2(4+t)/(2-t)<6$. Hence for $3\le j\le6$,
$$
 c_j\ge v b_{j-2}-u b_{j-1}>(v-6u)b_{j-2}>0.
$$
Finally $c_7=v b_5>0$. Consequently both convolutions are probability measures with exactly seven positive sites, and both are centered by (2).

## 3. Transport and signals

For $0<h\le1/7$ send the line coordinate $r$ to $(hr,0)$ to get the images $\mu_h,\nu_h$. Their supports lie in the closed unit disk. Before scaling the occupied sites of $\mu,\nu$ are the indices $0,\ldots,7$ except 2, shifted by subtracting $(7+x+y)/2$ and $(7+x-y)/2$, respectively. Each shift is between zero and seven. The shifts differ by $y$. For $\mu$ and $\nu^-$ the corresponding shifts differ by $x$, since reflection replaces a shift $a$ by $7-a$ and an index $j$ by $7-j$. Thus every possible transport edge in either comparison has length at least $h/10$ after scaling. The diameter bound also gives $d\le14h$.

Write $\widehat F(z)=\int e^{izr}\,dF(r)$ for either factor, with real $z$. Convolution multiplies transforms, and reflection takes the complex conjugate. Hence $P_{\mu_h}=P_{\nu_h}$ for every baseline. For an admissible pair of baselines with first coordinates $a,b$ put
$$
 Z_F=\widehat F(ha)\widehat F(hb)\widehat F(-h(a+b)).
$$
Then
$$
 T_{\mu_h}-T_{\nu_h}
   =\Re(Z_A Z_B)-\Re(Z_A\overline{Z_B})
   =-2\Im Z_A\,\Im Z_B .                                          \tag{4}
$$
For $F=F_{m,t}$ with $k=2m+1$, Taylor expansion and (2) give, uniformly for $|a|,|b|,|a+b|\le1$,
$$
 \Im Z_F=\frac{(-1)^m}{k!}\left(\int r^k\,dF(r)\right)
 \big(a^k+b^k-(a+b)^k\big)h^k+O(h^{k+2}).
$$
Indeed the real parts start at one with quadratic errors, and the imaginary parts first occur at order $k$. All supports and weights of the factors are fixed. The leading coefficient is nonzero at $a=b=1/2$, realized by two equal baselines along the image line. The orders for $A,B$ are $5,11$. Equation (4) therefore gives $E\asymp h^{16}$.

It follows that $d^{14}/E$ grows at least as a positive constant times $h^{-2}$. No finite $C_7$ is possible. This argument does not determine the optimal replacement power for seven sources.

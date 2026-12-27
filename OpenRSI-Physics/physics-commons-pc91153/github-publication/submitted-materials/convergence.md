# A sequence of finite norm problems for the angular gap

Use the normalization, Fourier convention and window of [the numerical enclosure](proof.md). This gives an optional method for computing $C_*$ to arbitrary accuracy. Its proof does not depend on the data file or any numerical solver.

For an integer $n\ge8$ put $L=\pi n$. Define $C_n$ as the largest $c$ for which some real $|f|\le1$ on $(0,L)$ has moments
$$
 \int_0^L (x/L-1) f(x)\,dx=\frac{c}{6n^2},\qquad
 \int_0^L \sin(jx/n) f(x)\,dx=\frac{\pi c j^2}{2n^2}
                    \quad (1\le j<n).
$$
For real coefficients $\lambda=(\lambda_0,\ldots,\lambda_{n-1})$ let
$$
 \begin{aligned}
 p(x)&=\lambda_0(x/L-1)+\sum_{j=1}^{n-1}\lambda_j\sin(jx/n),\\
 m_0(\lambda)&=\frac{\lambda_0}{6n^2}
           +\frac{\pi}{2n^2}\sum_{j=1}^{n-1}j^2\lambda_j .
 \end{aligned}
$$
Here $\|p\|_1$ refers to $(0,L)$. Then
$$
 \frac1{C_n}=\max_{\lambda\ne0}\frac{m_0(\lambda)}{\|p\|_1}.
                                                               \tag{7}
$$
Indeed the moment body is compact and convex by weak-star compactness of the unit ball of $L^\infty$. Its support function is $\|p\|_1$ by testing the sign of $p$. The functions are independent, as seen by taking $x\to0$ and using sine orthogonality. Thus the origin is interior and (7) follows from separation. The last sine moment alone implies $0<C_n\le2 n^3/(n-1)^2\le8n$.

We claim the explicit bounds
$$
 \boxed{
 \frac{(1-1/n)^3 C_n}{1+18/n+2/(3n^2)}
 \le C_*\le
 \frac{1+0.4n^{-3/2}}{1/C_n-1/(3n^2)} .}                        \tag{8}
$$
The denominator on the right is positive by $C_n\le8n$. The ratio of the bounds tends to one, with relative width $O(1/n)$, again by $C_n\le8n$.

## Feasible functions

Extend a maximizing $f$ by oddness and periodicity. Its periodic odd second primitive $U$ has $U'(0)=C_n/(6n^2)$ and sine coefficients $-C_n/n$ below frequency one. The remaining coefficients at $j/n$ for $j\ge n$ have magnitude at most $2n^2/j^2$ by integrating by parts twice. Hence $\|U\|_\infty\le C_n+2n^2/(n-1)\le12n$. Also $\|U'\|_\infty^2\le4\|U\|_\infty$ by optimizing the estimate $|U'(x)|\le2\|U\|_\infty/t+t/2$ over $t>0$.

The construction in §2 of the enclosure applies with $V=U$ and $E=0$. The second derivative of $H$ is bounded by
$$
 1+\frac{\|U'\|_\infty^2/3+\|U\|_\infty/6}{n^2}
       +\frac{C_n}{12n^3}
 \le 1+\frac{18}{n}+\frac2{3n^2}.
$$
Rescaling on the guaranteed band of radius $1-1/n$ proves the lower estimate.

## Dual tests

Choose a maximizer in (7) with $\|p\|_1=1$. The odd periodic extension has coefficients $b_j=\lambda_j-2\lambda_0/(\pi j)$, with $\lambda_j=0$ for $j\ge n$. In particular
$$
  |b_j|\le\frac{2}{\pi n},\qquad |\lambda_0|\le1
$$
where the second bound uses $j=n$. Follow §§3–4 of the enclosure with jump coefficient $\lambda_0$. The high-frequency correction is now multiplied by $\lambda_0$, so the positive-axis norm is at most $1+0.4n^{-3/2}$. The stated factor $0.4$ is valid for $n\ge8$ by the explicit estimate there. The term from $\delta'_0$ still vanishes. In (5) the initial $1/2$ becomes $\lambda_0/2$. Subtracting (7)'s numerator gives
$$
 m-m_0=\frac{\pi}{12 n^2}\sum_{j=1}^{n-1} b_j
           +\lambda_0\left(\frac1{6n^2}-\frac1{12n^3}\right),
 \qquad |m-m_0|\le\frac1{3n^2}.
$$
Thus (4) proves the upper estimate of (8).

## Effective finite-dimensional approximation

For fixed $n$ restrict (7) to $\sum_j|\lambda_j|=1$. The coefficient estimates above, rescaled by $\|p\|_1$, imply
$$
 \|p\|_1\ge H_n^{-1},\qquad
 H_n=1+\frac2\pi\left(1+\sum_{j=1}^{n-1}\frac1j\right).
$$
An $\ell^1$ change of size $\epsilon$ changes $m_0$ by at most $2\epsilon$ and $\|p\|_1$ by at most $L\epsilon$. Hence the quotient changes by at most $(2H_n+2 L H_n^2)\epsilon$. Rational meshes on the signed simplices give explicit finite nets, for instance rounding magnitudes down to multiples of $1/q$ and assigning the missing mass to one coordinate costs at most $2n/q$. On the integration interval $|p'|\le1$, so the midpoint error for $\int |p|$ on $M$ equal cells is at most $L^2/(4M)$. The node values can be bounded to any accuracy by elementary series and interval arithmetic. These bounds enclose the maximum and therefore $C_n$ arbitrarily closely. Combining with (8) gives arbitrary precision for $K_*/6=(0.042 C_*/A)^{1/3}/6$. The signed-simplex search proves convergence and would be expensive in large dimensions. The concrete certificate uses only one trial pair.

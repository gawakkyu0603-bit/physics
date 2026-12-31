# A stronger upper bound from four heat times

This supplements §4 of [the main proof](proof.md). The combined partial result for [PC-91557](https://github.com/OpenRSI-Foundation/physics-commons/issues/14382) is
$$
 \boxed{1.16638\le C_-\le C_+<1.31584}.
$$
Only the upper bound changes. The two-time argument in the main proof gives a simpler closed form. Here we optimize the test more closely and also use a tangent bound on one of the losses.

Use times $t=1/2,7/10,9/10,17/10$ and, in this order, let
$$
 b_t=(1517,-17443,50170,-20647)_t,\qquad
 w_t=b_t/t^{5/2},\qquad
 f(y)=\sum_t \frac{b_t}{t} e^{t(y-1)}.
$$
Writing $z=e^{(y-1)/5}$, the derivative is $e^{(y-1)/2}$ times
$$
 1517-17443 z+50170 z^2-20647 z^6 .
$$
This polynomial is strictly positive on $[0,1]$ by the rational Bernstein subdivision below. Hence $f$ is increasing and positive for $y\le1$. By the min-max comparison in §4 and the same Gaussian integral,
$$
 \liminf\mu_0(f)\ge S/(2\sqrt\pi),\qquad S=\sum_t w_t t e^{-t}.
$$

For the endpoint use the notation of (6)–(7) in the main proof. The contribution of time $t$ to $2\sqrt\pi\,\nu_0(f)$ is $w_t\mathbb E_t e^{-X}+o(1)$. For positive $b_t$ use the upper bound $1-c_t D_t+o(1)$ on this expectation. For negative $b_t$ use the lower tangent bound
$$
 \mathbb E_t e^{-X}\ge e^{-d_t}(1+d_t-D_t),
 \qquad d_{7/10}=0,\qquad d_{17/10}=1/5.
$$
Define
$$
 A=\sum_{b_t>0}w_t+\sum_{b_t<0}w_t(1+d_t)e^{-d_t},\qquad
 p_t=\begin{cases}
 -w_t c_t & b_t>0,\\
 -w_t e^{-d_t} & b_t<0 .
 \end{cases}
$$
Here $c_t=(1-e^{-t})/t$. Before taking limits the endpoint expression is bounded above by $A+\sum_t p_t D_t+o(1)$. The same edge weights $0\le W_l\le1$ occur in every $D_t$. Summing the positive parts of their coefficients, using the compact convergence and tail estimates following (7), then putting $u=x^2$, gives
$$
 \limsup 2\sqrt\pi\,\nu_0(f)
 \le A+\int_0^\infty [P(u)]_+\,du,\qquad
 P(u)=\sum_t p_t e^{-u/t}.
$$
Consequently (4) gives $C_+\le(A+\int_0^\infty [P]_+)/(2S)$ since $S>0$.

## Finite certificate

Run `python -I -B four.py` using the standard library. The derivative check converts the displayed degree-six polynomial to Bernstein coefficients on $[0,1]$ by the formula in §3 with the factor $4^j$ omitted. Rational midpoint subdivision proves positivity after at most seven levels. Square roots and exponentials use the same bounds as §4, with square-root grid spacing $2^{-96}$.

For the integral set $h_0=1/1024$, $M=24/h_0$. On each interval $[j h_0,(j+1)h_0]$ the linear interpolant to $P$ differs from it by at most
$$
 \frac{h_0^2}{8}\sum_t |p_t|t^{-2} e^{-j h_0/t}.
$$
This is the usual second derivative bound for linear interpolation. The positive part of the interpolant lies below the chord of the positive parts. Thus the integral through 24 is bounded by the trapezoidal sum of the positive parts plus at most
$$
 \frac{h_0^2}{8}\sum_t\frac{|p_t|}{t}(1+h_0/t),
$$
using $h_0\sum_{j\ge0}e^{-j h_0/t}\le h_0+t$. The remaining integral is at most $\sum_t t[p_t]_+ e^{-24/t}$. These bounds do not need any information about the zero set of $P$.

For each summand the code propagates an upper endpoint at each successive node by multiplication by the enclosure of $e^{-h_0/t}$. It uses the lower multiplier when the current upper endpoint is negative, the upper multiplier otherwise, and rounds upward at each step on the grid of spacing $2^{-96}$. The final strict comparison with $131584/100000$ uses rational arithmetic. The decimals in [the output](four_output.txt) are for orientation only.

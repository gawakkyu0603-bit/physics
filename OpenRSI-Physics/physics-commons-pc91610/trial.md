# A strict improvement on the unshifted sine trial

This optional supplement to [the variational theorem](proof.md) gives an explicit upper bound. Neither the numerical search nor the certificate is an input to that theorem.

## Shift the zeros towards the active interior

At one edge, for $d\ge0$ take no vertical moves and use
$$
 P_d(Y)=\frac{1}{\sqrt a}\frac{\sin\sqrt{Y-d}}{\sqrt{Y-d}},
 \qquad f_d(z)=\sqrt a\,zP_d(z^2).
$$
These are admissible entire functions, since the quotient is entire in $Y$ and $\sqrt{z^2-d}=z+O(1/z)$ near infinity on the branch there. All shifted roots in (1) are real. Indeed truncate the product of $1-(Y-d)/(j\pi)^2$ at $j=m$, keeping the multiplier $1/\sqrt a$. At $Y=d+((j-1/2)\pi)^2$ for $1\le j\le m$, the truncated magnitude dominates the full one because each omitted factor is in $(0,1)$. The squared profile there is at least one. Thus for $0<\sigma<1$ the shifted polynomial is positive at these $m$ points, negative at $Y=(\sigma-1)/a$ and at the $m$ product roots, then positive at large positive $Y$. This accounts for all $2m+1$ roots. Pass to the limit by local uniform convergence.

Write $r(Y)=aP_d(Y)^2$. On $Y\ge0$ the integrand of (1) becomes
$$
 \Psi(2\sqrt{1+t^2})=2\left(t\sqrt{1+t^2}-\mathrm{arsinh}t\right)
            \le \tfrac43 t^3,\qquad
 t^2=\frac{(Yr(Y)-1)_+}{1+r(Y)/a}.
$$
Indeed the derivative in $t$ is $4t^2/\sqrt{1+t^2}$. On $-1/a\le Y<0$ the integrand vanishes.

For small $d>0$ there is no interior cost on $0\le Y\le d$ since $Yr(Y)\le\sinh^2\sqrt d$. For $Y=d+s^2$ the support of the cost satisfies
$$
                 |\cos s|\le\sqrt d/s,\qquad t^2\le d/s^2 .
$$
The support avoids $s\le1/2$ for small $d$ since $r\le1$ there. In each lobe $j\pi\le s\le(j+1)\pi$ its length is $O(\sqrt d/(j+1))$ by the linear lower bound on the sine from zero to $\pi/2$. Since $dY=2s\,ds$, the total cost is $O(d^{3/2}\sqrt d\sum_{j\ge0}(j+1)^{-3})=O(d^2)$.

For $Y=-v^2<-1/a$ set
$$
 X=av^2-1,\qquad T=\frac{a}{a+(\sinh\sqrt{v^2+d}/\sqrt{v^2+d})^2}.
$$
The exterior density equals
$$
 D(X,T)=H(X)-H(X(1-T))+2XT,\quad
 H(X)=2(\sqrt{X(1+X)}+\mathrm{arsinh}\sqrt X-X).
$$
This follows from $H(X)=\mathbb E\log(1+X/\sigma)$ by integrating the derivative with $\sigma=\sin^2 u$. The difference of logarithms inside the expectation is increasing in both $X$ and $T$ for nonnegative $X$ and $0\le T<1$. Increasing $d$ decreases $T$ strictly, with derivative bounded away from zero on each fixed compact subinterval of $v>1/\sqrt a$ near $d=0$. Thus the integrated exterior cost decreases by at least a positive constant times $d$. The unshifted trial $f_0=\sin z$ is strictly suboptimal at each edge.

## Certified trial below one tenth

Take $d_-=174/100$ and $d_+=48/100$. An exploratory floating-point calculation in [trial.py](trial.py) suggests a combined cost near $0.09810$. The separate upper sums in [trial_bound.py](trial_bound.py) certify
$$
                    \frac c4\sum_\pm {\cal E}_{a_\pm}(f_{d_\pm},P_{d_\pm}^2)<\frac1{10}.
$$
In this formula the calligraphic energy is the quantity defined in (1). The certificate uses 100-bit Arb balls via python-flint 0.9.0. Run the following in this directory.

~~~text
python -I -B trial_bound.py
~~~

The recorded upper sum in [trial_output.txt](trial_output.txt) is about $0.09875213$. Here are the details of the enclosures.

1. Substitute $u=(x+1)/2$ and integrate the endpoint factors exactly. Then $c=\tfrac12\exp(-2+I)$, where $I$ is given by
$$
 \int_0^1\left[
 \log\frac{\sinh(u/2)}{u/2}-\log\cosh((1+u)/2)-\log\cosh(1/2+u)
 \right]\,du .
$$
Each unsigned function increases, so 4096 bins give upper and lower sums. With the exact endpoint derivatives these yield $c<3355/100000$, $a_-<734/1000$ and $a_+<268/1000$. Increasing $a$ increases both the interior cost and exterior cost pointwise, using $X=(av^2-1)_+$ throughout. This permits substitution of those rational upper bounds.

2. On $[0,d]$ use 1024 equal $Y$ bins. The ratio $r$ decreases, so use the right endpoint for $Y$ and left endpoint for $r$, since $t^2$ is nondecreasing in both. On each of the first $N=16$ lobes of $s$ use 1024 equal $s$ bins, with the exact corresponding $Y$ lengths. On the first lobe $\sin s/s$ decreases. On all others use the endpoint with greater $|\sin s|$ and divide by the lesser $s$. For $j\ge N$ the displayed support bound gives length at most $\sqrt d/j$ in $s$ and $t\le\sqrt d/(\pi j)$. Thus the omitted integral is at most
$$
 \sum_{j=N}^\infty \frac{16d^2}{3\pi^2j^3}
                      \le\frac{8d^2}{3\pi^2(N-1)^2}.
$$

3. On $0\le v\le12$ use intervals of length $1/1024$. In $2vD(X,T)$ evaluate $v,X$ at the right and $T$ at the left endpoint, using monotonicity. For $v\ge12$ the logarithmic difference is bounded by $-\log(1-T)\le9av^2e^{-2v}$ since $\sinh v\ge e^v/3$. The same bound holds for $T$, and $a<1$. Hence $2vD\le54v^5e^{-2v}$, with tail integral at most $54\cdot12^5e^{-24}/(2-5/12)$ by the log tangent bound.

All displayed decimal trial values are diagnostics. The certificate tests the strict rational inequalities with ball comparisons.

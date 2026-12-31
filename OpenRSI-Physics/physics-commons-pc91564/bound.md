# Optional explicit lower bound on the increase in flux

The [main proof](proof.md) settles the strict ordering in [PC-91564](https://github.com/OpenRSI-Foundation/physics-commons/issues/15719). This corollary gives a phase-independent constant for each fixed $(h,b,\varepsilon)$ and is unnecessary for the sign proof. It does not assert uniformity as a physical parameter approaches a degenerate limit.

Keep the notation $z,\rho,a_n,c_n$ of the main proof. Set
$$
 r_*=\left(\frac{1+\rho^2}{2}\right)^{1/3},\qquad
 G_*=\prod_{m\ge1}
    \left(\frac{1-r_*^{2m-1}}{1+r_*^{2m-1}}\right)^2,\qquad
 C_*=\frac{z^2 c_1}{(1+a_1)^2-c_1^2}\,
     \frac{1-\rho^2}{1+\rho^2}\,\frac{G_*}{(1+r_*)^2}.
$$
Then $C_*>0$ and, for $0\le\theta_1<\theta_2\le\pi$,
$$
       Q(\theta_2)-Q(\theta_1)
       \ge 4bh^2 C_*(\cos\theta_1-\cos\theta_2).
$$
For a bound without an infinite product one may replace $G_*$ by
$\exp[-4r_* /(1-r_*^2)^2]$. Indeed the logarithm of each squared ratio at $v=r_*^{2m-1}$ is $-4\operatorname{artanh}(v)\ge-4v/(1-v^2)$. Summing and using $v\le r_*$ proves this replacement.

**Proof.** Hold the phase fixed. Let $\mu$ be a representing measure in (7) for $f_n=c_nP_n$. Under the probability measure $r\,d\mu(r)/f_1$ the expectation of $r^3$ is
$$
 \frac{f_2}{f_1}=\frac{c_2}{c_1}\delta_2\le\rho^2,
$$
since $c_n$ is a Gaussian mixture and $\delta_2\le\rho^2$. Hence the probability of $r\le r_*$ is at least $(1-\rho^2)/(1+\rho^2)$ by Markov's inequality.

For $0<r\le r_*$ write $\Theta_r(\theta)=1+2\sum_{k\ge1}r^{k^2}\cos(k\theta)$. The product of §5, divided by its own value at phase zero, gives $\Theta_r(\theta)/\Theta_r(0)\ge G_*$. Since $\Theta_r(0)\ge1$, its logarithmic derivative gives
$$
 \frac{\sum_{k\ge1} k r^{k^2}\sin(k\theta)}{\sin\theta}
  =\Theta_r(\theta)\sum_{m\ge1}
   \frac{r^{2m-1}}{1+2r^{2m-1}\cos\theta+r^{4m-2}}
  \ge \frac{G_* r}{(1+r_*)^2},\qquad 0<\theta<\pi .
$$
The remaining values of $r$ give nonnegative contributions. Integrate against $\mu$ and use just the first sum in (6). By (4), $R_1\ge z(I+V_1)^{-1}$ in positive matrix order, so $P_1\ge z^2/((1+a_1)^2-c_1^2)$. This proves $W'/2\ge C_*\sin\theta$. The flux formula and integration finish the proof.

In particular the two endpoint extrema are nondegenerate. The phases $0,\pi$ have zero first derivative by reflection and periodicity. The second derivatives exist since the off-diagonal amplitudes decay exponentially. The interior inequality yields $Q''(0)\ge4bh^2 C_*$ and $Q''(\pi)\le-4bh^2 C_*$ by one-sided limits.


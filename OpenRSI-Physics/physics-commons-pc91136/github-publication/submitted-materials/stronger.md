# A stronger bound from the stage coordinates

This supplement uses the construction and notation of [solution.md](solution.md). With an additional lower bound on each new denominator in the construction, one obtains
$$
 \|\nabla u(t)\|_{L^2(\Omega)}
 \le C_\Omega \|f\|_\infty(2+t)^{4/5}\log^{6/5}(2+t).
 \tag{S1}
$$
In particular the upper growth exponent is at most $4/5$ simultaneously for all the sources in the question. No sharpness of this exponent is asserted.

The key is to measure the $q$-step drift in the conjugating coordinates of the current rational stage. Over the whole averaging interval it visits only a bounded number of cells, each of width $1/q$. Within each cell the parabolic drift bounds the number of visits at each distance scale.

## 1. Control of a differentiated grid sum

For this supplement, write $q$ for the **new** denominator in §§5–7 of the construction, $p/q$ for its fraction and $b$ for the following denominator. Thus
$$
 G=Z T_{p/q}\Phi_{v_q}^{\delta/q} Z^{-1},\qquad Z=M H,
 \qquad 0<\delta<1/16.
$$
We distinguish $Z$ from the old conjugating map $\chi$. The fixed old denominator is denoted by $q_0$, with old flow parameter $\eta$. All implicit constants in this section may depend on the old stage. For $K,M$ as in §5 of the main proof, write $w=v_{q_0}+\tau$. Differentiation of $M=\chi K^{-1}$ gives
$$
 (\log M')'(s)=\eta q
 \left[\frac{\chi''}{\chi'}w+w'\right](K^{-1}s).
$$
Hence $|(\log M')'|\le C_{\rm old}q$ for all sufficiently large $q$ in the permitted progression. The estimates $H'\le2$ and $|H(s)-s|\le 2\delta/q$ are uniform. If $s\le z\le s+1/q$ then
$$
 Z'(s)\le 2 M'(H(s))\le 2e^{2C_{\rm old}}M'(z).
$$
Integrate over this cell and add over a full grid. Since $M$ has degree one and $p$ is coprime to $q$, this gives
$$
 D_q:=\sup_s\frac1q\sum_{j=0}^{q-1}Z'(s+jp/q)\le 2e^{2C_{\rm old}}.
 \tag{S2}
$$
At each step $\delta$ is fixed before making $q$ arbitrarily large. Thus we can require in addition that
$$
 \frac{D_q}{\delta}\le\log(2q).
 \tag{S3}
$$
All earlier requirements of the construction hold for sufficiently large denominators in the same progression. This extra choice applies from the second stage onward.

## 2. Drift in a bounded number of cells

Fix a sufficiently large integer $N$ with $q\le N<b$, let $m=\lfloor N/q\rfloor$ and $\ell=mq$. Put $T=Z^{-1}BZ$ in lifts. Then
$$
 T\ \ge\ T_{p/q}\Phi_{v_q}^{\delta/q}\ \ge\ T_{p/q}
$$
by the one-sided comparisons of the main proof. The translation number of $T$ is $\alpha$. I claim
$$
 0\le T^{mq}\theta-\theta-mp\le5/q
 \quad\text{for all }\theta .
 \tag{S4}
$$
To see this, take a point $y$ minimizing the displacement of $T^{(m+1)q}$. Its displacement is at most the translation number of this iterate. The sequence
$$
 d_i=T^i y-y-ip/q
$$
is nondecreasing and $d_0=0$. Hence, for $0\le i\le(m+1)q$,
$$
 d_i\le (m+1)(q\alpha-p)<2(m+1)/b\le4/q .
$$
Choose $0\le j<q$ and an integer $k$ such that $\theta\le y+jp/q+k<\theta+1/q$ by the grid property. Since $T^j y+k\ge\theta$,
$$
 T^{mq}\theta\le T^{mq+j} y+k
 \le y+jp/q+k+mp+4/q<\theta+mp+5/q.
$$
This proves (S4) without a distortion estimate for high iterates of $B$.

Write $\theta_i=T^{iq}\theta-ip$ for $0\le i\le m$, $t_i=q\theta_i$ and $\sigma_i=\operatorname{dist}(t_i,\mathbb Z)$. Then $t_i$ is nondecreasing, $t_m-t_0\le5$, and by comparison with the $q$th iterate of the stage model,
$$
 t_{i+1}-t_i\ge q\big(\Phi_{v_q}^{\delta}(\theta_i)-\theta_i\big)
 \ge 8 e^{-2\pi\delta}\delta\,\sigma_i^2
 \quad(0\le i<m).
 \tag{S5}
$$
The last inequality is the velocity estimate in §7 of the main proof before returning to the physical coordinate.

In a unit cell and on one side of its midpoint, the set $r/2<\sigma_i\le r$ for a dyadic $r\le1/2$ occupies an interval of length at most $r$. Each such visit advances the point by at least $c\delta r^2$ with absolute $c>0$. Thus there are at most $1+C/(\delta r)$ visits there. The interval $[t_0,t_m]$ meets at most seven unit cells, with either convention for endpoints. Summing over dyadic scales down to $1/m$ and bounding the total from $\sigma_i\le1/m$ by one yields
$$
 \sum_{i=0}^{m-1}\sigma_i\le C\delta^{-1}\log(2m).
 \tag{S6}
$$
The case $m=1$ follows directly from $\sigma_0\le1/2$.

## 3. Cancellation of odd observables

For each $0\le i<m$ take a nearest point $\xi_i\in q^{-1}\mathbb Z$ to $\theta_i$. For $0\le j<q$,
$$
 \theta_i+jp/q\le T^j\theta_i\le\theta_{i+1}+jp/q .
$$
The right inequality uses $T^{q-j}z\ge z+(q-j)p/q$ and $T^q\theta_i=\theta_{i+1}+p$. The sum of $\psi(Z(\xi_i+jp/q))$ over this grid is zero for every odd periodic $\psi$, since $Z$ is odd. Using monotonicity of $Z$, the Lipschitz bound on $\psi$ and then (S2) integrated over the interval containing $\xi_i,\theta_i,\theta_{i+1}$, we get
$$
 \left|\frac1q\sum_{j=0}^{q-1}\psi(Z T^j\theta_i)\right|
 \le \|\psi'\|_\infty D_q
 \left(\frac{\sigma_i}{q}+\theta_{i+1}-\theta_i\right).
$$
The terms are precisely the corresponding block of the $B$ orbit from $Z\theta$, up to integer translations. Average over the $m$ blocks and use (S3), (S4) and (S6). Since $mq\ge N/2$, the result is
$$
 \sup_x\left|\frac1\ell\sum_{j=0}^{\ell-1}\psi(B^j x)\right|
 \le C\|\psi'\|_\infty\,\frac{\log(2q)\log(2m)}{mq}
 \le C'\|\psi'\|_\infty\,\frac{\log^2(2N)}{N}.
 \tag{S7}
$$

## 4. Passing to the wave equation

In §4 of the main proof replace (4) by (S7). The variation and derivative estimates there are unchanged. The short part of the squared $H^{1/2}$ seminorm of $\rho$ costs $O(N^{-2})\|g\|_{C^1}^2$ by the derivative bound and cutoff $N^{-6}$. The long part costs $O(N^{-1}\log^3(2N))\|g\|_{C^1}^2$ by variation and (S7). The same trace extension and spectral estimates now yield
$$
 \|\nabla u(t)\|_2\le C\|f\|_\infty
 \left(N^2+tN^{-1/2}\log^{3/2}(2N)\right).
$$
For large times take $N=\lceil(2+t)^{2/5}\log^{3/5}(2+t)\rceil$. This proves (S1), increasing the constant to cover bounded times.

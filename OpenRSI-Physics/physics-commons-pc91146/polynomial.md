# A polynomial sweep with upper coefficient below 0.299

This note applies the slit construction of [the explicit sweep](certified.md) to another pulse for [PC-91146](https://github.com/OpenRSI-Foundation/physics-commons/issues/10140). It strengthens the previous upper bound. The asymptotic argument uses [the analytic sweep proof](upper.md) and remains uniform over the full detuning interval. The [companion interval checker](polynomial.py) verifies sufficient conditions at one set of rational parameters.

## 1. Pulse and bound

Let $P$ and $J$ be the polynomials whose coefficients, **in increasing order** and multiplied by $100000$, are as follows.
$$
 \begin{aligned}
 P:\ &100000,\ 13337,\ -58638,\ -9031,\ -14399,\ -17463,\ 853,\ -6855,\\
 J:\ &100000,\ 291515,\ 3104,\ 99299,\ 24893,\ -85978,\ 33922,\ 750 .
 \end{aligned}
$$
Put
$$
 A(z)=\sqrt{1-z^2}\,P(z^2),\qquad
 h(z)=J(1-z^2),\qquad \beta=2.28917,\qquad R=1.07 .
$$
All decimals specifying constants in this note are exact rationals. Let $L=\log(1/\gamma)$, and for fixed $0<m<\pi(\beta-1.216)/2$ put $\tau=L/(2m)$. Sweep $z$ from $-\tanh L$ to $\tanh L$ starting at time zero, using
$$
 \frac{dt}{dz}=\frac{\tau h(z)}{1-z^2},\qquad
 v(t)=\tfrac12 A(z)e^{i\varphi(t)},\qquad \dot\varphi(t)=\beta z .
$$
The drive vanishes outside this time interval. Its initial phase can be zero. The checker verifies $0<P(u)\le1+u/5$ on $[0,1]$, which gives $0\le A\le1$ there in the physical variable $z$ since $(1-u)(1+u/5)^2\le1$. The clock $h$ is positive there and the duration is $O(\tau L)$.

Use
$$
 \begin{aligned}
 D(z)&=(1-z^2)P(z^2)^2+(\delta+\beta z)^2,\qquad g(z)=\frac{h(z)\sqrt{D(z)}}{1-z^2},\\
 W(z)&=D(z)/z^2=(\beta+\delta/z)^2-(1-z^{-2})P(z^2)^2,\qquad
 H(z)=\frac{h(z)\sqrt{W(z)}}{1-z^{-2}}.
 \end{aligned}
$$
The square root of $D$ is positive on the physical interval. The square root of $W$ is principal on the annulus below. Define $P_\delta(t)=\operatorname{Re}H(Re^{i\pi t})$ for $0\le t\le1$ and $\sigma=\int_0^1 P_\delta(t)\,dt$. This is the circular mean by conjugation. We verify, for all $|\delta|\le1$,

* $h$ has no zeros on $|z|\le R$, $D>0$ on the real diameter and $\operatorname{Re}W>0$ on the closed annulus $1.067\le |z|\le1.073$.
* $1<\sigma<1.216$ and $(\sigma+\delta)/2-\int_0^t P_\delta(u)\,du$ has exactly one zero on $[0,1]$, with strictly negative derivative there.
* The integrated cost satisfies
$$
          I(\delta)=\int_{-1}^1\frac{h(x)P(x^2)^2}{4D(x)}\,dx<1.008 .
$$

These are the hypotheses used in §§1–2 of [the explicit sweep](certified.md). In detail, $D$ winds twice on the circle, so there is exactly one simple zero in the upper half disk. The endpoint logarithms of the primitive of $g$ have the same coefficients as before since $J(0)=1$. Its critical height $\pi(\beta-\sigma)/2$ is strictly below both exterior boundary heights and strictly above $m$. The six-arm argument gives a slit to the outer arc, and the inverse of the primitive exists on a strip wider than $m$. The coupling in (6) of [the analytic sweep proof](upper.md) has the same exponential endpoint decay because $P,h$ are polynomials, $h(\pm1)=1$ and $\beta>1$. The argument of §§4–5 there, through its formula (8), gives the count error $\gamma\tau I(\delta)+o(\gamma L)$ uniformly. Letting $m$ increase to $\pi(\beta-1.216)/2$ after taking the limsup proves
$$
 \boxed{\displaystyle
  \limsup_{\gamma\downarrow0}\frac{\mathcal E(\gamma)}{\gamma\log(1/\gamma)}
       \le \frac{1.008}{\pi(2.28917-1.216)}
       =0.29897999876\ldots<0.299.}
$$

## 2. Finite checks

Run `python -B polynomial.py` with assertions enabled and python-flint 0.9.0. The program uses 100-bit ball arithmetic. Here are the details of the checks.

**Clock and amplitude.** The lists A and B in the code contain the scaled coefficients of $P$ and $J$. Form the polynomial $C(X)=100000J(1-R^2 X)$ of degree $k$ with coefficients $c_j$. At each reduction the program checks $|c_0|>|c_k|$ and replaces $C(X)$ by
$$
                  c_0 C(X)-c_k X^k C(1/X).
$$
This removes the leading coefficient. The final constant is nonzero by the last strict inequality. Working backwards, a boundary zero of $C$ would give one of the reduced polynomial because the coefficients are real. In the absence of boundary zeros the original and reduced polynomials have the same number of interior zeros by Rouché's theorem, using $|C(X)|=|C(1/X)|$ on $|X|=1$. Hence $h$ has no zeros in the closed disk. The physical inequalities for $P,J$ use 128 equal intervals in $u\in[0,1]$, bounding $(P(u)-1)/u$ by its polynomial extension. For the real diameter outside $[-1,1]$ we check
$$
                  (\beta x-1)^2-(x^2-1)P(x^2)^2>0
                    \qquad (1\le x\le R)
$$
on 128 more intervals.

**Annulus.** Cover the upper annulus by 1024 equal angular sectors, starting each with the full radial range. On each box test $\operatorname{Re}W>0$, $|W|>0.025$ and $|H|<2000$ on all 64 equal subintervals of $\delta\in[0,1]$. Failed boxes are subdivided in both coordinates, retesting the four children. Conjugation and the simultaneous change $(z,\delta)\mapsto(-z,-\delta)$ cover the remaining angles and detunings.

We use the same boxes to bound the second detuning derivative of the mean. The identity
$$
                  \partial_\delta^2 H
                  =-\frac{h(z)P(z^2)^2}{z^2 W(z)^{3/2}}
$$
follows by differentiating the principal square root. A leaf returns the maximum upper bound on the absolute value over its detuning subintervals times its angular width in units of $\pi$. At a split, sum the two angular contributions for each radial half and take the larger of the two sums. This bounds the angular integral uniformly for each **fixed radius** in the parent box. Summing the initial sectors gives an upper bound $C_2<80$ for $|\partial_\delta^2\sigma|$.

**Mean.** On the circles of radii $R\rho$ and $R/\rho$ for $\rho=501/500$ the preceding modulus bound applies. As in §3 of [the explicit sweep](certified.md), a circular mean with $N=8192$ points therefore has error at most $4000/(\rho^N-1)$. Use the $M+1$ nodes $i/M$ in detuning, $M=256$. The linear interpolation error between exact node values is at most $C_2/(8M^2)$. The sum of these errors is less than $0.000464$. The program validates the two strict bounds for $\sigma$ at each node with the full error allowance, and stores the resulting lower bound at that node. The lesser of adjacent stored lower bounds then applies on their entire intervening cell. Use evenness for negative detuning.

**Crossing.** The program uses cells $[j/M,(j+1)/M]$ for $-M\le j<M$. The preceding lower bound on $\sigma$ in each such cell is substituted in the crossing test of [the explicit sweep](certified.md), §3. On $[0,1/2]$ of the arc parameter we take cells of length $1/16384$ for $j<-232$ and $1/4096$ otherwise. There is a terminal interval of strict positivity of $P_\delta$ ending at $1/2$. Before it, the piecewise linear majorant formed by accumulating interval upper bounds on $P_\delta$ stays strictly below $(\sigma+\delta)/2$ at every node, hence also between them. The second half follows by reflection and reversing the detuning. These tests prove uniqueness and transversality.

**Cost.** On a $128$ by $64$ partition in $x\in[-1,1]$, $\delta\in[0,1]$, the cost integrand $f$ has $|f_{xx}|<1000$ and $|f_{\delta\delta}|<100$. The routine for evaluating a polynomial and its first two derivatives uses the differentiated Horner recurrence. The remaining formulas follow by the chain rule for $P(x^2)^2$ and $J(1-x^2)$ and two quotient derivatives. The composite midpoint rule with $n=2048$ cells on the length-two interval and linear interpolation in detuning together cost at most $1000/(3n^2)+200/(8M^2)<0.000461$. The bound on $I$ includes this error. Evenness covers the other half of the band.

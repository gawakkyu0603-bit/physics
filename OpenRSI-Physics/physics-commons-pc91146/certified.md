# An explicit sweep with coefficient below 0.323844

This supplement to [the analytic upper bound](upper.md) gives a specific choice of parameters for [PC-91146](https://github.com/OpenRSI-Foundation/physics-commons/issues/10140). We use a finite interval calculation on the coefficients of the sweep. The adiabatic limit and the reduction to the original photon counts remain analytic.

## 1. Parameters and criteria

Use the drive and the definitions $A,h,D,g,F$ from §1 of the analytic upper bound, allowing independent parameters in the amplitude, time change and phase. Take
$$
 a=\frac4{25},\qquad b=\frac{32}{25},\qquad \beta=\frac{173}{100},
 \qquad A(z)=\sqrt{1-z^2}(1+a z^2),\qquad h(z)=1+b(1-z^2).
$$
Thus $dt/dz=\tau h(z)/(1-z^2)$, $v=A(z)e^{i\varphi}/2$, $\dot\varphi=\beta z$ for $|\operatorname{arctanh}z|\le L=\log(1/\gamma)$, with the pulse beginning at time zero. Again $A\le1$ on the physical interval because $a<1/2$. Write
$$
 \begin{aligned}
 D(z)&=(1-z^2)(1+a z^2)^2+(\delta+\beta z)^2,\qquad
 g=\frac{h\sqrt D}{1-z^2},\qquad F(z)=\int_0^z g(w)\,dw,\\
 W(z)&=\frac{D(z)}{z^2}=(\beta+\delta/z)^2-(1-z^{-2})(1+a z^2)^2,\\
 H(z)&=\frac{h(z)\sqrt{W(z)}}{1-z^{-2}},\qquad R=33/25.
 \end{aligned}
$$
Use the positive square root for $D$ on the real diameter, and the principal square root of $W$ on the annulus below. On the upper arc starting at $R$ these continue so that $H=-zg$.

The interval calculation in §3 proves the following inequalities uniformly in $|\delta|\le1$.

* $h$ has no zero in the closed disk of radius $R$, $D>0$ on its real diameter and $\operatorname{Re}W>1/8$ throughout $1.30\le|z|\le1.34$.
* The average $\sigma$ of $H$ on the circle of radius $R$ satisfies $1.017<\sigma<1.0225$. It is real by conjugation.
* With $P_\delta(t)=\operatorname{Re}H(Re^{i\pi t})$, the function
$$
      M_\delta(t)=\frac{\sigma+\delta}{2}
                       -\int_0^t P_\delta(u)\,du,\qquad 0\le t\le1,       \tag{1}
$$
has exactly one zero, and that zero is transverse.
* The integrated cost is bounded by
$$
       I(\delta)=\int_{-1}^1 \frac{h(x)(1+a x^2)^2}{4D(x)}\,dx
                 <0.7198 .                                            \tag{2}
$$

Since $W$ stays in the right half-plane on the circle, the winding number of $D=z^2 W$ there is two. The two interior zeros are therefore a simple conjugate pair by real positivity. The discussion of the action in §2 of the analytic upper bound through (4) applies exactly. In particular $F$ has two sheets in the open upper half disk. At the single branch point $z_0$ there its imaginary part is
$$
 \mu=\tfrac\pi2(\beta-\sigma),\qquad
 0< m_*:=\tfrac\pi2(\beta-1.0225)<\mu<A_\pm:=\tfrac\pi2(\beta\pm\delta).
$$
Here the circle mean of $H$ is precisely the Laurent coefficient used in that argument. On the upper arc traversed from $R$, $\operatorname{Im}F-\mu=\pi M_\delta(t)$ because $dF/dt=-i\pi H$. On the opposite sheet $\operatorname{Im}F$ changes to $2\mu-\operatorname{Im}F$.

## 2. Lifting by a level curve

We show that the real inverse of $F$ extends holomorphically to $|\operatorname{Im}w|<m_*$. This supplies the replacement for the small-perturbation argument in §3 of the analytic upper bound.

Over the open upper half disk take the two-sheeted surface branched at $z_0$. It is topologically a disk, as one sees by conformally mapping the base to a disk with $z_0$ at its center and taking a square root there. The two sheets extend regularly over the boundary, with $F$ logarithmic at the two lifts of each of $1,-1$. The primitive is single valued on the surface since the differential is holomorphic there. Consider the level set $\operatorname{Im}F=\mu$.

1. In the interior only the branch point is critical. In a local coordinate $u$ with $z-z_0=u^2$, the differential has a zero of order two. Thus six smooth half-arcs of this level issue from that point, by taking an analytic cube root of $F-F(z_0)$ locally.
2. There are exactly six boundary ends. There is one transverse crossing on each lift of the outer semicircle by (1). On the real diameter the possible constant imaginary parts are $0,2\mu$ on the physical interval and $A_\pm,2\mu-A_\pm$ on the exterior intervals. None equals $\mu$. At each of the four logarithmic boundary points there is one end, since the adjacent constants strictly straddle $\mu$. In detail on a small semicircle centered at such a point, the imaginary part is a real nonzero residue times the polar angle plus a constant and an error $O(r)$ with angular derivative $O(r)$ at radius $r$. Thus there is exactly one transverse intersection there.
3. All six critical half-arcs must end at these six boundary ends. Indeed, cut out small coordinate neighborhoods of the critical point and the logarithmic boundary points. The regular level set on the remaining compact surface is a compact one-dimensional manifold with boundary. A connection from one critical arm back to another would form a simple closed level curve on the original disk. This is impossible by the maximum principle on its interior and nonconstancy of $F$. Hence the six arms use all six ends.

In particular an arm joins the branch point to an outer-arc crossing. Its image under the sheet interchange is the distinct arm going to the other lift of that crossing. Their interiors cannot intersect by regularity and distinct ends. Therefore projection gives a simple slit from $z_0$ to the outer arc. On the upper half disk cut along this slit take the branch directly continued from $(-1,1)$. Both sides of the slit have imaginary part $\mu$. On the outer arc this branch has imaginary part at least $\mu$ by the unique crossing, since it starts from $A_+$ on the right and $A_-$ on the left. The exterior real intervals have the same constants $A_\pm$.

Starting from a real action value, lift a vertical segment by $dz/dt=i/g(z)$. The boundary comparisons exclude escape anywhere for $0<t<m_*$, including the physical interval where $\operatorname{Im}F=0$. At either pole the real part diverges. The remaining interior is regular. The local inverse argument of §3 of the analytic upper bound therefore gives the full strip by reflection. Endpoint decay and uniformity in the compact detuning interval follow exactly as there. For local parameter continuity, one only needs to continue the inverse along a fixed compact lifted segment where the derivative is nonzero. No continuity in a choice of slits is required.

Sections 4–5 of the analytic upper bound now apply up to the integrated cost formula (8), since they require only this inverse strip, the positive physical gap, the endpoint decay and the stated time change. Specifically for any fixed $0<m<m_*$ take $\tau=L/(2m)$. The coherent unwanted amplitude is $O(e^{-\tau m}+e^{-L})$ uniformly, and the exact count error is $\gamma\tau I(\delta)+o(\gamma L)$. Taking the limsup first and then $m\uparrow m_*$ proves
$$
 \boxed{\displaystyle
  \limsup_{\gamma\downarrow0}\frac{\mathcal E(\gamma)}{\gamma L}
       \le\frac{0.7198}{\pi(1.73-1.0225)}<0.323844.}                 \tag{3}
$$
The decimal input constants in this expression are exact rationals.

## 3. Interval certificate

Run `python -B certify.py` with assertions enabled and python-flint 0.9.0 installed. The [program](certify.py) uses Arb and Acb enclosures at 100 bits. Here are the details needed to audit the finite inequalities.

**Geometry.** The two roots of $h$ lie outside the closed disk since $b(R^2-1)<1$. The physical diameter $[-1,1]$ has strictly positive $D$ directly. On $1\le x\le R$ and its reflection, a lower bound is
$(\beta x-1)^2-(x^2-1)(1+a x^2)^2$, checked positive on 64 intervals. On the specified annulus, $256$ angular intervals in the upper half and $64$ intervals of $\delta\in[0,1]$ suffice for the real-part test. Conjugation and $W_{-\delta}(-z)=W_\delta(z)$ cover the rest.

**Mean.** Put $\rho=203/200$ and $N=1024$. On the two circles $R/\rho,R\rho$ we have $|H|\le100$, directly from $|h|<5$, $|1-z^{-2}|>0.4$ and $|W|<10$. Thus the absolute Laurent coefficients of $H(Rz)$ are bounded by $100\rho^{-|k|}$ by Cauchy's formula. The $N$-point circular mean keeps just the multiples of $N$, so the absolute quadrature error is at most $200/(\rho^N-1)$. The program takes the real part and uses reflection to halve the number of evaluations. Also
$$
 \partial_\delta^2 H=-\frac{h(1+a z^2)^2}{z^2 W^{3/2}},
 \qquad |\partial_\delta^2 H|<120\quad (|z|=R)
$$
using $|h|\le1+b(1+R^2)$, $|1+a z^2|\le1+aR^2$ and $|W|>1/8$. For a uniform grid of $M=384$ intervals on $[0,1]$, the error of linear interpolation of the exact mean is at most $120/(8M^2)$. The program expands the grid values by the sum of the two errors. The mean is even in $\delta$.

**Crossing.** On each of $128$ intervals in $[-1,1]$ for $\delta$, enclose $P_\delta$ on each subinterval of $[0,1/2]$ of length $1/1600$. Take the longest terminal block on which the lower bounds are all positive, verified to be nonempty. Up to the start of this block, the partial integrals at every node are bounded above by sums of the interval suprema times the mesh size. The program checks that each of these upper sums is below $(1.017+\delta)/2$. The same linear majorant between consecutive nodes works also at every interior point. This proves $M_\delta>0$ throughout the initial portion, followed by strict decrease to the midpoint. Now $P_\delta(1-t)=P_{-\delta}(t)$ and $\int_0^1 P_\delta=\sigma$, hence $M_\delta(1-t)=-M_{-\delta}(t)$. This proves the claimed single transverse crossing.

**Cost.** For the integrand $f(x,\delta)$ of (2), direct interval differentiation on a $64$ by $32$ partition of $[-1,1]\times[0,1]$ proves $|f_{xx}|<500$ and $|f_{\delta\delta}|<40$. With $n=2048$ equal cells in $x$ the composite midpoint error is at most $500/(3n^2)$ on the length-two interval. The same grid in $\delta$ as for the mean costs at most $80/(8M^2)$ by interpolation since $|I''|\le80$. Adding both errors at the nodes gives (2). Evenness covers negative detunings.

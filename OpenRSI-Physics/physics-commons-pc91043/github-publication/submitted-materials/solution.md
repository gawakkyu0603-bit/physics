# Compact saturation in the friction-pad problem

## 1. Result and inputs

This is a partial solution to [PC-91043, issue 9335](https://github.com/OpenRSI-Foundation/physics-commons/issues/9335). Use the notation of X. Zhang and Z. Cui, [The edge of a friction pad, fixed version](https://github.com/DelicateNorman/friction-pad-edge/blob/7b9860ca0962acc204b3d27f7a70f296323f3eb9/proof.pdf). We use their §§1–8, including their limit $R^3 E_R\to K>0$, the supporting potential and the common rim atom. All measures in the plane below are rotationally invariant. A radial measure denotes the image by radius, with the same total mass. Write $\rho(dr)=3r\,dr$ and $L=(-\Delta)^{3/2}$ on the plane.

**Theorem.** There is a finite $T$ independent of the family with the following properties.

* Every subsequential limit $\mu$ of the inverted loads of an asymptotically optimal family has a compactly supported companion $w$, with
  $$
  0\le w\le 2K,\quad w(0)=K,\quad w=0\ \text{on } |X|>T,
  \qquad Lw=2\pi(\mu-\rho).
  \tag{1}
  $$
  Here $w-K$ is the locally uniform limit of the signed scaled errors. The fixed dual potential $\phi$ of the note also vanishes on $|X|>T$.
* Conversely, (1) with continuous $w$ of any compact support, $\mu\ge0$ supported on $[1,\infty)$, is sufficient for realization by an asymptotically optimal family. In fact
  $$
  E_R=K R^{-3}+O(R^{-5}).
  \tag{2}
  $$
* The differences $\nu=\mu-\rho$ have finite absolute moments through order two, with
  $$
  \int 1\,d\nu=0,\qquad \int r\,d\nu=-K,\qquad \int r^2\,d\nu=0.
  \tag{3}
  $$
  On $r>T$ each $\nu$ has strictly positive real analytic radial density. Its convergent expansion in $1/r$ determines the entire limiting load.

In particular two distinct limits, if they exist, can be distinguished on **every** open interval of sufficiently small positive radius fractions. The question of uniqueness of (1) is left open.

## 2. The complementary pair

Set $\ell=1/R$, $x=R/s$, $y=R/r$, $\omega_\ell(t)=\sqrt{1+\ell^2 t^2}$, $d\rho_\ell=\omega_\ell^{-5}d\rho$. Let $Q_\ell$ be the image of $R^3(r/R)dP_R(r)$ on $r>0$ under inversion. With $A$ as in the question,
$$
D_\ell(x)=\omega_\ell(x)^{-1}\int [A(x,y)-y]\,d(\rho_\ell-Q_\ell)(y).
$$
We have $\|D_\ell\|_\infty\to K$. Take a subsequence with $Q_\ell\to\mu$ vaguely, as in §8 of the note. The potential $V_\ell=\omega_\ell D_\ell$ has $LV_\ell=2\pi(Q_\ell-\rho_\ell)$ by (5) of the note. It grows at most as $C(1+|X|)$ uniformly. The right side is a locally bounded family of measures in the sense of total variation on compact sets. We can therefore take a further subsequence with $V_\ell\to D$ locally uniformly, with $|D|\le K$, $D(0)=0$, and $LD=2\pi(\mu-\rho)$.

Here are details of this regularity argument, also useful below. For a smooth compact cutoff $\eta$ equal to one near frequency zero, the kernel with multiplier $(1-\eta(\xi))|\xi|^{-3}$ is Lipschitz and rapidly decreasing with its first derivatives at infinity. Indeed near zero in physical space it is $-|X|/(2\pi)$ plus a smooth function by the fundamental solution identity of the note. At infinity one integrates sufficiently many times by parts. Thus a function $V$ is the sum of its smoothing with multiplier $\eta$ and the convolution of this kernel with $LV$. The identity follows by testing the multipliers away from zero and using the factor $1-\eta$, which vanishes near zero. For $V_\ell$ the variations of $LV_\ell$ on unit balls at $Z$ are $O(1+|Z|)$ by testing against a fixed translated nonnegative smooth bump dominating the ball and using the growth bound and the $O(|X|^{-5})$ decay of the image of the bump under $L$. This gives uniform local Lipschitz bounds. Passing to the equation uses the same integrable majorant for testing at infinity. For bounded $D$ the unit ball variations are uniformly bounded and the Lipschitz bound is global. All these bounds can be taken independent of the particular limit.

Fix the dual $\phi,\beta$ from §§3–7 of the note, obtained along one sequence of exact minimizers. Write
$$
w=D+K,\qquad u=-\phi.
$$
We know $u\in L^1$, $\int_{\mathbb R^2}u=-2\pi K/3<0$, $Lu=2\pi\beta$, and $u$ is Lipschitz. On $|X|>1$ we have
$$
u,w\ge0,\qquad uLw=-3u\,dX,\qquad wLu\ge0 .
\tag{4}
$$
The first measure identity follows from $\mu$ being supported on the zero set of $\phi$. For the inequality, the limiting dual signed measure off zero is supported with positive part on $D=K$ and negative part on $D=-K$. To see this for every subsequence, take the approximating tests $h_j$ in §7 of the note. Set $\beta_j=-Lh_j/(2\pi)$. The test identity gives
$$
\int D\,d\beta_j=\int h_j\,d(\rho-\mu)\ge \int h_j\,d\rho\longrightarrow K.
$$
For each fixed test this follows by first using $V_\ell$ and its growth bound, since $\beta_j$ has finite first absolute moment. By $D(0)=0$ and $|\beta_j|((0,\infty))\le1$ the nonnegative deficits $(K\mp D)d\beta_j^\pm$ off zero have total mass tending to zero. Distributional convergence to $\beta$ follows from $h_j\to\phi$ in $L^1$, and on compact sets away from zero the variations are bounded. This proves the support assertion and (4).

## 3. A local estimate for the commutator

Put $\Lambda=(-\Delta)^{1/2}$. If $\chi$ is a smooth cutoff, then with $c=9/(2\pi)$,
$$
\begin{aligned}
[L,\chi]w(X)
={}&-3\nabla\chi(X)\cdot\nabla\Lambda w(X)+w(X)L\chi(X)\\
&+c\int_{\mathbb R^2}
\frac{(\chi(X+Z)-\chi(X)-\nabla\chi(X)\cdot Z)(w(X+Z)-w(X))}
{|Z|^5}\,dZ .
\end{aligned}
\tag{5}
$$
The integral at zero uses symmetric truncation. The numerical constant is from $\Delta |Z|^{-3}=9|Z|^{-5}$. For smooth functions one can derive this by subtracting the constant and linear parts of the cutoff, using $[L,X_j]=-3\partial_j\Lambda$ by the Fourier multiplier. In the last integral one may subtract the odd cubic Taylor term near zero. More usefully, we can bound it without a uniform second derivative of $w$.

In fact we have a uniform $C^{1,\alpha}$ bound for $w$ on $|X|\ge2$ for each $0<\alpha<1$. By radial symmetry and the unit ball bounds in §2,
$$
\mu(B_t(X))\le C t\qquad (|X|\ge 2,\ 0<t\le 1/2).
$$
One can pack at least $c'/t$ disjoint rotates of the small ball into a fixed larger ball. In the kernel representation in §2 the second derivatives of the high frequency kernel are $O(1/|X|)$ near zero and rapidly decreasing at infinity. Splitting the difference of two gradients a distance $h$ apart at radius $2h$ and in successive dyadic annuli up to radius one gives $O(h(1+|\log h|))$. The interior ball is handled by the bounded first derivative and absence of atoms there in planar coordinates.

The same unit ball bound gives $|\nabla\Lambda w|\le C$ almost everywhere on $|X|\ge2$. The regularity argument above and the estimate below work as well on $|X|\ge r_0>0$ by taking the small-ball and averaging radii less than $\min(1/4,r_0/4)$ and allowing constants to depend on $r_0$. We record a localized version. Suppose $W$ is bounded and radial, $\|W\|_\infty\le\delta$, and
$$
L W\ge -C_0\,dX
$$
on an annulus containing the radii $(r-2t,r+2t)$ with $r\ge2$, $0<t<1/4$. Then at almost every such radius,
$$
|(\Lambda W)'(r)|\le C(C_0t+\delta/t^2).
\tag{6}
$$
Indeed for $v=\Lambda W$, the distribution $s v'(s)$ has derivative at most $C_0s$, since $-\Delta v=LW$. It has a locally bounded variation representative. Bound $r v'(r)$ from above by averaging on the left and from below by averaging on the right. Use nonnegative smooth radial bumps $\zeta$ supported on the respective half annuli of width $t$ with $\int\zeta(s)\,ds=1$, obtained by translation and dilation of a fixed bump. The averages are $-(2\pi)^{-1}\int W\Lambda\operatorname{div}(\zeta e_r)\,dX$, of absolute value $O(r\delta/t^2)$. For the last bound use $\|\Lambda g\|_1\le C(t^{-1}\|g\|_1+t\|\nabla^2g\|_1)$ by splitting its symmetric second difference formula at $t$, with $g=\operatorname{div}(\zeta e_r)$. This proves (6), including the claimed uniform estimate by taking $W=w$ and fixed $t$.

Formula (5) now holds for our $w$ away from the origin as a locally bounded function where the cutoff varies. In particular for any smooth compactly supported $\chi\ge0$ supported outside the unit disk,
$$
3\int\chi u\,dX\le\int u[L,\chi]w\,dX .
\tag{7}
$$
Indeed $\int u[L,\chi]w=\int\chi w\,d(Lu)-\int\chi u\,d(Lw)$ by smoothing $w$ with a radial mollifier first. The first derivatives of $\Lambda w$ in (5) converge locally in $L^1$ under this smoothing, and one can subtract the odd cubic on a small ball and apply dominated convergence to the remainder by the local $C^{1,\alpha}$ bound. Where $\chi$ vanishes on a neighborhood one just has the off-diagonal kernel. Inequality (7) then follows from (4). We also use (7) for cutoffs equal to one at infinity. Multiply by a cutoff tending to one on expanding disks. The additional commutator is uniformly bounded and tends to zero pointwise by (5) and the estimates just proved, so $u\in L^1$ suffices.

## 4. Decay faster than every power

Let $\chi$ rise smoothly from zero to one between radii $R$ and $2R$, with $R$ large and derivatives of order $j$ bounded by $C_j R^{-j}$. In this section and §5 the letter $R$ denotes a cutoff radius in the inverted plane. The commutator is $O(1/R)$ throughout the transition. Indeed the first term in (5) is of this size by (6), the second is $O(R^{-3})$ and the integral is $O(R^{-2})$ by the odd subtraction at scale one and boundedness of $w$ outside. Where $\chi=1$ one has $[L,\chi]w\le0$ by the off-diagonal formula, since $w\ge0$. The same $O(1/R)$ upper bound holds for $R/2<|X|<R$ by (5).

For the remaining inner disk the signed central mass matters. Uniformly for $|Y|\ge R$,
$$
\int_{|X|\le R/2} u(X)|X-Y|^{-5}\,dX\le -c_1 |Y|^{-5}
$$
for a fixed $c_1>0$ and all sufficiently large $R$. Divide by $|Y|^{-5}$ and use integrability, the negative integral of $u$, boundedness of the ratio and its uniform convergence to one on fixed compact sets. By Fubini in (7) we get
$$
\int_{|X|>2R}(u+w |X|^{-5})\,dX
\le \frac C R \int_{|X|>R/2}u\,dX .
\tag{8}
$$
Iteration gives a bound $O_N(R^{-N})$ on the left for every fixed $N$, uniformly in the limiting pair for our fixed dual.

## 5. Finite propagation of the zero set

We give the shrinking cutoff argument in detail, since fast decay alone would not imply exact saturation. Fix a sufficiently large $R$. Write
$$
r_n=R+1-2^{-n},\quad d_n=2^{-n-1},\qquad
T_n=\int_{|X|>r_n}(u+w|X|^{-5})\,dX .
$$
We prove by induction
$$
T_n\le R^{-100}2^{-100n}.
\tag{9}
$$
The case $n=0$ follows from (8). Suppose this holds through $n$, put $d=d_n$ and let $\chi$ rise smoothly from zero to one between $r_n+d/3$ and $r_n+2d/3$, with derivative bounds $C_jd^{-j}$.

First, for $|Y|\ge r_n+d/3$,
$$
\int_{|X|\le r_n}u(X)|X-Y|^{-5}dX\le -c_2 |Y|^{-5}
\tag{10}
$$
with $c_2>0$ uniform. Keep the estimate of §4 on $|X|\le R/2$. For $R/2<|X|\le R$ the absolute integral of $u$ is $O_N(R^{-N})$ by (8), and the distance is at least $1/2$ for $n\ge1$ and $1/6$ for $n=0$. Each earlier shell $r_j<|X|\le r_{j+1}$ with $j<n$ is at distance at least $d_j/6$ from $Y$. Thus for $|Y|\le 2R$ the added term is bounded by $O_N(R^{-N})+C\sum_{j<n} d_j^{-5}T_j=o(R^{-5})$ uniformly in $n$. For $|Y|>2R$ one simply uses the tail mass times $C|Y|^{-5}$.

Second, for $|X|>r_n$ we claim
$$
[L,\chi]w(X)\le \epsilon_R,\qquad \epsilon_R\longrightarrow0
\tag{11}
$$
uniformly in $n$, almost everywhere. Where $\chi=1$ the sign already suffices. Where $r_n<|X|<r_n+d/4$ only radii beyond $r_n+d/3$ contribute and the bound is $C(R^{-3}+d^{-5}R^5 T_n)$ by splitting at $2R$. On the remaining transition collar use a smooth radial cutoff $\zeta$ equal to one for $r_n+d/5\le |X|\le r_n+3d/4$, supported in $r_n+d/8<|X|<r_n+7d/8$, with $0\le\zeta\le1$ and the same type of derivative bounds. Put $W=\zeta w$. The contribution of $w-W$ has the same upper bound as just given. Indeed it is separated by at least a fixed multiple of $d$, and in the kernel formula only $\chi(Y)>\chi(X)$ can give a positive contribution.

Here are bounds for $W$. The global Lipschitz estimate, nonnegativity and integration over small balls imply
$$
\|W\|_\infty\le \delta=C (R^5T_n)^{1/3}.
$$
To see this, if the value at a point of the support of $\zeta$ exceeds a fixed multiple of $d$, its integral in a ball of radius $d/16$ is at least a fixed multiple of $d^3$, excluded by (9). Otherwise integrate on a ball of radius proportional to the value there, within $|X|>r_n$. Also, on a neighborhood of thickness $d/40$ of the transition $r_n+d/4\le |X|\le r_n+2d/3$ we have $LW\ge-C\,dX$. Indeed $Lw\ge-3\,dX$ and $L(w-W)$ there is the off-diagonal integral against a nonnegative function. The radii outside $[R/2,2R]$ contribute $O(R^{-3})$. The segment $[R/2,R]$ contributes $O_N(R^{-N})$ using (8) and its fixed separation. Earlier shells contribute at most $C R^5\sum_{j<n}d_j^{-5}T_j$, and the rest at most $C R^5 d^{-5} T_n$. This proves the stated bound.

If $\delta=0$ the term for $W$ vanishes. Otherwise apply (6) with $t=\delta^{1/3}$, which is less than $d/100$ by (9), to get $|\nabla\Lambda W|\le C\delta^{1/3}$ on the transition. Moreover
$$
\|W\|_{C^{1,1/4}}\le C d^{-2}\delta^{1/6}.
$$
Indeed $\|W\|_{C^{1,1/2}}\le C d^{-2}$ by §3 and the cutoff. A first difference at distance $(\delta d^2)^{2/3}$ bounds $\|\nabla W\|_\infty$ by $C\delta^{1/3}d^{-4/3}$, then interpolate the pointwise and $1/2$-Hölder bounds on gradient differences by their geometric mean. In (5) we can now bound the contribution of $W$ by
$$
C\left(d^{-1}\delta^{1/3}+d^{-3}\delta+d^{-5}\delta^{1/6}\right).
$$
For $L\chi$ one uses the symmetric integral for $\Lambda(-\Delta\chi)$ split at $d$. In the last integral in (5) subtract the odd cubic for $|Z|\le1$, leaving terms bounded by $C d^{-3}\|W\|_{C^{1,1/4}} |Z|^{3+1/4}$ in the numerator. For $|Z|>1$ use boundedness directly. Since $\delta^{1/6}\le C R^{-95/18}2^{-100n/18}$, even the last term tends uniformly to zero. This proves (11).

Using (10) in the inner part of (7) and (11) in the rest gives $T_{n+1}\le C\epsilon_R T_n$. Taking $R$ large once for all gives (9). Consequently $u=w=0$ outside radius $T=R+1$, by continuity and nonnegativity.

## 6. Moments, recovery and the rate of the optimal error

For $r=|X|>T$ the radial density of $\nu=\mu-\rho$ is
$$
\frac{d\nu}{dr}(r)=\frac{9r}{2\pi}\int_{\mathbb R^2}
\frac{w(Y)}{|X-Y|^5}\,dY .
\tag{12}
$$
This is positive since $w(0)=K$. It is $O(r^{-4})$. Similarly $\beta=-L\phi/(2\pi)$ has finite absolute second moment. The Fourier identity $2\pi\widehat\nu(\xi)=|\xi|^3\widehat w(\xi)$ gives the zeroth and second moments of (3) by evaluation and differentiation at zero. Convolution with the fundamental solution gives
$$
\int A(x,y)\,d\nu(y)=-w(x).
\tag{13}
$$
For example, smooth $w$ by a compact radial mollifier and apply (5) of the fixed note. The resulting mollifications of $\nu$ converge against continuous functions of at most linear growth by the finite first moment. At $x=0$ this gives the remaining moment in (3). In particular $w$ is determined by $\mu$.

Conversely take any pair satisfying (1) with continuous compactly supported $w$ and nonnegative $\mu$ supported on $[1,\infty)$. The preceding moment argument applies without change. Set
$$
Q_\ell=\omega_\ell^{-5}\mu.
$$
It has moment $\int y\,dQ_\ell=\ell^{-3}-K+o(1)$ by dominated convergence against $y\,d\nu$. It is therefore allowed for small $\ell$, placing the unused probability at the center as in §2 of the note. We have
$$
D_\ell(x)=\omega_\ell(x)^{-1}
\left[w(x)-K+\int(A(x,y)-y)(1-\omega_\ell(y)^{-5})\,d\nu(y)\right].
$$
Since $0\le A(x,y)-y\le x$ and $0\le 1-\omega_\ell(y)^{-5}\le 5\ell^2y^2/2$, the finite absolute second moment gives
$$
|D_\ell(x)|\le\frac{K+C\ell^2 x}{\sqrt{1+\ell^2x^2}}
\le\sqrt{K^2+C^2\ell^2}.
$$
This proves recovery, since $Q_\ell\to\mu$ vaguely and $R^3 E_R\to K$. For the matching lower bound, the compact $\phi$ has the ordinary distance representation against $\beta$ by the same smoothing as (13). Since $\beta$ has mass zero it also has this representation with kernel $A(x,y)-y$ in the integration variable $x$. Hence for any admissible law,
$$
K-O(\ell^2)\le\int\phi\,d\rho_\ell
\le\int\phi\,d(\rho_\ell-Q_\ell)
=\int\omega_\ell D_\ell\,d\beta
\le(1+O(\ell^2))\|D_\ell\|_\infty.
$$
This uses the variation bound off zero, $D_\ell(0)=0$, and the finite absolute second moment of $\beta$. Together these estimates prove (2).

Finally, the expansion of (12) for $r>T$ is
$$
\frac{9}{2\pi r^4}\sum_{n=0}^\infty
\left(\frac{(5/2)_n}{n!}\right)^2 r^{-2n}
\int_{\mathbb R^2}|Y|^{2n}w(Y)\,dY.
$$
Expand the two conjugate factors as in §10 of the note. Convergence is locally uniform and the series determines all the radial moments displayed. Polynomials in $|Y|^2$ separate radii on $[0,T]$, so equality of the analytic tails on any open subinterval determines $w$ and then $\mu$. Under inversion the observable in the issue is $\int y\psi(1/y)\,d\mu(y)$. Thus a difference of limits anywhere can be detected by tests supported in an arbitrarily small open interval inside $(0,1/T)$.


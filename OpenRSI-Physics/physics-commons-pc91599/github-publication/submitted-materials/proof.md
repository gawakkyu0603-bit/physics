# Energy threshold and temporal sign changes in a floating sheet

This note is an extension of [PC-91599](https://github.com/OpenRSI-Foundation/physics-commons/issues/15800). The original force question has a prior solution in [issue 15973](https://github.com/OpenRSI-Foundation/physics-commons/issues/15973). In particular, the occurrence of the value $3/2$ is already a consequence of that solution and the proposers' existence theorem. Here we ask how much initial energy the exceptional relaxation requires, and how many different central-mode histories can yield the same force coefficient.

## 1. Results

Use exactly the model and data class of the question. In particular $K=[1/2,2]$, $0<\mu\le1/10$, and $g$ is smooth, strictly positive throughout the closed band, with $\int_K g^2=1$. Set
$$
 d(k)=(k-k^{-1})^2,\quad E_0(g)=\int_K d(k)g(k)^2\,dk,\quad
 n(g)=\#\{t>0:u(1,t)=0\}.
$$
The count is for the fixed viscosity under consideration. These are simple temporal zeros and hence sign changes. Call a release exceptional if the limit of $t(P-2)/\mu$ equals $3/2$, and ordinary if it equals $1/2$. Define
$$
 e_*(\mu)=\inf_{g\ \mathrm{exceptional}} E_0(g),
 \qquad N(\mu)=\sup_g n(g).
$$

**Theorem.** As $\mu\downarrow0$,
$$
 e_*(\mu)=\Theta(\mu),\qquad N(\mu)=\Theta(\mu^{-1}).             \tag{1}
$$
In fact, at each allowed $\mu$ the maximum $N(\mu)$ is finite and attained. For each $0\le j<N(\mu)$ there is an exceptional release with exactly $j$ sign changes. For each $0\le j\le N(\mu)$ there is an ordinary release with exactly $j$ sign changes. Both classes have at least their indicated number of distinct counts as connected components, in the sense that different counts in a class lie in different components. For any fixed $j$, both types can be realized with $E_0=O_j(\mu)$ for all sufficiently small $\mu$. Every exceptional release and every release with at least one sign change has $E_0>\mu/100$.

The limits defining the force coefficient are taken separately at each fixed pair $(\mu,g)$. The optimizing data in (1) may change with $\mu$.

**Inputs.** Write ZC for [Zhang and Cui's pinned partial theorem](https://github.com/DelicateNorman/wrinkle-force-relaxation/blob/f67f0819b206e51445d470ae75cdf0c5847b9f56/proof.md), and G for [the fixed proof of issue 15973](https://github.com/gitchw/physics-commons-contributions/blob/9734317646d0e34c93fc9709a45b88095133bf95/pc91599/proof.md). By ZC §§1–5 and G §§2–5, the two classes exhaust all releases. With $p=P-2$,
$$
 y=e^{\mu t}u(1,t)/g(1),\qquad y''=(p+\mu^2)y,\qquad
 y(0)=1,\qquad y'(0)=\mu,                                     \tag{2}
$$
and exceptionality is equivalent to decay of $y,y'$ to zero exponentially. We use the pressure cancellation underlying G's product estimate. For our energy threshold we keep the initial-energy dependence and allow a finite terminal zero. For the construction we adapt the two-mode test of ZC §6 to a shrinking frequency gap and a time interval of order $1/\mu$ at positive damping.

## 2. Dissipation and an upper bound on sign changes

Use $U=u/g$, $V=U_t$, $\langle\cdot\rangle$ for expectation under $g^2dk$, and
$$
 a=k^{-3},\quad b=k^{-1},\quad D=\langle aV^2\rangle,\quad
 E=D+\langle d U^2\rangle .
$$
Thus $aV_t+2\mu bV=(p-d)U$, $\langle U^2\rangle=1$, $\langle UV\rangle=0$ and
$$
 E'=-4\mu\langle bV^2\rangle\le-\mu D,\qquad E(0)=E_0\le9/4.
$$
We have the pointwise inequality
$$
                         p\ge E/128-67D.                        \tag{3}
$$
Indeed in the pressure numerator use $k^2-1$ in the damping term by orthogonality, and bound its absolute integrand by
$$
 \tfrac12 k^3dU^2+(2\mu^2/k)V^2 .
$$
The numerator is therefore at least $\langle dU^2\rangle/16-8.32D$. The denominator lies between $1/8$ and $8$. Applying the appropriate endpoints separately yields (3).

On an interval $[l,r]$ between successive zeros of $y$, or from zero time to the first zero, multiply (2) by $y$ and integrate. The boundary term $[yy']_l^r$ is nonpositive. With $B=\sqrt{\mu^2+E(r)}$,
$$
 67\max_{[l,r]} y^2 \int_l^r D
 \ge \int_l^r [y'^2+B^2 y^2/128]
 \ge \frac B{\sqrt{128}}\max_{[l,r]} y^2 .
$$
For the last inequality integrate $2B|yy'|/\sqrt{128}$ from a maximum of $|y|$ to the right endpoint. Let $\kappa=1/(67\sqrt{128})$. Dissipation gives $E(l)-E(r)\ge \kappa\mu B$, whence
$$
 \sqrt{\mu^2+E(l)}-B
 \ge \frac{\kappa\mu}{\sqrt{1+\kappa\mu/B}+1}
 \ge \kappa\mu/3 .
$$
Telescoping proves
$$
 n(g)\le\frac{3(\sqrt{\mu^2+E_0}-\mu)}{\kappa\mu}.              \tag{4}
$$
The argument works on every finite initial list of zeros. Simplicity follows from uniqueness in (2). In particular $N(\mu)$ is a finite integer maximum.

## 3. A necessary energy for decay or reversal

Take $T$ equal to the first positive zero of $y$ if there is one, or $T=\infty$ for an exceptional release without zeros. All time integrals here run from zero to $T$. Put $H=d+\mu^2$, $z=y'/\mu$ and
$$
 W=ayV-y'U+\mu b yU,\qquad
 J=\mu k yU+(a-1)z(V+\mu k^2U).
$$
Differentiation cancels the pressure and gives
$$
                         W'=-H yU-\mu k^2 W+\mu J .
$$
Integrate $WW'$ and use
$$
 \int W yU=(a+1)\int y^2 U V+\tfrac12+\mu b\int y^2 U^2 .
$$
After division by $\mu H(a+1)$ in the integrated derivative and averaging, the $UV$ term drops out. This yields
$$
 0=\int\left\langle
     \frac{b y^2 U^2+(k^2 W^2-JW)/H}{a+1}
    \right\rangle dt
    +\left\langle\frac{1-\mu^2(b-1)^2/H+W(T)^2/H}{2\mu(a+1)}
      \right\rangle .
$$
When $T=\infty$ perform the integrations on finite intervals and average before passing to the limit. Exponential decay in (2), bounded $\langle V^2\rangle$ and $\langle U^2\rangle=1$ kill both terminal terms in this case. The displayed boundary contribution is always nonnegative since $|b-1|\le1$.

Complete the square in $W$ and use
$$
 J^2/H\le k^2 y^2U^2+\frac{(a-1)^2}{d}z^2(V+\mu k^2U)^2.
$$
The quotient is interpreted by continuity. Now
$$
 \frac{b-1/4}{a+1}\ge \frac1{6},\qquad
 \frac{(a-1)^2}{4k^2d(a+1)}
 =a\frac{(k^2+k+1)^2}{4(k+1)^2(1+k^3)}\le \frac5{16}a .
$$
The first inequality reduces to $12k^2-5k^3-2\ge0$. Its derivative $k(24-15k)$ changes sign from positive to negative, so the endpoint values $3/8$ and $6$ suffice. The second bound is the first inequality of G §4 (7) multiplied by $a$. Since
$$
 \langle a(V+\mu k^2U)^2\rangle
 \le 2D+2\mu^2\langle k U^2\rangle\le2E_0+4\mu^2,
$$
the integrated square estimate gives
$$
 \mu^2\int y^2\le\frac{15}{8}(2E_0+4\mu^2)\int y'^2 .
$$
On the other hand (2) and (3) give
$$
 \int y'^2+\mu\le (67E_0-\mu^2)\int y^2 .
$$
In particular $67E_0-\mu^2>0$. Combining and using the arithmetic-geometric mean inequality,
$$
 \mu^2
 <\frac{15}{8}\,4(E_0/2+\mu^2)(67E_0-\mu^2)
 \le\frac{15}{8}\left(\frac{135}{2}\right)^2 E_0^2
 =\frac{273375}{32} E_0^2<10000 E_0^2.
$$
This proves the claimed energy threshold.

## 4. Many disjoint oscillation tests at low energy

We show there are absolute $R>1$ and $\rho>0$ such that whenever $0<r\le1/8$ and $0<\mu\le\rho r^2$ there is an admissible release satisfying
$$
 E_0\le4r^2,\qquad
 n(g)\ \ge\ \left\lfloor\frac{r^2}{32R\mu}\right\rfloor .        \tag{5}
$$

First use an auxiliary equal two-atom initial probability at
$$
 A=1-r,\qquad B=1-h r^2,\qquad 0<h\le1 ,
$$
where $h$ will be fixed independently of $r,\mu$. Let $X=U(A,t)/\sqrt2$, $Y=U(B,t)/\sqrt2$. Then $X^2+Y^2=1$. Write $\Delta=d(A)-d(B)$, so
$$
 3r^2\le\Delta\le5r^2,\qquad d(B)\le5h^2r^4,\qquad
 E(0)=d(B)+\Delta/2\le3r^2.
$$
These follow from $d(1-s)=s^2(2-s)^2/(1-s)^2$. Both frequencies are at most one, so $E'\ge-4\mu E$. On $0\le t\le1/(32\mu)$ this gives
$$
 \Delta/4\le E(t)-d(B)\le\Delta/2.
$$

In time $\xi=rt$ the equations become
$$
 A^{-3}X_{\xi\xi}+2(\mu/r) A^{-1}X_\xi=(q-\Delta/r^2)X,
 \qquad
 B^{-3}Y_{\xi\xi}+2(\mu/r) B^{-1}Y_\xi=qY,
$$
where $q=(P-\lambda(B))/r^2$ is fixed by the unit-circle constraint. There exists an absolute $\gamma>0$ such that on each full unit interval in $\xi$ within this time range
$$
                              \int Y_\xi^2\,d\xi\ge\gamma .       \tag{6}
$$
Indeed allow parameters $A,B\in[7/8,1]$, $\mu/r\in[0,1]$ and $D_*=\Delta/r^2\in[3,5]$ independently. At the start of the unit interval take any point on the circle with tangent velocity satisfying
$$
 D_*/4\le A^{-3}X_\xi^2+B^{-3}Y_\xi^2+D_*X^2\le D_*/2.
$$
These data and parameters are compact. The force quotient has positive denominator bounded away from zero, and energy dissipation bounds velocities, so the integral is continuous. If it vanished, both $Y$ and $X$ would be constant, hence the equations with $D_*>0$ would force a pure mode. Its energy would be zero or $D_*$, excluded at the start. This proves (6) once $\rho\le1$.

Partition the physical time interval above into full windows of duration $T=R/r^2$ and a remainder. On each window take $\chi$ equal to one on the middle half and linear to zero at both ends. Choose $R\ge4$. The middle half contains at least $rT/4$ disjoint unit lengths of scaled time, so $\int |(\chi Y)'|^2\ge\gamma r^2T/4$ in physical time. Use the zero-boundary form on the window
$$
 Q_k[\phi]=\int \big[k^{-3}|\phi'|^2+(P+\mu^2 k-\lambda(k))\phi^2\big]\,dt .
$$
Since $e^{\mu B^2t}Y$ solves its equation at $B$, integration by parts gives
$$
 Q_B[\chi Y]=B^{-3}\int(\chi'-\mu B^2\chi)^2Y^2\,dt
       \le 32/T+4\mu^2T .
$$
Thus $B^{-3}-1\ge3h r^2$ gives
$$
 Q_1[\chi Y]\le Tr^4
 \left[\frac{32}{R^2}+5\rho^2+5h^2-\frac{3h\gamma}{4}\right]<0. \tag{7}
$$
Choose $h>0$ sufficiently small first, then $R$ sufficiently large, then $\rho>0$ sufficiently small. The constants are independent of $r,\mu$.

At each fixed pair $r,\mu$ there are only finitely many windows. Uniform pressure continuity on this finite time interval under weak approximation of the initial probability is proved in ZC §6. Replace the atoms by smooth normalized bumps and add a sufficiently small positive background, renormalizing and taking the square root as $g$. Keep the original test functions fixed. All the strict inequalities in (7) persist, and $E_0<4r^2$ persists. If the resulting $y$ had no zero inside one of these windows, the identity
$$
                  Q_1[\phi]=\int y^2 |(\phi/y)'|^2\,dt
$$
for tests compactly supported in its interior would imply nonnegativity on the full zero-boundary Sobolev space by density, contradicting (7). This gives a distinct interior zero in each window and proves (5). No atomic infinite-time conclusion is used.

## 5. Selecting the force level at each count

Fix $\mu$. Near any allowed release, both the number of zeros and exceptionality can be tested with a common late interval $[T,\infty)$ where $p+\mu^2>\mu^2/2$. Indeed $E(t)\to0$ by ZC for each release, $E(T)$ is continuous in the weak probability topology at any finite time, and $E$ decreases. Use (3) for the uniform lower bound. Choose $T$ away from zeros. By continuous dependence and simplicity the number of zeros through $T$ is unchanged in a neighborhood. Beyond $T$ there can be at most one zero by (2). A zero there forces growth after it, since the sign of the derivative at the zero persists and its magnitude increases. An exceptional release therefore has no such zero.

For an ordinary release choose $T$ still larger so that $y(T)y'(T)>0$, possible by the growing branch of ZC §2. This strict inequality persists locally and prevents any later zeros. Thus near an ordinary release the count is constant and the release remains ordinary. Near an exceptional release of count $j$ the count is $j$ or $j+1$, and the latter implies ordinary behavior. In particular the count is locally constant within each class, proving the component separation also in the smooth topology.

Start with an ordinary release of arbitrarily small energy and no zeros, available by §3 and concentration near one. Interpolate the initial probabilities linearly to any allowed release of count $m$, taking positive square roots. Energy at release is affine in this path parameter. For each $j<m$, take the first boundary of the relatively open parameter set where the count exceeds $j$, namely its infimum. The local properties just proved show that this boundary release is exceptional with exactly $j$ zeros. Nearby releases in the open set are ordinary with exactly $j+1$. This proves all the count assertions by taking $m=N(\mu)$.

Finally (4) and (5) with fixed $r$ give the order of $N(\mu)$. For any fixed $j$ take $r^2=C_j\mu$, where $C_j\ge\max(1/\rho,32R(j+1))$. For sufficiently small $\mu$ this is admissible and (5) gives at least $j+1$ zeros. Interpolate from a lower-energy ordinary release as above. The resulting exceptional and ordinary releases of count $j$ have $E_0\le4C_j\mu$. With §3 this proves (1).

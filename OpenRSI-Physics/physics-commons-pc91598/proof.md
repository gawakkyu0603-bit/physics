# Eventual exact optimality of the equally spaced elastic rim

**Theorem.** In [PC-91598](https://github.com/OpenRSI-Foundation/physics-commons/issues/15799), for every sufficiently large integer $K$ the regular coating $E_K$ maximizes the critical Bond number. It is the only maximizer up to rotation and changes on a set of length zero. The proof gives no numerical cutoff.

**Prior results and method.** I use Xinglang Zhang and Zhiqing Cui's [fixed analysis](https://github.com/DelicateNorman/elastic-rim-bond-threshold/blob/e71e47419cc796f6d733aafbfdca96c0236fd0a6/proof.md), denoted ZC. They established the common leading deficit, a spacing estimate in §4, and failure of the regular design at $K=2$. Their spacing estimate leaves room for exceptional intervals. Here the trial displacement in each interval has a length-dependent amplitude. Its energy has a strict supporting line at the regular length. A first comparison removes all exceptional intervals. A second uses the exact regular mode to retain a strict inequality for arbitrarily small deviations. A mean correction is needed in each comparison.

## 1. Coordinates and the regular mode

Use normalized disk and boundary measures $dA/(2\pi)$ and $d\theta/(2\pi)$. For $q=2{\bf1}_E-1$, write
$$
 Q_q(U)=\int_D(|\nabla U|^2-t|U|^2)+\int_{\partial D}(1+q)|U|^2,\qquad
 t=\Lambda(E_K),\quad h=1/K.
$$
The target is a strictly negative test of integral zero for every competing nonregular $E$. Complex tests suffice by taking real and imaginary parts. We can restrict to $E$ with $\Lambda(E)\ge t$. Write the alternating intervals, starting with a coated one, with signs $q_i=(-1)^i$ and lengths $\pi h u_i$, $0\le i<2K$. Pad by pairs of zero lengths if necessary. With $\delta_i=u_i-1$ put
$$
 \sum_{i\ {\rm even}}\delta_i=\sum_{i\ {\rm odd}}\delta_i=0,
 \qquad \sigma^2=\frac1{2K}\sum_i\delta_i^2.
$$
By ZC §§1–5,
$$
 0<t<\chi^2<6,\qquad \sum_i\delta_i^2\le C,
 \qquad 0\le u_i\le M,                                      \tag{1}
$$
for large $K$, where $\chi$ is the first positive zero of $J_0$. Constants below are uniform in this class. In particular $\sigma^2=O(h)$, but some $|\delta_i|$ could still be large.

Rotate the regular pattern to $\operatorname{sgn}\sin(K\theta)$. Let
$$
 \Phi(r,\theta)=e^{i\theta}\frac{J_1(\sqrt t r)}{J_1(\sqrt t)}.
$$
A null vector for the regular form can be taken as
$$
 U_h=\Phi+h e^{i\theta}W_h(K\theta,-K\log r),                \tag{2}
$$
where $W_h(x,y)$ is periodic in $x$ of period $2\pi$ and has zero $x$-mean at every height, in the almost everywhere sense. Indeed, split a minimizing eigenfunction by residue class modulo $K$. Classes missing the dipole orders $\pm1$ have strictly positive form on nonzero functions by ZC §2 (including the mean constraint in order zero) and nonnegative total boundary energy. The two dipole classes are conjugate for $K>2$. In the class $1\bmod K$ the trace coefficient in order one cannot vanish, since any nonzero zero-trace part has strictly positive shifted bulk energy and the other modes have positive shifted bulk energy. For strict positivity on a zero-trace mode of order one, apply ZC (2) at $t'$ with $t<t'<6$ and add $(t'-t)$ times the squared bulk norm. Normalize that coefficient to one. The interior equation gives precisely $\Phi$ in order one. The other modes have finite Dirichlet energy, so after rescaling they give $W_h\in H^1$ on the half-cylinder by the angular Poincaré inequality.

## 2. An interval functional

In an interval of length $\pi h u$ starting at $\theta_i$, use $\theta=\theta_i+hu x$ for $0<x<\pi$, and $y=-K\log r$. Write $U=\Phi+h e^{i\theta}V_i(x,y)$. The $V_i$ must glue across interval ends. They need not have zero mean. For $u>0$ set
$$
\begin{aligned}
 I_{h,q}(u,V)={}&
 \int\left(\frac{|V_x+ihuV|^2}{u}+u|V_y|^2
      -t h^2 u e^{-2hy}|V|^2\right)dx\,dy\\
 &+u\int_0^\pi\left(2q\,\Re V+h(1+q)|V|^2\right)_{y=0}dx ,
\end{aligned}                                                 \tag{3}
$$
where the first integral is on $(0,\pi)\times(0,\infty)$. The cross term from $\Phi$ with the uniform part of the form must also be kept. Set
$$
 a=1+\sqrt t\,J_1'(\sqrt t)/J_1(\sqrt t),\qquad
 L_{h,q}(u,V)=I_{h,q}(u,V)+2a u\int_0^\pi \Re V(x,0)\,dx.
$$
Then exactly
$$
 Q_q(U)=a+\frac{h}{2\pi K}\sum_i L_{h,q_i}(u_i,V_i).          \tag{4}
$$
This follows by integration by parts against $\Phi$, the zero average of $q$, and the logarithmic polar change of variables in the remaining bulk energy. By the deficit estimate of ZC and smoothness at $\chi$, $a=O(h)$. The form $L_{h,q}$ differs from $I_{0,q}$ by a polynomial of degree at most two in $V$ with coefficients $O(h)$ in bounded-form norm on $H^1$, including up to two derivatives in $u$ on $[1/2,3/2]$. This uses the trace inequality. The term $|V_x|^2/u$ cancels in the difference.

For the regular problem the term with $a$ vanishes on the zero-mean cylinder space. On that space $W_h$ minimizes the sum of (3) on the two consecutive unit intervals with signs $+,-$. Indeed (4) is nonnegative there by the residue class and the value at (2) is zero. At $h=0$ its quadratic part is the coercive Dirichlet form by angular Poincaré. Its minimizer is the real function
$$
 W(x,y)=-\frac4\pi\sum_{m\ge1,\ m\ {\rm odd}}
                \frac{\sin(mx)}{m^2} e^{-my}.                  \tag{5}
$$
It has zero trace on the vertical seams, changes sign upon translation by $\pi$, and has outward normal derivative $-\operatorname{sgn}\sin x$ at the base. The Fourier series converges in $H^1$ and the boundary condition holds in the weak equation. Subtract the two variational equations and test by the difference. Coercivity persists for small $h$, giving
$$
 \|W_h-W\|_{H^1}\le C h.                                       \tag{6}
$$
Thus the summed regular energy on a pair, evaluated at $W$, exceeds that at $W_h$ by $O(h^2)$ since the linear variation at the minimum is zero.

For either restriction $W_i(x,y)=W(i\pi+x,y)$,
$$
 \int |(W_i)_x|^2=\int |(W_i)_y|^2=B>0,\qquad
 q_i\int_0^\pi W_i(x,0)\,dx=-2B .
$$
The equal energies follow mode by mode. The last identity follows by testing the weak equation with $W$ and halving by symmetry.

## 3. The cost of the volume constraint

For clarity the following estimates concern two choices of $V_i$:
$$
\begin{array}{ll}
 {\rm I}:& V_i=b(u_i)W_i,\qquad b(u)=2u^2/(1+u^2),\\
 {\rm II}:& V_i=W_{h,i}+\delta_i W_i,\quad
 W_{h,i}(x,y)=W_h(i\pi+x,y),\quad |\delta_i|\le 1/2.
\end{array}                                                     \tag{7}
$$
Both give $H^1$ tests. In I all seam traces are zero and intervals of length zero are omitted. In II the seam traces agree by (2) and (5). Finite energy and square integrability in the punctured disk suffice at the origin, by the zero $H^1$ capacity of a point (or by logarithmic cutoffs on bounded truncations).

Let $P=1-r^2$. Subtract $\lambda P$ with $\lambda=\int_D U/\int_D P$. For I the change of $Q_q$ is $O(h^3)$, and for II it is $O(h^3\sigma^2)$. Here are details.

The $L^1$ norm of $W_i$ in a cell is finite by exponential decay at infinity. The weighted $L^1$ norms of $W_{h,i}$ with weight $e^{-2hy}$ are uniformly bounded too, by (6) and the $O(h^{-1/2})$ norm of this weight in $L^2$. The base traces have uniformly bounded $L^1$ norms. Consequently for I the integrals of $U$ against any bounded radial function in the disk are $O(h^2)$, using $r\,dr$ in absolute value equal to $h e^{-2hy}dy$, and the boundary integral of $U$ is $O(h)$. In both, $\Phi$ integrates to zero.

For II compare with (2) rotated to start at the same $\theta_0$ and multiplied by the phase restoring the factor $e^{i\theta}$. Its angular mean is zero at each radius. In the cell coordinates the physical angles differ from the regular angles by at most $\pi h\sum_i|\delta_i|\le2\pi\sigma$. The factor $u_i e^{i\theta}$ therefore differs from its regular counterpart by at most $|\delta_i|+2\pi\sigma$. The additional amplitude $\delta_i W_i$ also contributes an average factor $O(\sigma)$. Hence the same integral bounds hold with an extra factor $\sigma$. Finally, the polarized form against $P$ equals
$$
 Q_q(U,P)=\int_D(4-tP)U-2\int_{\partial D} U
$$
since $P$ vanishes on the rim. Expanding $Q_q(U-\lambda P)$ proves the two assertions.

## 4. Removing exceptional lengths

Use I. At $h=0$ the cell energy for $V=b W_i$ is
$$
 B\big[(u+u^{-1})b^2-4ub\big].
$$
Minimizing over $b$ gives (7). At this amplitude the energy $H$ has the exact identity
$$
 H(u)=-\frac{4Bu^3}{1+u^2}
      =-2B-4B(u-1)-\frac{2B(u-1)^2}{1+u^2}.                  \tag{8}
$$
All terms extend through $u=0$ with $H(0)=0$. The strict supporting line is the source of the gain. The difference
$$
 L_{h,q_i}(u,b(u)W_i)-H(u)
$$
has $C^2[0,M]$ norm $O(h)$, directly by (3) since $b$ is smooth and the singular gradient term has canceled. Thus the linear terms in the expansion about one sum to zero by the two separate length constraints, and the summed error beyond constant and linear terms is at most $Ch\sum_i\delta_i^2$. By (6) the constant terms of the full cell energies give the regular value up to $O(Kh^2)$ summed error. Equations (4) and (8) and the volume correction give, for some $c>0$,
$$
 0\le Q_q(U-\lambda P)\le -c h\sigma^2+C h^3 .
$$
The left inequality uses the competitor assumption. Consequently $\sigma^2=O(h^2)$ and $\max_i|\delta_i|\le\sqrt{2K}\,\sigma=O(\sqrt h)$. This includes the padded case, so no missing interval remains.

## 5. Exact comparison

Now use II. For each sign define
$$
 R_{h,i}(u)=L_{h,q_i}(u,W_{h,i}+(u-1)W_i).
$$
There are just two such functions. On $[1/2,3/2]$, (3) and (6) give
$$
 \big\|R_{h,i}- B(u+u^3-4u^2)\big\|_{C^2}\le Ch .
$$
Indeed at $h=0$ the amplitude is $u W_i$, and all coefficient differences and their first two length derivatives are bounded as in §2. The limiting second derivative is $B(6u-8)$, strictly negative near one. For large $K$ the entire set of lengths and one lie in that neighborhood. The summed constant terms now reproduce the **exact** regular value zero in (4), with no approximation error. Linear terms cancel within each sign. Taylor's inequality and §3 yield
$$
 0\le Q_q(U-\lambda P)\le -c' h\sigma^2+C h^3\sigma^2 .
$$
This forces $\sigma=0$. Every interval has length $\pi/K$, proving the theorem.

## 6. A second term for the optimum

Write $A=7\zeta(3)/\pi^2$ as in ZC. We also obtain
$$
 \chi^2-\Lambda_K^*=
 \frac{2A}{K}+\frac{1}{K^2}
       \left(\frac{2A^2}{\chi^2}-\frac{\pi^2}{6}\right)
       +O(K^{-3}).
$$
Indeed, (6) and stationarity let us replace $W_h$ by $W$ in (4) for the regular design with an error $O(h^3)$ in the full energy. Since $W$ is real, the first-order angular cross term in (3) vanishes. The remaining bulk perturbation in the cell is $O(h^2)$. The trace term with $a$ cancels over each pair of cells, and the two values of $1+q_i$ average to one. Thus
$$
 0=a-\frac{2B}{\pi}h+\frac{T}{\pi}h^2+O(h^3),
 \qquad T=\int_0^\pi W(x,0)^2 dx.
$$
Formula (5) gives $B=(4/\pi)\sum_{m>0,\ m\ {\rm odd}}m^{-3}$ and $T=(8/\pi)\sum_{m>0,\ m\ {\rm odd}}m^{-4}$. Hence $2B/\pi=A$ and $T/\pi=\pi^2/12$. As a function of $t$ the logarithmic derivative satisfies $2t a'=2a-a^2-t$ by the Bessel equation, with $a(\chi^2)=0$. At $\varepsilon=\chi^2-t$ this gives
$$
 a=\varepsilon/2-\varepsilon^2/(4\chi^2)+O(\varepsilon^3).
$$
Substitute and use $\varepsilon=O(h)$ and the exact optimality just proved.

# A fixed number of neutral sites

This proves Theorem 2 in [the main note](proof.md) for [PC-91553](https://github.com/OpenRSI-Foundation/physics-commons/issues/15693). Keep $h=T-k$ fixed and let $T\to\infty$. We refer to neutral sites as holes. The cases $h=0,1$ have a single translation class, so assume $h\ge2$.

The holes of $B_{T,k}$ are a balanced $h$-site set up to translation. Indeed the indicator of $B_{T,k}$ at residue $j$ is $\lceil(j+1)k/T\rceil-\lceil jk/T\rceil$, by counting integers in $[jk/T,(j+1)k/T)$. Its complement is $\lfloor(j+1)h/T\rfloor-\lfloor jh/T\rfloor$. Thus its sites are $\lceil iT/h\rceil-1$ for $1\le i\le h$. All cyclic distances of any fixed index span are rounded, so this is a translate of $B_{T,h}$ by the grid observation of §1 of the main note.

## 1. Reducing to a centered inverse

Let $P$ be the full $T\times T$ directed matrix of the main note with every site present, and let $A$ be the complement of a hole set $H$. Write $\lambda_A=\rho(P_{AA})$. For some constant $C_h$ independent of the arrangement,

$$
 1-C_h/T\le\lambda_A<1. \tag{5}
$$

Indeed $P$ is strictly positive and stochastic. The equal-real-gap lower bound of [Zhang and Cui, §3](https://github.com/DelicateNorman/periodic-dyck-adsorption/blob/671e94659a0cc499d4d8e39bc13a0258c06354e3/proof.md) gives
$\lambda_A\ge\sum_{l\ge1} K(lT/(T-h))$. The same bound follows from averaging real gaps by their §2. This sum equals one at spacing one and has bounded derivative for spacings at least one, since $|K'(x)|=O(x^{-5/2})$ by the beta integral. This proves (5).

Let $z$ run over the $T$th roots of unity. The Fourier multiplier of $P$ is

$$
 p(z)=\sum_{l\ge1} K(l)z^l
     =\frac{1-\sqrt{1-z}}{1+\sqrt{1-z}}
$$

with the principal square root. The multiplier at one is exactly one. For real $\lambda$ in the range (5), define $G_\lambda$ by using multiplier $1/(\lambda-p(z))$ on the other modes and zero at one. Write $G_\lambda(d)$ for its entry at directed distance $d$, and $D_\lambda=G_\lambda(0)$. Indeed,

$$
 |1-p(z)|\ge c |1-z|^{1/2}\ge c' T^{-1/2}\quad(z\ne1),
$$

so these denominators stay away from zero for large $T$ relative to $T^{-1/2}$. By the Fourier sum,

$$
 \sup_d|\partial_\lambda G_\lambda(d)|=O(\log T),\qquad
 \sup_d|G_\lambda(d)-G_1(d)|=O_h((\log T)/T). \tag{6}
$$

Here we used $T^{-1}\sum_{z\ne1}|1-z|^{-1}=O(\log T)$ by the elementary sine bound. Although (5) excludes $\lambda=1$, the centered inverse itself extends there.

Take a positive right Perron vector of $P_{AA}$, extended by zero on $H$. Its image under $\lambda_A I-P$ is strictly negative on $H$ and zero elsewhere. Normalize its negative to a probability vector $b$ on $H$. The full inverse is $G_{\lambda_A}-{\bf1}{\bf1}^\top/(T(1-\lambda_A))$. Restricting back to the holes gives

$$
 (G_{\lambda_A})_{HH} b=c_*(\lambda_A){\bf1},\qquad
 c_*(\lambda)=\frac1{T(1-\lambda)} . \tag{7}
$$

This argument uses no symmetry of the directed matrix.

## 2. Noncollision estimates

Uniformly over the range (5),

$$
 D_\lambda=1+O_h(T^{-1/2}),\qquad
 G_\lambda(d)=\tfrac12 b_d+O_h(T^{-1/2})\quad(1\le d<T),
 \qquad b_d=4^{-d}\binom{2d}{d}.
 \tag{8}
$$

To see this, at $\lambda=1$ use
$(1-p(z))^{-1}=\tfrac12+\tfrac12(1-z)^{-1/2}$ for $z\ne1$.
The centered cyclic coefficients for the second function $(1-z)^{-1/2}$ are obtained by subtracting the average over $0\le d<T$ from

$$
 L_d=b_d+\sum_{j\ge1}(b_{d+jT}-b_{jT}).
$$

Indeed insert an Abel factor $a^l$ in the power series, $0<a<1$, and subtract the common sum over $jT$ for $j\ge1$ before centering. The remaining terms $a^{jT}(b_{d+jT}-b_{jT})$ converge by domination. The extra part $(a^d-1)\sum_{j\ge1}a^{jT}b_{d+jT}$ tends to zero at fixed $T$ since it is $O_T((1-a)^{1/2})$. The sum of the absolute differences without Abel factors is bounded by $b_T$ by monotonicity and telescoping. The mean of $b_d$ is $O(T^{-1/2})$ by $b_d\asymp(d+1)^{-1/2}$, for example by Stirling's formula. Centering the constant multiplier contributes $\tfrac12({\bf1}_{d=0}-1/T)$. This gives (8) by (6).

Take an arrangement with $\lambda_A\le\lambda_B$, where $B=B_{T,k}$. Since balanced holes have all nonzero separations comparable to $T$, averaging the $h$ equations (7) for $B$ gives $c_*(\lambda_B)=1/h+O_h(T^{-1/2})$. Hence $c_*(\lambda_A)\le1/h+O_h(T^{-1/2})$. All off-diagonal entries in (7) are bounded below by $-O_h(T^{-1/2})$ by (8), so each $b_i\le 1/h+O_h(T^{-1/2})$. The sum is one, hence also $b_i\ge1/h-O_h(T^{-1/2})$. Each weighted off-diagonal row sum is therefore at most $O_h(T^{-1/2})$. By the same lower bound on the other terms and $b_i\ge1/(2h)$ for large $T$, every off-diagonal entry is at most $O_h(T^{-1/2})$. The lower estimate on $b_d$ in (8) now forces every directed hole separation to be at least $\epsilon_h T$ for some $\epsilon_h>0$. This excludes all collisions on the rescaled circle.

## 3. Smooth dependence on hole distances

In order to compare different integer roundings, we need two positional derivatives on compact subintervals of $0<x<1$, where $x=d/T$. We give an interpolation that agrees exactly at the grid points. Put $a=(1-\lambda)/(1+\lambda)$ and $\beta=1-a^2$. For $\lambda<1$ and $1\le d<T$,

$$
 \begin{aligned}
 G_\lambda(d)=c_*(\lambda)+\frac{2}{(1+\lambda)^2}
 \left[-\frac{2a\,\beta^{T-1-d}}{1-\beta^T}
 +\frac1\pi\int_0^\infty
 \frac{\sqrt s}{s+a^2}\frac{(1+s)^{-1-d}}{1-(1+s)^{-T}}\,ds\right].
 \end{aligned}\tag{9}
$$

Indeed

$$
 \frac{1}{\lambda-p(z)}=\frac1{1+\lambda}
 +\frac{2}{(1+\lambda)^2}
 \left(\frac{2a}{1-z-a^2}+\frac1{\sqrt{1-z}+a}\right).
$$

Use $(\sqrt{X}+a)^{-1}=\pi^{-1}\int_0^\infty \sqrt s\,ds/[(s+a^2)(s+X)]$, obtained by $s=u^2$ and partial fractions for $X>0$, then continuation and the limit at zero. Expand $(\beta-z)^{-1}$ in negative powers of $z$ and $(1+s-z)^{-1}$ in nonnegative powers. On the root grid these yield the two terms in (9), respectively. The integrals are absolutely integrable for $a>0$ even at the mode $z=1$. The constant multiplier contributes only on the diagonal. Finally remove the mode at one to get the displayed $c_*$ term.

Use (9) at $d=Tx$ to define $G_\lambda(Tx)$ off the grid. For $l=1,2$, uniformly on compact subintervals of $(0,1)$ and over (5),

$$
 \sqrt T\ \partial_x^l G_\lambda(Tx)
 \ \longrightarrow\
 \frac{1}{2\pi}\int_0^\infty
 \frac{(-v)^l v^{-1/2} e^{-xv}}{1-e^{-v}}\,dv .
 \tag{10}
$$

In fact $a=O_h(T^{-1})$, $1-\beta^T\asymp T a^2$ and $-\log\beta\asymp a^2$ uniformly for $a>0$ this small. The scaled derivative of the pole term is $O(\sqrt T\,a(Ta^2)^{l-1})=o(1)$. Substitute $v=T\log(1+s)$ in the integral. The remaining density factor after multiplication by $\sqrt T$ is $T^{-1/2}\sqrt s/(s+a^2)$ with $s=e^{v/T}-1$. This is at most $v^{-1/2}$ and converges to it at every $v>0$, uniformly in $\lambda$. The factor $v^l$ permits dominated convergence at the origin. This proves (10).

Let $g_{T,\lambda}(x)=\sqrt T G_\lambda(Tx)$ and let $V(x)$ be the primitive of the $l=1$ limit in (10) with $V(1/2)=0$. Then $V''(x)>0$. We have $g_{T,\lambda}(x)-g_{T,\lambda}(1/2)\to V(x)$ in $C^2$ on compact subintervals by (10). The constants $g_{T,\lambda}(1/2)$ are uniformly bounded by (8) at a nearest grid point and the derivative bound.

## 4. A finite-dimensional comparison at a common spectral parameter

For separated configurations of holes let $G_H(\lambda)$ be the matrix in (7), with the extension (9) on its off-diagonal entries. It is $D_\lambda I+O_h(T^{-1/2})$ and hence invertible for large $T$. Put

$$
 c_H(\lambda)=\left({\bf1}^\top G_H(\lambda)^{-1}{\bf1}\right)^{-1}.
$$

Equation (7) gives $c_H(\lambda_A)=c_*(\lambda_A)$. Let $H_B$ be the balanced hole set. By (6), $|\partial_\lambda c_{H_B}|=O_h(\log T)$, whereas $c_*'(\lambda)=1/[T(1-\lambda)^2]\ge T/C_h^2$. Thus $c_*-c_{H_B}$ is strictly increasing and vanishes at $\lambda_B$. Every arrangement beating or tying $B$ must satisfy

$$
 c_H(\lambda_A)\le c_{H_B}(\lambda_A). \tag{11}
$$

Now place the $h$ holes at ordered positions $s_i$ on a circle of length $h$ in the coordinates of §1 of the main note, and put $x_{ij}=(s_j-s_i\bmod h)/h$ for $i\ne j$. The matrix inverse expansion gives

$$
 \sqrt T\left(c_H(\lambda)-D_\lambda/h\right)=
 \frac1{h^2}\sum_{i\ne j}g_{T,\lambda}(x_{ij})+O_h(T^{-1/2}).
 \tag{12}
$$

The error holds through two positional derivatives, uniformly on closed regions of positive separation. This follows by the Neumann series around $D_\lambda I$, since the off-diagonal perturbation and both of its derivatives are $O_h(T^{-1/2})$. The first-order term in the scalar reciprocal is exactly the sum of these off-diagonal entries divided by $h^2$.

Subtract the configuration-independent term $(h-1)g_{T,\lambda}(1/2)/h$ on the right of (12) and on the left. The resulting objective converges uniformly with two derivatives to the pair energy $h^{-2}\sum_{i\ne j}V(x_{ij})$. The latter is uniquely minimized, up to translation, by equal gaps. Indeed for each forward index span $l$ the mean of $x_{i,i+l}$ is $l/h$, and strict Jensen for $l=1$ forces all gaps to agree. Its mixed positional Hessian entries for distinct sites are strictly negative since the contributions are $-h^{-4}(V''(x_{ij})+V''(x_{ji}))$.

The noncollision estimate, compactness and (11) therefore imply that every sequence beating or tying the floor configuration tends to equal spacings after rescaling. Apply §1 of the main note with $q=h$, $m=T/h$, at the common parameter $\lambda_A$ of (11). Uniformity of (10)–(12) permits this varying parameter. Only the balanced hole configuration up to translation is possible for all sufficiently large $T$. Taking complements proves Theorem 2.

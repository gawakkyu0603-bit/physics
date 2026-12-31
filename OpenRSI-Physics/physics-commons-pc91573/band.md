# Uniform reflection symmetry from the vortex law through the Newtonian law

**Theorem (computer-assisted).** Let $2\le k\le61/20$ be real. Suppose five distinct planar points $q_i$ satisfy $|q_{i+1}-q_i|=1$ cyclically. Crossings are allowed. For positive $m_i$ summing to one, center of mass $c$ and common $\lambda>0$, assume
$$
\sum_{j\ne i} m_j\frac{q_j-q_i}{|q_j-q_i|^k}=-\lambda(q_i-c).
$$
Then a line reflection preserves the physical mass distribution and induces a reversal of the cycle.

The exponent is the power in the denominator of the **vector** interaction. The interval includes the relative-equilibrium equations for point vortices with positive circulations ($k=2$), Newtonian gravitation ($k=3$), and an open neighborhood of the Newtonian exponent. The count below uses this symmetry theorem. The bifurcation and global count sections use the letter $A$ for the same exponent $k$.

**Scope and prior result.** [PC-91573](https://github.com/OpenRSI-Foundation/physics-commons/issues/15739) asks about $k=3$. [Qian's earlier submission 15862](https://github.com/OpenRSI-Foundation/physics-commons/issues/15862) already gives a computer-assisted proof at that exponent using the complementary ordering and relabeling below. The contribution here is uniform control over the continuous exponent interval. We use the two-term equations of [Deng and Hampton](https://arxiv.org/pdf/2112.06755), equation (4), and reduce the remaining constraints to a linear system with five rows. After relabeling, two adjacent lengths are exchanged. A directional derivative excludes distinct exchanged roots, even if a symmetric root moves with $k$. The calculation bounds the values and the directional derivatives as functions of $k$ with rigorous Taylor remainders.

## 1. Necessary equations and zero factors

Number the vertices from zero, take $p_i=q_{2i}$ modulo 5, and relabel the masses in the same order. Write $[u,v]$ for the oriented planar determinant. Then
$$
|p_{i+2}-p_i|=1,\quad E_i=p_{i+1}-p_i,\quad
a_i=|E_i|,\quad d_i=a_i^{-k}-1,\quad D_i=[E_i,E_{i+1}].
$$
With $c$ the center of mass, subtraction of the unit interaction $c-p_i$ gives
$$
F_i=m_{i+1}d_i E_i-m_{i-1}d_{i-1}E_{i-1}
=(1-\lambda)(p_i-c).
$$
Taking $[E_i,F_{i+1}-F_i]=0$ gives the two-term Laura–Andoyer equations
$$
m_{i+2}d_{i+1}D_i=m_{i-1}d_{i-1}D_{i-1}. \tag{1}
$$

In particular **every $d_i$ and $D_i$ is nonzero**. Suppose by cyclic relabeling that $d_0=0$. Use complex coordinates $p_0=0,p_1=1,p_3=v=\exp(i\pi/3)$, up to reflection. Put $p_2=u$ with $|u|=1$. The two distinct unit-circle intersections about $1,u$ are $p_0,p_4$, so $p_4=1+u$ by midpoint symmetry. Since $1,u,v$ are three distinct points on the unit circle, $D_1\ne0$. Equation (1) at $i=1$ forces $d_2=0$. Thus $|v-u|=1$, giving $u=1$ or $u=v^2$. The first repeats $p_1$ and the second gives $p_4=v$, both impossible. Now any vanishing $D_i$ propagates by (1) to all five, forcing collinearity. Five unit steps along one line cannot close.

The ratios in (1) connect the five masses in a single cycle. Substitution therefore shows that for a common nonzero factor $K$,
$$
m_j=K\,\frac{d_{j+2}}{D_jD_{j-2}}. \tag{2}
$$
In particular the normalized masses are unique. By (1) and positivity, $d_i d_{i+1}D_i$ all have the same sign.

For a second necessary condition use the five rows
$$
L_i=([p_i,E_i],E_{i,x},E_{i,y}),\qquad
w_i=\frac{d_{i-1}d_{i+1}}{D_{i+2}}.
$$
Indeed $[E_i,F_i]=m_{i-1}d_{i-1}D_{i-1}=K w_i$, while $[E_i,(1-\lambda)(p_i-c)]$ is a common linear combination of the three entries of $L_i$. Thus
$$
w\ \text{is in the column space of } L. \tag{3}
$$
No division by $1-\lambda$ is needed.

## 2. A bounded parameter domain

By a cyclic shift choose $r=a_0=\min_i a_i$. Reverse the order via $i\mapsto1-i$ if necessary to make $a_2\ge a_3$, giving $a_2\ge1/2$ since $|p_2-p_4|=1$. Both $a_1$ and $a_4$ are at least $\max(r,1-r)\ge1/2$ by the triangle inequality.

Also $r\le(1+\sqrt5)/2<13/8$. In fact, for the original unit edge vectors $e_i=q_{i+1}-q_i$, their sum vanishes and the $a_i$ are the lengths of $e_j+e_{j+1}$ in some order. By Parseval on the five-cycle the sum of their squares is at most
$$
\max_{1\le n\le4}|1+\exp(2\pi i n/5)|^2\sum_j|e_j|^2
=5((1+\sqrt5)/2)^2.
$$

Finally $a_1\le39/20$. Otherwise $r\ge a_1-1>19/20$. For the midpoint $M$ of $p_1,p_2$, the median identity and $|p_4-p_1|=|p_4-p_2|=1$ give
$$
a_4\le |p_0-M|+|p_4-M|
=\sqrt{(1+r^2)/2-a_1^2/4}+\sqrt{1-a_1^2/4}
< r/\sqrt2+\sqrt{79}/40 <r,
$$
a contradiction.

Use a Euclidean isometry to put
$$
p_0=(-r/2,0),\quad p_1=(r/2,0),\quad p_3=(0,h),\quad
h=\sqrt{1-r^2/4}.
$$
Take $p_2=p_0+u$, $u=(x,y)=(\cos(\pi t),\sin(\pi t))$, $-1\le t\le1$. Let $J(x,y)=(-y,x)$. Both possible points $p_4=p_1+v$, $v=(X,Y)$, are covered by
$$
v=\tfrac12 E_1+s\sqrt{1/a_1^2-1/4}\,J E_1,\qquad
E_1=(x-r,y),\quad s\in\{-1,1\}.
$$
The squared lengths used in the test are
$$
\begin{aligned}
a_1^2&=1+r^2-2rx,&a_4^2&=1+r^2+2rX,\\
a_2^2&=2-rx-2hy,&a_3^2&=2+rX-2hY.
\end{aligned}
$$
This domain imposes no convexity or simplicity condition.

## 3. Two forms of the test

The first form uses minors of (3), with row and column scalings to avoid singular interval expressions when $r$ or $a_3$ is small. Put
$$
\delta_1=d_1/r,\quad \delta_4=d_4/r,\qquad
R=r^k,\quad c_0=1-R,\quad c_3=1-a_3^k.
$$
Write
$$
b_k(a)=\frac{a^{-k}-1}{1-a^2}
=\frac{k}{2}\int_0^1(1+u(a^2-1))^{-k/2-1}\,du.
$$
At $a=1$ take $b_k(1)=k/2$. The integral gives monotone decrease in $a>0$, and the quotient gives monotone increase in $k>0$, since $-\log(a)/(1-a^2)>0$ for $a\ne1$. Hence bounds at two opposite endpoints suffice. We have $\delta_1=(2x-r)b_k(a_1)$, $\delta_4=(-2X-r)b_k(a_4)$ and $d_2=(1-a_2^2)b_k(a_2)$. For the sign test of §1 we can replace $(d_0,\ldots,d_4)$ by
$$
(1-r,\,2x-r,\,1-a_2^2,\,1-a_3^2,\,-2X-r)
$$
and $D_0,D_4$ by $y,Y$ respectively, since $D_0=ry,\ D_4=rY$.

Normally set $\tau=1$, $E'_3=E_3$. When $a_3^2<1/2$ we may instead set
$$
z=p_3-p_1=(-r/2,h),\quad S=v+z,\quad E'_3=JS/|S|,\quad
\tau=2[z,v]/|S|.
$$
Indeed $E_3=v-z=\tau E'_3$ by equal unit lengths, $|S|^2=4-a_3^2$ and here $a_3=|\tau|$. In either convention put $b=a_3^k/\tau$, evaluated in the second as $\mathrm{sgn}(\tau)|\tau|^{k-1}$. Define $D'_2=[E_2,E'_3]$ and $D'_3=[E'_3,E_4]$.

Take line rows $\ell=(L_0/r,L_1,L_2,L_3/\tau,L_4)$, so $\ell_0=(0,1,0)$ and $\ell_3$ uses $E'_3$. Define
$$
\begin{aligned}
(B_0,\ldots,B_4)&= (D'_2,D'_3,Y,y,D_1),\\
(P_0,\ldots,P_4)&=
(Rr b\delta_4\delta_1,\ c_0 b d_2,\ R\delta_1 c_3,\ R b d_2\delta_4,\ c_3 c_0).
\end{aligned}
$$
All five four-row determinants of $(B_i\ell_i,P_i)$ must vanish. To see this, multiply the last column of $(L,w)$ by $R a_3^k$, divide rows 0 and 3 by $r$ and $\tau$ respectively, and multiply each row by $B_i$. Every scaling is valid at a true solution. The resulting formulas can be evaluated on boxes touching collisions.

The second form directly eliminates the three common coefficients in (3) using rows 0, 1 and 4. Put
$$
A=w_0/r,\quad B=\frac{w_1-A(x-r)}{y},\quad
C=\frac{w_4+A(X+r)}{Y},\qquad
T=\frac{(B+C)h}{r}-A,\quad U=\frac{B-C}{2}.
$$
Indeed the three coefficients of $L$ must be $((B+C)/r,A,U)$. Rows 2 and 3 therefore require
$$
\begin{aligned}
f&=w_2-T(x-r/2)-U(h-y)=0,\\
g&=w_3+T(X+r/2)-U(Y-h)=0. \tag{4}
\end{aligned}
$$
Here $D_1=h(x-r)+ry/2$, $D_3=-h(X+r)+rY/2$, and
$D_2=(x-r/2)(h-Y)-(X+r/2)(h-y)$. This form is used for differentiation only on boxes where all divisions and square roots are regular.

## 4. Excluding two distinct exchanged roots

For $s=1$ relabel via $\sigma(i)=2-i$, then normalize the new points as in §2, without requiring that the new first edge be shortest. This normalization reverses orientation since
$$
[p_1-p_2,p_4-p_2]=-[E_1,v]<0.
$$
The new branch is again positive because $[p_0-p_1,p_3-p_1]=-rh<0$ before normalization. In the new coordinates the first two lengths are $a_1,r$ and the new vertical component of $u$ is $ry/a_1$, by taking the determinant of $p_1-p_2$ with $p_0-p_2$ and reversing orientation.

Fix the sign of $y$ and use coordinates $(r,a)$ with $a=a_1$, setting
$$
x=\frac{1+r^2-a^2}{2r},\qquad y=\pm\sqrt{1-x^2}.
$$
A true solution and its relabeling give zeros of both components in (4) at $(r,a)$ and $(a,r)$ on the same branch with the same sign of $y$. If a square containing these two points has regular formulas throughout and
$$
(\partial_r-\partial_a) f\ne0\quad\text{throughout},\qquad
\text{or}\qquad (\partial_r-\partial_a)g\ne0\quad\text{throughout},
\tag{5}
$$
then $r=a$. Otherwise the two distinct points would contradict Rolle's theorem on the joining segment. The segment need not respect the shortest-edge condition, which was used only to select a representative.

When $r=a$ the relabeled normalized configuration reconstructs exactly the original positions, because $r,a$, the sign of $y$, and $s$ determine them. The orientation-reversing isometry realizes $\sigma$ and fixes $p_1$, so it is a line reflection. The permuted masses are a second solution with the same normalized labeled positions, hence are identical by (2).

## 5. Uniform enclosures in the exponent

Write $I=[2,61/20]$, $M=101/40$, $W=21/20$, $N=8$. Every product $d_i d_j$ occurring in (4) is
$$
(a_i a_j)^{-k}-a_i^{-k}-a_j^{-k}+1.
$$
Thus (4) is linear in functions $b^{-k}$ with positive shape-dependent $b$, and in the constant 1. For $z=-\log b$ the normalized order-$n$ derivative with respect to $k$ is
$$
e^{kz}z^n/n!.
$$
The function `expseq` forms these coefficients at $M$ for $0\le n<N$ and on the entire interval $I$ at $n=N$. The routine `series` combines them by the two linear expressions in (4), with the constant 1 entering only at $n=0$. All operations also propagate the relevant shape derivatives by the chain rule.

More explicitly, for $F=f,g$ let $C_n=\partial_k^n F/n!$. For a shape box $Q$ in $(r,t)$ with midpoint $m$ and exponent set $J$, use the coefficient enclosure
$$
C_n(m,J)+\partial_r C_n(Q,J)(Q_r-m_r)
+\partial_t C_n(Q,J)(Q_t-m_t).
$$
This follows by integration along the segment from $m$. Here $J=\{M\}$ for $n<N$, and $J=I$ at $n=N$. The entries `u,v,dr,dt` of `AD` store the whole-box value, the midpoint value and both whole-box partial derivatives. For (5) take $Q$ instead to be the square of the interval hull of $r,a_1$, and initialize the `dr` derivatives of $(r,a)$ to $(1,-1)$. That slot gives interval coefficients directly for the directional derivative on the whole square. In this case Taylor's theorem is applied to the directional derivative itself. Shape and exponent derivatives commute on the regular domain. We never differentiate a choice of the unknown intermediate point in Taylor's theorem.

On any exponent subinterval $J'\subset I$, Horner evaluation of these coefficient intervals at $J'-M$ encloses the target function throughout. The order-$N$ coefficient covers the Lagrange remainder separately for each function, point and exponent. If no regular enclosure for a division, logarithm or square root is obtained, the corresponding test is skipped.

## 6. Reproduction and finite covering

Run `python band.py` with CPython and `python-flint==0.9.0`. The standalone code uses outward-enclosing Arb real balls at 80 bits, with the output recorded in `band.txt`. The initial domain has both signs and $[0,13/8]\times[-1,1]$. A depth-$d$ box with indices $i,j$ uses
$$
\frac{13}{8\,2^d}[i,i+1],\qquad
-1+\frac{2}{2^d}[j,j+1].
$$
The four children double both indices and independently add 0 or 1. The code processes each box as follows.

1. Exclude by a strict violation of the bounds in §2 or by two certified opposite signs in §1.
2. Exclude if any scaled determinant in §3 omits zero throughout $I$. In evaluating nonnegative powers on a ball meeting zero, `powpos` uses the upper bound from its absolute upper endpoint, since all exponents used there are positive. The signed factor $b$ near $\tau=0$ is enclosed symmetrically if its sign is uncertain.
3. For a sufficiently narrow shape box (angular radius below $1/128$), try §5. The exponent recursion starts at the full interval and bisects it, using the offsets
$$
W\left(2^{-j}[i,i+1]-\tfrac12\right),\qquad 0\le i<2^j,
$$
   from $M$ at exponent depth $j$. Each subinterval must either exclude a zero in (4) or, from $j=2$ onward, certify (5) with $s=1$ and a definite sign of $y$. If a subinterval remains undecided at $j=8$, this test cannot close the shape box.
4. When the angular radius is below $1/256$, the code can also repeat the determinant test separately on eight equal exponent subintervals. Each must certify an exclusion.
5. Subdivide every unresolved shape box. Reaching depth 25 unresolved raises an exception.

Every terminal decision therefore establishes impossibility or symmetry throughout the relevant part of the parameter space. The run processes 26,994 boxes, including 6,748 subdivisions, with greatest shape depth 19. Of the leaves, 2,524 close by a determinant on $I$, 174 by the eight-part determinant test, 11,233 by §5, and the remaining 6,315 by geometry and sign. There are no unresolved boxes. Equation (5) and §4 give the asserted reflection for every actual configuration. $\square$

## Background

[Deng and Hampton](https://arxiv.org/pdf/2112.06755), §§3–5, discuss fixed-mass finiteness for rational exponents, the symmetric families and their Newtonian classification conjecture. [Alvarez-Ramírez, Gasull and Llibre](https://arxiv.org/pdf/2204.03808) classify Newtonian equilateral pentagons under an axis assumption. The present proof does not invoke these classifications. For the earlier Newtonian symmetry proof see [Qian's pinned materials](https://github.com/QingyunQian/OpenProblemHunter/tree/c9b509981f06ab45e2eb730c25ad2125490ca6ea/problems/mathematical-physics/PC-091573-equilateral-five-body-reflection).

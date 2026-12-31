# Reflection symmetry of Newtonian equilateral five-body central configurations

**Independent verification only.** [Qian's submission 15862](https://github.com/OpenRSI-Foundation/physics-commons/issues/15862) already reports this Newtonian conclusion. See [the uniform exponent result](../band.md) for the extension. The files `check.py` and `check.txt` accompany this Newtonian verification only.

**Theorem (computer-assisted).** The answer to [PC-91573, issue 15739](https://github.com/OpenRSI-Foundation/physics-commons/issues/15739) is yes. For five distinct planar points on a cyclically ordered chain of unit edges, possibly crossing, with positive masses summing to one and satisfying the Newtonian central-configuration equations, some line reflection preserves the positions and their assigned masses. In fact it induces a reversal of the given cycle.

We eliminate the masses and test two real shape parameters. The finite calculation covers both intersection choices in constructing the pentagon. For each surviving box it places the original shape and a suitable relabeling in a common rectangle on which two necessary equations are jointly injective. This gives exact symmetry without requiring a numerical solution to be exactly symmetric.

## 1. Necessary equations and zero factors

Number the vertices from zero, take $p_i=q_{2i}$ modulo 5, and relabel the masses in the same order. Write $[u,v]$ for the oriented planar determinant. Then
$$
|p_{i+2}-p_i|=1,\quad E_i=p_{i+1}-p_i,\quad
a_i=|E_i|,\quad d_i=a_i^{-3}-1,\quad D_i=[E_i,E_{i+1}].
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
\max_{1\le k\le4}|1+\exp(2\pi i k/5)|^2\sum_j|e_j|^2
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
R=r^3,\quad c_0=1-R,\quad c_3=1-a_3^3.
$$
The function $B(a,t)=t(1+a+a^2)/(a^3(1+a))$ gives $\delta_1=B(a_1,2x-r)$, $\delta_4=B(a_4,-2X-r)$, $d_2=B(a_2,1-a_2^2)$. For the sign test of §1 we can replace $(d_0,\ldots,d_4)$ by
$$
(1-r,\,2x-r,\,1-a_2^2,\,1-a_3^2,\,-2X-r)
$$
and $D_0,D_4$ by $y,Y$ respectively, since $D_0=ry,\ D_4=rY$.

Normally set $\tau=1$, $E'_3=E_3$. When $a_3^2<1/2$ we may instead set
$$
z=p_3-p_1=(-r/2,h),\quad S=v+z,\quad E'_3=JS/|S|,\quad
\tau=2[z,v]/|S|.
$$
Indeed $E_3=v-z=\tau E'_3$ by equal unit lengths, $|S|^2=4-a_3^2$ and here $a_3=|\tau|$. In either convention put $b=a_3^3/\tau$, evaluated in the second as $\tau|\tau|$. Define $D'_2=[E_2,E'_3]$ and $D'_3=[E'_3,E_4]$.

Take line rows $\ell=(L_0/r,L_1,L_2,L_3/\tau,L_4)$, so $\ell_0=(0,1,0)$ and $\ell_3$ uses $E'_3$. Define
$$
\begin{aligned}
B_i\ (i=0,\ldots,4)&:\quad (D'_2,D'_3,Y,y,D_1),\\
P_i\ (i=0,\ldots,4)&:\quad
(Rr b\delta_4\delta_1,\ c_0 b d_2,\ R\delta_1 c_3,\ R b d_2\delta_4,\ c_3 c_0).
\end{aligned}
$$
All five four-row determinants of $(B_i\ell_i,P_i)$ must vanish. To see this, multiply the last column of $(L,w)$ by $R a_3^3$, divide rows 0 and 3 by $r$ and $\tau$ respectively, and multiply each row by $B_i$. Every scaling is valid at a true solution. The resulting formulas can be evaluated on boxes touching collisions.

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

## 4. The involution

For $s=1$ relabel via $\sigma(i)=2-i$, then normalize the new points as in §2, without requiring that their new first edge be shortest. This normalization reverses orientation since
$$
[p_1-p_2,p_4-p_2]=-[E_1,v]<0.
$$
The new branch is again positive because $[p_0-p_1,p_3-p_1]=-rh<0$ before normalization. The new parameters satisfy
$$
r'=a_1,\qquad x'=(1-rx)/a_1,\qquad y'=ry/a_1,
$$
by projecting $p_0-p_2$ onto the new first edge and its perpendicular, with the orientation reversed. Wherever $1-rx>0$ we may choose $t'=\arcsin(y')/\pi$. Thus $(r',t')$ also solves (4) for $s=1$ at every true solution under consideration here.

## 5. Finite certificate and conclusion

The accompanying `check.py` implements the following finite verification using outward-enclosing Arb real balls. Run `python check.py` with Python and `python-flint==0.9.0`. The output is recorded in `check.txt`. All displayed centers below are exact rationals. The program uses enclosing balls for the rectangles, and checks injectivity and containment on the *same* enclosing balls.

For $s=1$ use three rectangles of radius $10^{-7}$ in both coordinates around
$$
10^{-9}(524267901,-97228651),\qquad
10^{-9}(618033989,200000000),\qquad
10^{-9}(1618033989,-400000000).
$$
The routine `local()` checks that each interval Jacobian of $(f,g)$ has determinant excluding zero. Rounded-out enclosures, in order, lie in $[-149000,-147000]$, $[1740000,1760000]$, and $[-0.00047,-0.00045]$. Every matrix in the corresponding entrywise interval is therefore nonsingular. For two points of the same rectangle the integral of the Jacobian along their segment, with parameter from zero to one, belongs to this interval too. Hence the map $(f,g)$ is injective there.

The global calculation starts with both signs and $[0,13/8]\times[-1,1]$. A depth-$d$ box with indices $i,j$ uses the intervals
$$
\frac{13}{8\,2^d}[i,i+1],\qquad
-1+\frac{2}{2^d}[j,j+1].
$$
The four children double both indices and independently add 0 or 1. Each box is processed as follows.

1. Discard it if a bound in §2 fails or if two of the sign products in §1 are certified to have opposite signs.
2. Discard it if a scaled determinant in §3 excludes zero. For $r>1$ a further test uses the centered enclosure for either component $F$ of (4) on a box $Q$ with midpoint $m$,
$$
F(m)+\partial_r F(Q)(Q_r-m_r)+\partial_t F(Q)(Q_t-m_t).
$$
   The class `AD` propagates values on the box, values at its midpoint, and both partial derivatives on the box by the chain rule. Inconclusive divisions or square roots defer the corresponding test.
3. From depth 18 onward accept a surviving box only if $s=1$, $1-rx>0$, and both the whole box and the image from §4 are enclosed in the same injectivity rectangle.
4. Subdivide every other box, raising an error if depth 35 is reached unresolved.

The run at 80 bits processes 36,290 boxes, subdividing 9,072 and reaching depth 29. The three local tests accept 59, 25 and 2 leaves respectively. Every other leaf is excluded. These counts concern a covering and make no assumption about the existence of a solution in any particular leaf.

For any actual configuration the two parameter pairs in §4 must consequently coincide by injectivity. They reconstruct exactly the same labeled points because the intersection branch is also the same. The orientation-reversing normalization thus realizes $\sigma$ on the original configuration and fixes $p_1$. A planar orientation-reversing isometry with a fixed point is a line reflection. The relabeled masses are a second normalized solution on the same labeled positions, so they coincide by (2). This proves the assertion for the physical mass distribution. $\square$

## Relation to previous work

[Deng and Hampton](https://arxiv.org/pdf/2112.06755) supply the two-term Laura–Andoyer reduction in equation (4), prove a fixed-mass finiteness result and discuss the classification problem in Conjecture 1. [Alvarez-Ramírez, Gasull and Llibre](https://arxiv.org/pdf/2204.03808) classify equilateral pentagons with an axis already assumed. [Campa-Raymundo and Franco-Pérez](https://arxiv.org/abs/2505.16101) impose equal masses and equal angular spacing. The general finiteness question addressed by [Chen and Tong](https://arxiv.org/abs/2610.16107) fixes the masses. Here the added step is a simultaneous exclusion of asymmetric configurations over all positive masses, using (3), the two global charts, and the involution in §4. No prior shape classification is used in the proof.

# Bifurcation of the regular equilateral five-body configuration

For five planar vertices with $|q_{i+1}-q_i|=1$ (indices modulo five), consider
$$
 \sum_{j\ne i}m_j\frac{q_j-q_i}{|q_j-q_i|^A}
    =\lambda(c-q_i),\qquad m_i>0,\qquad
 c=\frac{\sum m_iq_i}{\sum m_i},\qquad \lambda>0 .
$$
The real exponent is $A\ge2$. We allow the mass ratios to vary with the shape. Normalize the total mass to one when counting solutions. Isometries and dihedral relabelings are identified. Near a regular convex pentagon this also counts physical mass distributions, since the boundary order of the convex hull is intrinsic.

**Theorem.** Put $R=\sqrt5$, $p=(1+R)/2$. The sole bifurcation exponent from the regular convex pentagon is the unique root
$$
 \frac{A_c}{p^{A_c}-1}=\frac{2}{R},\qquad
 3.120368562858<A_c<3.120368562859 .
 \tag{1}
$$
In a neighborhood of that shape, for all $A$ sufficiently close to $A_c$, the only solution for $A\le A_c$ is the regular pentagon. For $A>A_c$ there are exactly three solutions there, the regular pentagon and two distinct nonregular convex pentagons. All have reflection symmetry of positions and masses. No symmetry hypothesis is imposed in this local classification. For each fixed $A\ne A_c$ the regular solution is locally isolated, also under sufficiently small variations of $A$.

Globally there are at least three reflection-symmetric convex solutions for **every** $A>A_c$. Within the symmetric convex family of type A4 there are exactly three for all sufficiently large $A$. The two limiting shapes and approach rates are given in §5.

**Relation to earlier work.** [Deng and Hampton, pp. 10–11](https://arxiv.org/pdf/2112.06755#page=10) report numerical evidence for a transition in their symmetric convex type A4, the proposed counts on either side, and the two limiting shapes. They report interval uniqueness in A4 on $[2,3]$. Their separate [Conjecture 1, p. 12](https://arxiv.org/pdf/2112.06755#page=12) concerns positive masses in the **Newtonian case** $A=3$ only. That conjecture describes the regular pentagon and star with equal masses and the symmetric configurations of the paper. The [Newtonian reflection problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/15739) has a [prior submission by Qian](https://github.com/OpenRSI-Foundation/physics-commons/issues/15862). This note concerns the homogeneous family. The next part completes the symmetric convex count for all exponents.

## 1. Eliminating masses near the regular pentagon

Write $T=\sum m_i$ and
$$
 H_i=\sum_{j=i\pm2}m_j(1-|q_j-q_i|^{-A})(q_j-q_i).
$$
The full acceleration is $T(c-q_i)-H_i$. Thus centrality is equivalent to $H_i=k(c-q_i)$ for a common scalar $k$. Indeed $\sum m_iH_i=0$ by cancellation of pairs, so even $H_i=b-kq_i$ suffices. Then $\lambda=T-k$ is positive by
$$
 \lambda\sum_i m_i |q_i-c|^2=\sum_{i<j}m_i m_j|q_i-q_j|^{2-A}.
$$

The diagonal parallelism equations $H_{i+2}-H_i\parallel q_{i+2}-q_i$ determine a unique normalized mass vector near the regular pentagon, even before requiring centrality. In the complementary order $v_j=q_{2j}$ put $E_j=v_{j+1}-v_j$, $\delta_j=1-|E_j|^{-A}$, $D_j=[E_j,E_{j+1}]$, with $[u,v]$ the oriented determinant. Denote masses in this order by $\mu_j$. Taking determinants along $E_j$ gives
$$
 \mu_{j+2}\delta_{j+1}D_j=\mu_{j-1}\delta_{j-1}D_{j-1},\qquad
 \mu_j\ \propto\ \frac{\delta_{j+2}}{D_jD_{j-2}} .
 \tag{2}
$$
The formula satisfies each equation by substitution. The ratios connect all indices since the step is three modulo five. At the regular pentagon all $\delta_j$ are positive and all $D_j$ have the same nonzero sign. The normalized formula is therefore positive, real analytic and equivariant under relabeling in a neighborhood, by uniqueness. At the regular pentagon all masses are equal. These are the two-term Laura–Andoyer equations used by [Deng and Hampton, equation (4)](https://arxiv.org/pdf/2112.06755).

## 2. The mirror section

Use the symmetric convex section
$$
 q_0=(-1/2,0),\quad q_1=(1/2,0),\quad q_2=(x,y),\quad
 q_3=(0,z),\quad q_4=(-x,y),
$$
$$
 \tfrac12<x<1,\qquad y=\sqrt{1-(x-\tfrac12)^2},\qquad
 w=\sqrt{1-x^2},\qquad z=y+w.
$$
This is type A4. The section has diagonal lengths
$$
 a=\sqrt{1+2x},\qquad b=\sqrt{1/4+z^2},\qquad d=2x ,
$$
all greater than one. The regular value is $x_*=p/2$, with $a=b=d=p$. Here and throughout this section the vertices are in strictly convex boundary order. For example the turn at $q_2$ has determinant $xy+(x-1/2)w>0$ and that at $q_3$ has determinant $2xw>0$. Conversely the boundary order and a reflection fixing $q_3$ give these coordinates for an A4 configuration, since $d>1$ and the apex is above the segment $q_2q_4$. All $D_j$ have the same nonzero sign by strict convexity. Thus (2) still applies and the masses respect the reflection. Up to scaling they are $(M,M,1,L,1)$.

Set $\alpha=1-a^{-A}$, $\beta=1-b^{-A}$, $\gamma=1-d^{-A}$ and $D=2xz/w$. Centrality is equivalent to the single equation
$$
 F(x,A)=1+D-\frac{(1+D)^2}{2D}\frac{\alpha}{\beta}
                  -2\frac{\gamma}{\alpha}=0 .
 \tag{3}
$$
The required masses are
$$
 M=\frac{\alpha}{\beta}\left(x+\frac{w}{2z}\right),
 \qquad L_*=\frac{\alpha}{\beta}\frac{y}{w}(2x-M).
 \tag{4}
$$
To check the equivalence write $H_0=(h,k_0)$, $H_2=(-u,v)$, $H_3=(0,j)$, so
$$
 2h=2\alpha(x+1/2)+L\beta,\quad k_0=\alpha y+L\beta z,\quad
 u=M\alpha(x+1/2)+2x\gamma,\quad v=-M\alpha y,\quad j=-2M\beta z .
$$
The reflected components supply $H_1,H_4$. Centrality requires and suffices for $k_0-j=2hz$, $k_0-v=2hy$, $u=2xh$. The first two give (4) and the third becomes $2xh-u=x\alpha F$ at those masses. At a root of (3), $\alpha/\beta<2D/(1+D)$ since $\gamma>0$. This implies $0<M=x(1+1/D)\alpha/\beta<2x$ and $L_*>0$. Thus every root gives genuine positive masses.

## 3. Exact expansion and the two local branches

Let $t=x-x_*$, $s=A/(p^A-1)$, $s_*=2/R$, and write $F=\sum_{n\ge1}f_n(A)t^n$, since the regular solution persists. We obtain
$$
 f_1=5(1-R)(s-s_*),\qquad
 f_2=q f_1+(-15+5R)(s-s_*)^2,\qquad q=4-2R/5 .
 \tag{5}
$$
The function $s$ decreases strictly with negative derivative on $A>0$, since $1-e^{-A\log p}<A\log p$. Its values at 3 and 4 straddle $s_*$. Hence $f_1'(A_c)>0$. The root bracket in (1) follows by comparing $A\log p$ to $\log(1+AR/2)$, using the rational series bound in the accompanying check.

A coordinate used below restricts on this section to
$$
 P=d^2-p b^2+a^2/p=P_1t+P_2t^2+O(t^3),\qquad
 P_1=5+5R,\quad P_2=10+2R.
$$
At $A=A_c$, putting $B=A_c-3$, direct expansion gives
$$
 \begin{aligned}
 f_3={}&-116+142R/5+(-78+26R)B+(-10+4R)B^2<0,\\
 J:={}& f_4-(q+2P_2/P_1) f_3\\
 ={}&(-2617+2281R)/60+(-3285+1741R)B/60\\
 &+(-187+91R)B^2/12+(-15+7R)B^3/12>0 .
 \end{aligned}
 \tag{6}
$$
Each coefficient of the first polynomial is negative and each coefficient of the second is positive.

For reproducibility, treat $s$ temporarily as an independent variable. For each $\ell=a,b,d$ substitute in the ratios in (3)
$$
 \frac{1-\ell^{-A}}{1-p^{-A}}=
 1-\frac{s}{A}\left((\ell^2/p^2)^{-A/2}-1\right).
$$
The coefficient of order $n\ge1$ in this normalized expression has degree at most $n-1$ in $A$, by the binomial expansion and cancellation of $A$. The constant is one. Products and inverses of these normalized series retain this degree bound, and the coefficient of order $n$ has degree at most $n$ in $s$. The same bounds hold for $f_n$. To expand a power $C=Y^\nu$ use $YC'=\nu Y'C$, or
$$
 C_n=\frac{\sum_{j=1}^n((\nu+1)j-n)Y_j C_{n-j}}{nY_0}.
$$
At $t=0$ the values of $y/w$ and $yw$ are $p$ and $R/4$. These rules suffice for (5)–(6) using arithmetic in $\mathbb Q(R)$. The companion `check.py` verifies the identities by interpolation on $A=3,4,5,6$, with $s=s_*$ in (6) and additionally $s=s_*\pm1$ in (5). It brackets (1) by bounding $\sqrt5$ by integer square root and using the first 52 terms of $2\sum_{j\ge0}r^{2j+1}/(2j+1)$ for $\log u$, $r=(u-1)/(u+1)>0$. The tail is at most $2r^{105}/(105(1-r^2))$.

Apply the analytic implicit function theorem to $F/t$, using the removable value at zero. All nearby nonregular solutions on the section lie on a single curve $A=A(t)$. Its first derivative vanishes by (5). Comparing coefficients through order three in $F/t$ and writing the result in $P$ gives
$$
 A=A_c-\frac{f_3}{f_1'P_1^2}P^2
        -\frac{J}{f_1'P_1^3}P^3+O(P^4),
 \tag{7}
$$
where all $f_n$ and $f_1'$ on the right are evaluated at $A_c$. Here $f_2'=qf_1'$ accounts for the mixed derivative in the cubic term. The quadratic coefficient is strictly positive and the cubic coefficient is nonzero. Hence there is one branch on each side of $x_*$ above $A_c$, and neither branch extends below it. The two shapes are distinct even without labels. A nonregular convex pentagon can have at most one reflection axis, as two axes would yield a nonidentity rotational symmetry of order five. The fixed vertex of the unique reflection therefore determines $d$ and hence $x$ intrinsically.

## 4. Exclusion of asymmetric branches

Here the masses are those of (2), normalized to sum to one on the full neighborhood. Work modulo isometries. Locally one can fix $q_0,q_1$ as above and keep $q_3$ above their line. The four remaining length constraints on six coordinates have full rank at the regular shape. Indeed a relation of their gradients would balance two nonparallel incident edge vectors at each free vertex. This forces all coefficients to vanish. We thus have a real analytic surface, with the dihedral group acting by relabeling followed by normalization.

Let $\omega=e^{2\pi i/5}$ and use the complex coordinate and residual
$$
 Z=\sum_{i=0}^4\omega^{2(i-3)}|q_{i+1}-q_{i-1}|^2,\qquad
 W_i=[q_{i+1}-q_i,H_{i+1}-H_i],\qquad
 U=\frac{1}{\mathrm i}\sum_{i=0}^4\omega^{2i}W_i ,
 \tag{8}
$$
where $\mathrm i^2=-1$. Every central configuration satisfies $U=0$. Under $q_i\mapsto q_{i+1}$ both $Z$ and $U$ acquire the factor $\omega^{-2}$. Under $q_i\mapsto q_{1-i}$ both are conjugated. Indeed in the latter case the normalizing isometry reverses orientation and $W_i\mapsto-W_{-i}$. On the mirror section $Z=P$, hence the differential of $Z$ is nonzero at the regular shape. Its image is invariant under a nontrivial rotation of order five, so is all of $\mathbb C$. The inverse function theorem makes $Z$ a local coordinate. We may shrink to a group-invariant neighborhood. The real axis corresponds to the mirror section by local injectivity and $P_1\ne0$. Its five dihedral images are exactly the lines $\mathrm{Im}Z^5=0$.

We verify that the residual $U$ restricted to this section equals $F$ times a nonvanishing real analytic factor. To compute the restriction use the masses of (2) rescaled to $(M,M,1,L,1)$ and the component notation of §2. The diagonal parallelisms imply
$$
 k_0-j=2hz,\qquad k_0-v=y(h+u)/(x+1/2).
$$
Thus $M$ still has the value in (4), but $L$ need not equal $L_*$. Put $\Delta=u-2xh$. Subtracting the equation for $L_*$ gives
$$
 \beta w(L-L_*)=\frac{y\Delta}{x+1/2},\qquad
 \left(1+\frac{xy}{w(x+1/2)}\right)\Delta=-x\alpha F .
$$
With these rescaled masses the two determinants on one side are
$$
 W_1=\frac{y\Delta}{x+1/2},\qquad
 W_2=-\left(\frac{xy}{x+1/2}+w\right)\Delta.
$$
The other two are their negatives and $W_0=0$. Thus (8) for the normalized masses gives
$$
 U=\frac{2}{2M+2+L}\left(\sin(4\pi/5)W_1+\sin(8\pi/5)W_2\right).
$$
The two coefficients of $\Delta$ inside the parentheses have the same strictly positive sign. This proves the claimed factorization.

Now regard $U$ as a real analytic function of $Z,\overline Z,A$. Equivariance restricts the monomials $Z^j\overline Z^k$ to $j-k\equiv1\pmod5$, with real coefficients by reflection. Through degree four this gives
$$
 U=u_1(A)Z+u_3(A)Z|Z|^2+u_4(A)\overline Z^4+O(|Z|^5).
 \tag{9}
$$
The factorization on the real axis and (5) give $u_1(A_c)=0$, $u_1'(A_c)\ne0$, and $u_1(A)\ne0$ at every other exponent. At each such other exponent the derivative in shape is invertible, proving isolation there. Substituting (7) and real $Z=P$ in $U/Z=0$ gives
$$
 u_4(A_c)=u_1'(A_c)\frac{J}{f_1'(A_c)P_1^3}\ne0.
$$
This is why the fourth-order calculation is needed.

For $Z=\rho e^{\mathrm i\theta}\ne0$ the imaginary part of $U/Z$ is
$$
 -u_4(A)\rho^3\sin(5\theta)+O(\rho^4|\sin(5\theta)|).
$$
To see uniformity even arbitrarily close to an axis, the remainder after taking the imaginary part vanishes on each axis by equivariance. Its angular derivative is $O(\rho^4)$ uniformly for $A$ in a small closed neighborhood of $A_c$ by analyticity of (9). The distance in angle to the nearest axis is at most $\pi|\sin(5\theta)|/10$. The claimed bound follows from the mean value theorem. Since $u_4$ stays away from zero, every sufficiently close solution lies on an axis. After relabeling, the section analysis in §3 therefore gives all solutions. Equation (2) restores the reflection of the masses as well.

## 5. Global lower bound and the large-exponent limits

At $x=1/2$ the continuous extension has $\gamma=0$, $\alpha<\beta$, $D>1$. Therefore $F>(D^2-1)/(2D)>0$. As $x\uparrow1$, $\beta\to0$ while $\alpha$ stays positive and $D\to\infty$, so $F\to-\infty$. For every $A>A_c$ the sign of $F_x(x_*,A)=f_1(A)$ is positive. There must be a zero strictly on each side of $x_*$. Positivity and distinctness were proved in §§2–3.

On every compact subinterval of $(1/2,1)$ the limit as $A\to\infty$ is
$$
 F_\infty=\frac{D^2-4D-1}{2D}
$$
with convergence also of the first derivative. Here $D$ increases strictly since $y^2/w^2=1+(x-1/4)/(1-x^2)$ increases. Thus the regular root is simple in the limit and all additional roots must approach the endpoints.

For a sequence of roots with $x\to1/2$ we have $\alpha,\beta\to1$ and $D\to D_0=1+2/\sqrt3$. Equation (3) implies $\gamma\to(D_0^2-1)/(4D_0)=1-1/\sqrt3$. Thus
$$
 A(x-1/2)\ \longrightarrow\ \tfrac14\log 3.
$$
For roots with $x\to1$, divide (3) by $D$. Then $\alpha,\gamma\to1$ and $\beta\to1/2$. Since $\log b=(\sqrt3/2)w+O(w^2)$, this gives
$$
 A\sqrt{1-x^2}\ \longrightarrow\ 2\log(2)/\sqrt3 .
$$

For uniqueness near each endpoint let $\varepsilon=1/A$. On the left set $x=1/2+\varepsilon v$. On the right set $w=\varepsilon v$ and $x=\sqrt{1-w^2}$. Near the respective positive limiting values of $v$, the left equation $F=0$ and right equation $F/D=0$ have smooth extensions to $\varepsilon=0$. Indeed $\ell^{-1/\varepsilon}$ extends by zero for $\varepsilon\le0$ if $\ell$ stays strictly above one, as all derivatives then decay exponentially up to polynomial factors in $1/\varepsilon$. For $\ell(0,v)=1$ the quotient $\log(\ell)/\varepsilon$ is analytic by removable division. Use $1/D=w/(2xz)$ in the right equation. The two limiting functions are
$$
 2(e^{-2v}-1/\sqrt3),\qquad
 1-\frac{1}{2(1-e^{-\sqrt3 v/2})}.
$$
Each has a simple root at the stated limit. The implicit function theorem gives exactly one root in each scaled neighborhood for sufficiently large $A$. A sequence of any further roots with unbounded $A$ would have a subsequence tending to an endpoint or staying in a compact interior subinterval. The scaled limits and interior simplicity exclude every case. This proves the large-exponent assertion. $\square$

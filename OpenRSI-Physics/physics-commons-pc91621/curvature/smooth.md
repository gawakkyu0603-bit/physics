# A fixed-unit curvature test for steering an arbitrary receiver

## Theorem

Consider [PC-91621](https://github.com/OpenRSI-Foundation/physics-commons/issues/15879), with all effects available in real Archimedean order-unit spaces.

Let $A$ be any nonclassical receiver, so that $A^*$ is not a vector lattice. Suppose $B$ is finite dimensional and its state space $K$ in affine coordinates is a convex body of constant width in dimension at least two, with $C^2$ boundary and everywhere positive principal curvatures. Then a normalized positive bilinear form of rank at most three and two binary measurements of total $1_B$ steer $A$. The width may be taken in any Euclidean coordinates after an affine isomorphism. Central symmetry is unnecessary.

More generally the same conclusion holds if the following two conditions hold. In the conditions, $K=S(B)$ is finite dimensional and effects are affine functions on $K$ with values in $[0,1]$. Evaluations are written in either order.

* **Crossing.** There are effects $e,f$ and positive functionals
$$
 y_0+y_1=y_2+y_3=\nu,\qquad \nu(1)=1,\qquad
 y_0(1-e)=y_1(e)=y_2(1-f)=y_3(f)=0 .
$$
For every nonzero $z\in B_+$ we have $\nu(z)>0$ and the point
$$
           \big(y_0(z),y_2(z)\big)/\nu(z)                         \tag{1}
$$
is not a corner of the unit square.
* **Curvature at the prescribed unit.** There are sequences of positive functionals $\rho,\sigma$, signed functionals $\eta$, and effects $E,F$ with
$$
 \rho,\sigma\ge\pm\eta,\qquad (\rho+\sigma)(1)=1,\qquad \eta(1)=0.
$$
Write $t=4\eta(F)$ and $D=\rho(1-E)+\sigma(E)$. Require
$$
             t>0,\quad t\longrightarrow0,\quad
             \limsup 4D/t^2\le1 .                                \tag{2}
$$

[Cao, #16106](https://github.com/gitchw/physics-commons-contributions/blob/4dec2cc3984589d2e5ebd0f03fb569eae4a77aa1/pc91621/proof.md), here called C, already proves the finite-dimensional pair theorem and several infinite-dimensional cases. We use C's crossing calculation. The averaging and exponential-curve arguments build on [Umekawa, Ono and Wen](https://arxiv.org/pdf/2612.45218), here called UOW, especially Lemmas 4.6, 5.10 and 5.25–5.27. The proof below derives the required one-sided statements directly from experiments with the prescribed measured unit. It uses a uniform separation of four faces on the receiver, obtained by a minimax argument in §5. The original question outside the stated hypotheses is left open.

## 1. Verification of the geometric hypotheses

First, any smooth strictly convex body of finite dimension at least two satisfies the crossing condition. Here smoothness means uniqueness of the supporting plane at each boundary point. We recall the center argument of C §5. Maximize over $\tau\in K$ the minimum of $\tau(e)$ over positive $e$ of norm one. This compact family of functions takes values in $[0,1]$. The maximum $\lambda$ is positive by an interior state and at most $1/2$ by considering any affine function of range $[0,1]$ and its complement. A maximizing center $\tau$ is interior, and $\tau\ge\lambda p$ for all $p\in K$.

The linear parts of the minimizing functions at $\tau$ have zero in their convex hull. Otherwise one could move a little in a direction increasing them strictly and uniformly, also increasing all sufficiently close functions. Compactness gives a strict gap on the rest. Hence a convex combination of these functions is constant. For each minimizer $e$, choose $p$ with $p(e)=1$. Then
$$
               \tau=\lambda p+(1-\lambda)q
$$
for a state $q$ with $q(e)=0$. The two endpoints are unique by strict convexity. There are two such minimizing functions with nonparallel linear parts. Indeed if all were parallel, the convex combination would require both opposite orientations. As both have range $[0,1]$, they are complementary and $\lambda=1/2$. In that case every affine function of range $[0,1]$ takes value $1/2$ at $\tau$ and is minimizing, giving nonparallel choices after all.

Take the two splits just found, for $e,f$, as the two decompositions of $\nu=\tau$. Their four endpoints are distinct by smoothness. A nonzero positive function can vanish at at most one of these endpoints by strict convexity. Each corner in (1) would require two zeros. This proves the crossing condition.

For constant width rescale the width to two. Let $h$ be the positively homogeneous support function of $K$, $n$ a unit vector, and
$$
          p(n)=\nabla h(n),\qquad m(n)=p(n)-n .
$$
Positive curvature and the inverse function theorem applied to the normal map give a $C^1$ inverse $p$, whose tangent differential is the inverse of the positive curvature operator. The identity $h(z)+h(-z)=2\|z\|$ gives $p(n)-p(-n)=2n$. Thus $m$ is even and its differential takes the tangent space $n^\perp$ into itself. There is a unit tangent vector $v$ at some $n$ for which $Dm(n)v=0$. In fact, if every such differential were invertible on the tangent space, the only possible extrema of $\langle m(n),u\rangle$ for any fixed unit $u$ would occur at $n=\pm u$. Evenness would make the maximum equal to the minimum for every $u$, making $m$ constant, a contradiction. Differentiating evenness gives $Dm(-n)v=0$ as well.

Consequently the tangent differentials $Dp(\pm n)$ both fix $v$. The boundary graphs at $m(n)\pm n$ over their common tangent direction $v$ have inward depths $a^2/2+o(a^2)$ at both displacements $\pm av$, by the second fundamental form. Taking the largest of the four depths gives $\gamma_a=a^2/2+o(a^2)$ such that all four points
$$
       z_{ij}=m(n)+i(1-\gamma_a)n+j a v,\qquad i,j\in\{+1,-1\},
$$
belong to $K$ for small $a>0$. The local interior is on the inward side of each graph. Write $+$ and $-$ for the two signs. Regard the four points as mass-one functionals and set
$$
 \rho=(z_{++}+z_{+-})/4,\quad
 \sigma=(z_{-+}+z_{--})/4,\quad
 \eta=(z_{++}-z_{+-})/4=(z_{-+}-z_{--})/4.
$$
Use $E,F$ obtained by rescaling the coordinates in directions $n,v$ respectively to range $[0,1]$. Since both widths are two, $t=a$, $D=\gamma_a/2$, and (2) follows.

More broadly, in a smooth strictly convex body it suffices to find two opposite support points $z_\pm$ in direction $n$ of width $W$, and a tangent vector $v\ne0$ with
$$
       z_\pm\mp\gamma_a (z_+-z_-)/2\ \pm' av\in K,\qquad
       \limsup_{a\downarrow0}2\gamma_a/a^2\le 1,                 \tag{3}
$$
where the last sign is independent, and an affine effect $F$ whose linear part takes value $1/2$ on $v$. Indeed use the same four-state construction, normalizing $E$ by the width $W$. This only requires local control at two ends of a chord and one global transverse effect.

## 2. A consequence of absence of steering

Suppose no positive form of rank at most three gives the required steering. We may work without normalizing masses. By UOW Lemma 4.6(ii) there are $H\in A^*_+$, $-H\le V\le H$, $\ell\in A$ and $\lambda>0$ such that
$$
 2F_\ell(H)-F_\ell(H+tV)-F_\ell(H-tV)\ge 2\lambda t^2
                    \quad (0\le t\le1),                       \tag{4}
$$
where $F_\ell(U)=\max_{-U\le Z\le U}Z(\ell)$.
Use the principal order ideal
$$
       \mathcal E=\{Z\in A^*:-CH\le Z\le CH\text{ for some }C\ge0\}
$$
with order unit $H$. It is Archimedean by evaluation on $A_+$. The restriction of $\ell$ is continuous in this order-unit norm. For any $\phi\in\mathcal E^*$ write
$$
 F_\phi(U)=\sup_{-U\le Z\le U}\phi(Z)
     =\min_{g\ge\pm\phi}g(U)\qquad (U\in\operatorname{int}\mathcal E_+).
$$
The second equality is the order-unit dual norm formula with unit $U$. The convex hull of the states and their negatives is weak-star compact with polar $[-U,U]$. This gives a decomposition into positive parts of minimal total mass, equivalently the indicated minimizing majorant. Changing the interior unit preserves continuity. These moduli are concave, positively homogeneous, monotone and continuous on the interior, the last fact by comparison with $(1\pm\epsilon)U$. Formula (4) continues to hold with the same intervals.

For interior $U$, $-U\le Z,W\le U$, put $a=(U+Z)/2$, $b=(U-Z)/2$. Following UOW Lemma 5.10 and C §5 use the four maps
$$
 z\longmapsto \rho(z)a+\sigma(z)b\pm\eta(z)W
$$
and the maps with $\rho,\sigma$ interchanged. All are positive by domination and have rank at most three. Every refining entry in $A^*$ belongs to $\mathcal E$, being dominated by the total. Take the four positive tables for $E,F$ of (2), interchange rows when swapping $\rho,\sigma$ and columns for the minus sign, and add the tables divided by two. The total is $U$, the difference of the two rows is $(1-2D)Z$, and the columns are $(U\pm tW)/2$. Applying $\phi$ to the row difference within each column and maximizing over $Z$ yields
$$
 F_\phi(U+tW)+F_\phi(U-tW)\ \ge\ 2(1-2D)F_\phi(U) .            \tag{5}
$$
We only need sufficiently small positive $t$ from (2).

For any positive $x,y$ with interior sum put $H_s=e^s x+e^{-s}y$. Then
$$
                G_\phi(s)=F_\phi(H_s)\quad\text{is convex}.   \tag{6}
$$
Indeed set $U=H_s$, $W=e^s x-e^{-s}y$, $h=\operatorname{arctanh}t$. Since $H_{s\pm h}=\cosh h\,(U\pm tW)$, (5) gives a centered second difference of $G_\phi$ bounded below by $-o(h^2)$ uniformly on compact intervals, using (2). This implies convexity even along a sequence of steps tending to zero. For example convolve with a nonnegative smooth compactly supported approximate identity. Each convolution has nonnegative second derivative by the same difference bound on compact sets. Then take the local uniform limit.

An immediate estimate will be useful. For $-U\le W\le U$, $0<t<1$ and any minimizing majorant $g$ for $F_\phi(U)$,
$$
 0\le g(U\pm tW)-F_\phi(U\pm tW)
       \le 2(1-\sqrt{1-t^2})F_\phi(U).                         \tag{7}
$$
Use (6) for the split $(U\pm W)/2$ and add the two nonnegative errors.

## 3. A sequence flat along an exponential curve

This is a short version of the rescaling in UOW Lemma 5.25. Choose $x+y=H$ positive with $\ell(x-y)=F_\ell(H)$, using weak-star compactness in $A^*$. For $0<\epsilon<1/2$ choose majorants $b_\pm\ge\pm\ell$ minimizing at $H\pm\epsilon V$ respectively, where each majorant dominates both signs of $\ell$. Write
$$
 b=(b_++b_-)/2,\qquad \delta=(b_+-b_-)/(2\epsilon).
$$
Then $b\pm\ell\ge\pm\epsilon\delta$ for either sign independently. Also
$$
 0\le b(H)-F_\ell(H)=O(\epsilon^2),\qquad \delta(V)\le-\lambda.
$$
For the first estimate apply (7) at $H\pm\epsilon V$ to return to $H$, with relative step at most $\epsilon/(1-\epsilon)$. The second follows from (4) since the two perturbed values sum to $2b(H)+2\epsilon^2\delta(V)$.

Now $(b-\ell)(x)+(b+\ell)(y)=O(\epsilon^2)$, and each term is nonnegative. For $R=\log(1/\epsilon)$ the majorants $(b-\ell)/\epsilon$ and $(b+\ell)/\epsilon$ give respectively
$$
 F_\delta(H_R)=O(1),\qquad F_\delta(H_{-R})=O(1).
$$
Also $F_\delta(H)\ge\lambda$. By convexity along the curve, division by $F_\delta(H)$ and passage along $\epsilon\downarrow0$ yield a sequence $\delta_n$ of norm one with
$$
              F_{\delta_n}(H_s)\longrightarrow1               \tag{8}
$$
for each fixed real $s$. Indeed a convex function bounded between zero and a fixed constant on $[-R,R]$ differs from its value at zero by $O(|s|/R)$ at each fixed $s$.

## 4. Dividing the supporting functional

Let $g_{n,s}$ minimize the majorant formula for $\delta_n$ at $H_s$ and write $g_n=g_{n,0}$. At each fixed $s$,
$$
     e^s g_{n,s}(x)\to1/2,\qquad e^{-s}g_{n,s}(y)\to1/2 .       \tag{9}
$$
The sum converges to one. Testing this same majorant at $H_{s\pm h}$ and using (8) bounds every limiting difference in absolute value by $(\cosh h-1)/\sinh h$ for $h>0$, hence by zero.

For $L>0$ fixed we claim
$$
  \sup_{0\le u\le H}
       \big(e^{-L} g_{n,-L}(u)-g_n(u)\big)\longrightarrow0 .   \tag{10}
$$
This is the one-sided comparison of UOW Lemma 5.26. Here is the verification. Replace $x$ by $x+\tau u$ in (6), with $\tau>0$ small. For fixed $s$, (7) gives, uniformly in $u$,
$$
 F_{\delta_n}(H_s+\tau e^s u)
   = F_{\delta_n}(H_s)+\tau e^s g_{n,s}(u)+O_s(\tau^2).
$$
The relative step is at most $\tau e^{s+|s|}$ and the original modulus is bounded for fixed $s$. Take $M>L$ and bound the perturbed value at $-L$ by the linear interpolation between $-M$ and zero. Use the lower expansion on the left and the majorant upper bounds on the right. By (8), first taking the upper limit in $n$ and then letting $\tau\downarrow0$ bounds the upper limit in (10) by
$$
 \frac LM\limsup_n e^{-M}g_{n,-M}(H)\le L/M .
$$
The inequality follows from $H_{-M}\ge e^{-M}H$. Let $M\to\infty$.

Choose $L=L_n\to\infty$ sufficiently slowly for (9) at $-L_n$ and (10) to hold to errors tending to zero. Set $p_n=e^{-L_n}g_{n,-L_n}$. There is $k_n\ge0$ of norm tending to zero with $P_n=g_n+k_n\ge p_n$. Indeed the mass of the positive part in a minimal mass decomposition of $p_n-g_n$ is exactly the supremum in (10), by translating the signed unit interval. Put $q_n=P_n-p_n$. These positive functionals satisfy
$$
 p_n(x), q_n(y)\longrightarrow1/2,\qquad
 p_n(y), q_n(x)\longrightarrow0,\qquad P_n\ge\pm\delta_n .    \tag{11}
$$

## 5. A transverse direction avoiding all four corners

There are $Y_n\in[-H,H]$ with $\delta_n(Y_n)\to1$ and a **fixed** $\kappa>0$ such that for all large $n$ and all states $g$ of $\mathcal E$,
$$
 \min(g(x),g(y))\le\kappa\quad\Longrightarrow\quad
                          |g(Y_n)|\le 7/8 .                   \tag{12}
$$
To prove this, choose $L>0$ large, then $\kappa>0$ small enough that
$$
          2(e^L\kappa+e^{-L})+(e^{2L}\kappa+e^{-2L})<1/16.
$$
Let $h_n>0$ tend to zero sufficiently slowly that (8) at $\pm L,\pm 2L$ holds to error $o(h_n)$. For any state $g$ with $g(x)\le\kappa$ and either sign $\xi\in\{-1,1\}$, apply (6) to $\delta_n-h_n\xi g$. The value at zero is at least twice the value at $L$ minus the value at $2L$. The modulus at $H_s$ changes by at most $h_n g(H_s)$ when the functional is changed in this way. Thus
$$
        F_{\delta_n-h_n\xi g}(H)\ge 1-h_n/16-o(h_n).
$$
If $g(y)\le\kappa$ use $-L,-2L$ instead.

For each of the four choices of face and sign, the corresponding set of states is weak-star compact convex. By affine minimax there exists one $Y\in[-H,H]$ for that choice satisfying
$$
           \delta_n(Y)-h_n\xi g(Y)>1-h_n/8
$$
for all the states in that set. Indeed the preceding bound gives for every such $g$ a $Y$ making this strict inequality true. Take a finite subcover in the state space and separate its compact convex vector of evaluations from the closed orthant where all fail. The nonnegative separating weights normalize to a convex combination of the finitely many $Y$'s. If the face neighborhood is empty simply take a near-maximizer. Each choice has $\delta_n(Y)\ge1-9h_n/8$ and the required signed values are at most $1/8$ since $\delta_n(Y)\le1$. Average the four choices. For any state and sign subject to (12), one term is at most $1/8$ and the others at most one. This proves (12).

## 6. A strictly positive crossing

Suppress $n$ and use the two lists
$$
 \begin{aligned}
  X_0=x,\quad X_1=y,\quad X_2=(H+Y_n)/2,\quad X_3=(H-Y_n)/2,\\
  a_0=q_n,\quad a_1=p_n,\quad
  a_2=(P_n-\delta_n)/2,\quad a_3=(P_n+\delta_n)/2 .
 \end{aligned}
$$
Both pairs in each list have the same sum, respectively $H$ and $P_n$. All entries are positive. We have $a_i(H)\to1/2$ and $a_i(X_i)\to0$. In fact (8) and $|\delta_n(H)|\le|\delta_n(x)|+|\delta_n(y)|$ imply $\delta_n(H)\to0$ by testing the individual terms with $g_{n,L}$ and $g_{n,-L}$ from (9) and then taking $L\to\infty$. Also $P_n(H)\to1$ and $\delta_n(Y_n)\to1$ imply $P_n(Y_n)\to0$ by positivity of $P_n\pm\delta_n$ on $H\pm Y_n$ and the preceding limit. The paired evaluations now follow from (11).

Use the fixed crossing data of §1 and form the positive map into $\mathcal E$ of C §3,
$$
 T(z)= y_2(z)(X_0-X_2)+y_0(z)X_2+y_1(z)X_1 .
$$
After division by $\nu(z)$ on a nonzero positive $z$, its affine dependence on the square coordinates (1) has corner values $X_0,X_2,X_3,X_1$ in order $11,10,01,00$. In fact there is $c>0$ independent of large $n$ with
$$
                         T(z)\ge c\,\nu(z)H\qquad(z\ge0).      \tag{13}
$$
By (12) at most one of the four evaluations $g(X_i)$ on any state $g$ is below $\min(\kappa,1/16)$. The square coordinates of positive $z$ with $\nu(z)=1$ form a compact set disjoint from the four corners, since $B$ is finite dimensional and $\nu$ is strictly positive. The usual four bilinear interpolation weights on this set sum to one and each is uniformly below one. Thus the scalar affine interpolation has a uniform positive lower bound. The state test gives (13). It remains valid when exchanging the index pairs $(0,1)$ and $(2,3)$ simultaneously in the two lists.

For a map $S:B\to\mathcal E$ test
$$
       W(S)=a_1(S(1))+(a_2-a_1)(S(e))+(a_3-a_1)(S(f)).
$$
If a positive table exists, its entries belong to $\mathcal E$ and this is the sum of the four evaluations by the corresponding $a_i$, hence nonnegative. The crossing identity of C §3 gives
$$
 W(T)=\big(a_1(X_2)-a_3(X_0)\big)\big(y_2(e)-y_0(f)\big)+o(1).
$$
Indeed the coefficient of $y_2(e)$ is $(a_2-a_1)(X_0-X_2)=a_1(X_2)-a_3(X_0)+o(1)$. If that scalar $y_2(e)$ is formally set equal to $y_0(f)$, the four outputs admit an algebraic table with entries proportional to the four $X_i$, with bounded coefficients, giving $o(1)$ by the paired evaluations. Exchanging the index pairs reverses the leading sign. Taking the better of the two choices gives $W(T)\le o(1)$.

On the other hand $W(z\mapsto\nu(z)H)\to1/2$ in either ordering. Consequently the map
$$
                    S(z)=T(z)-c\,\nu(z)H
$$
is positive by (13) and has $W(S)<0$ for a sufficiently large index. Its range is in the span of $x,y,Y_n$. The nonzero positive form $S(z)(u)$ on $A\times B$ may be normalized at the units. Both measurements already have the prescribed total. This contradicts the assumed absence of steering and proves the theorem.

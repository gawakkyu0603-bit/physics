# Binary steering from every finite polyhedral nonclassical system

**Theorem.** In [PC-91621](https://github.com/OpenRSI-Foundation/physics-commons/issues/15879), suppose the measured system $B$ has a finite-dimensional nonsimplex polytope as state space. Every nonclassical receiver $A$, of arbitrary dimension, can be steered by two ordinary binary measurements on $B$ with a normalized positive bilinear form of rank at most three.

[Cao, #16106](https://github.com/gitchw/physics-commons-contributions/blob/4dec2cc3984589d2e5ebd0f03fb569eae4a77aa1/pc91621/proof.md) already covers all finite pairs and several infinite-dimensional cases. Here neither a finite-dimensional face nor a retract is needed on the receiving side. The argument uses the disjoint-output construction and the adjacent-facet argument from the accompanying note on a disjointness test. The additional step is to optimize one coefficient in an order inequality after removing a common positive part. This removes the proximity assumption on the receiving states in the polyhedral application.

## 1. A one-sided order threshold

Put $V=A^*$. Positive elements are called disjoint if their only common positive lower bound is zero. There exist $X,Y,d\in V_+$ such that $X,d$ are disjoint, $d\le X+Y$, and
$$
                s_*=\inf\{s\ge0:\ d\le sX+tY
                                      \text{ for some }t\ge0\}>0.      \tag{1}
$$

By [Umekawa, Ono and Wen, Lemma 4.6(i)](https://arxiv.org/pdf/2612.45218#page=14), nonclassicality gives $\ell\in A$ and $0\le h\le H$ in $V$ with
$$
 F(h)+F(H-h)<F(H),\qquad F(k)=\max_{-k\le z\le k} z(\ell).
$$
The maxima exist by weak-star compactness of order intervals. On the principal ideal
$$
 I_H=\{z\in V:-CH\le z\le CH\text{ for some }C\ge0\}
$$
with order unit $H$, regard $\ell$ as the functional $z\mapsto z(\ell)$. This ideal is Archimedean by evaluation on $A_+$. Its signed unit interval is the original $[-H,H]$, so the functional has norm $F(H)$. Take positive functionals $a,b$ on this ideal with $\ell=a-b$ and $(a+b)(H)=F(H)$. This is the usual order-unit dual norm formula, obtained by separation from the weak-star compact convex hull of the states and their negatives. It applies without completeness. Thus $F(k)\le(a+b)(k)$ for $0\le k\le H$. Interchanging $h,H-h$ if necessary, assume $F(h)<(a+b)(h)$.

Take $x+y=H$ positive with $(x-y)(\ell)=F(H)$. Equality implies $b(x)=a(y)=0$. Choose $0\le c\le x,h$ maximizing $c(1_A)$, using weak-star compactness. Set
$$
                   X=x-c,\qquad Y=y,\qquad d=h-c .
$$
Then $X,d$ are disjoint by maximality of $c$, and $d\le X+Y$. Crucially $a(d)>0$. Otherwise $b(c)=0$ and $a(d)=0$ would give
$$
                F(h)\ge(c-d)(\ell)=(a+b)(h)
$$
since $c+d=h$, a contradiction. Applying $a$ to $d\le X+Y$ shows $a(X)\ge a(d)>0$. Any inequality in (1) gives $s\ge a(d)/a(X)$ because $a(Y)=0$. This proves (1).

## 2. A fixed-unit criterion

In any measured system suppose $p,r,q\in B_+^*$ and effects $e,f$ satisfy
$$
 p+r\ge q,\quad p(f)=r(e)=q(e)=q(f)=0,\qquad
             A_0+B_0<Q_0,                                             \tag{2}
$$
where $A_0=p(1-e)$, $B_0=r(1-f)$, $Q_0=q(1)$. Since $A_0/(Q_0-B_0)<1$ and $0<s_*\le1$, choose a feasible $s,t$ in (1) with
$$
                      \frac{A_0s}{Q_0-B_0}<s_* .
$$
No attainment of the infimum is required. Put $x'=sX$, $y'=tY$ and $H'=x'+y'$. Define
$$
                  T(z)=p(z)x'+r(z)d+q(z)(y'-d).
$$
For $z\ge0$ write $q(z)=c_1+c_2$ with $0\le c_1\le p(z)$ and $0\le c_2\le r(z)$. Then
$$
 T(z)=(p(z)-c_1)x'+(r(z)-c_2)d+c_1(H'-d)+c_2y'\ge0.
$$
The two outputs $T(e)=p(e)x'$ and $T(f)=r(f)d$ are disjoint. In a joint positive table the cell common to those outcomes would vanish, forcing positivity of the opposite cell
$$
        T(1)-T(e)-T(f)= A_0 s X+Q_0tY-(Q_0-B_0)d .
$$
Dividing by $Q_0-B_0$ contradicts (1) by the choice of $s$. Thus the positive form $T(z)(u)$ on $A\times B$ is nonzero and has rank at most three. Divide by $T(1_B)(1_A)>0$ to normalize. Both pairs of effects already have total $1_B$.

## 3. Adjacent facets give (2)

For completeness we include the geometric step from the disjointness test. Let $K=S(B)$ be a finite-dimensional nonsimplex polytope. Affine functions on $K$ are the elements of $B$ by finite-dimensional duality. Choose two adjacent facets $F,G$ with nonnegative affine functions $e,f$ vanishing exactly on the respective facets, each of maximum one, and a point $z\in K$ with $e(z)+f(z)>1$.

Such a choice exists. Otherwise for any facet $F$, a point maximizing its function belongs to every adjacent facet. The polytope is then the pyramid over $F$ with that apex. Indeed each facet of $F$ is a ridge lying also in a neighboring facet of $K$. The hyperplanes through these ridges and the apex give precisely the lateral facet hyperplanes of the pyramid. Their supporting half-spaces and the base half-space contain $K$ and cut out the pyramid. If this holds for every facet, every facet omits just one vertex. A lateral facet over a facet of $F$ then shows that each facet of $F$ also omits just one of its vertices. Induction down to a segment proves that $K$ is a simplex, a contradiction.

Fix $q_0$ in the relative interior of the ridge $F\cap G$. Take $p_0\in G\setminus F$ and $r_0\in F\setminus G$ tending to $q_0$ along segments. Put
$$
   s_1=e(z)/e(p_0),\quad t_1=f(z)/f(r_0),\quad
   p=s_1p_0,\quad r=t_1r_0,\quad q=p+r-z .
$$
Both multipliers tend to infinity. The mass-one vector $q/(s_1+t_1-1)$ belongs to the affine hull of the ridge because the two independent equations $e=f=0$ hold there. It tends to $q_0$, so for sufficiently close choices it lies in the ridge itself. Thus $q\ge0$ and $p+r-q=z\ge0$. The four zeros in (2) hold and
$$
             Q_0-A_0-B_0=e(z)+f(z)-1>0 .
$$
Choose one such finite triple before applying §2. There is no need for uniform bounds on its masses. This proves the theorem. The general nonpolyhedral measured case is not settled by this criterion.

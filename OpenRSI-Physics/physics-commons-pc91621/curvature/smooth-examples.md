# Three applications of the fixed-unit curvature criterion

This supplement uses the notation and the proof in smooth.md. It covers a smooth example outside the affine constant-width class, the infinite-dimensional state space with a uniform obstruction to finite-dimensional transfer from rigid.md, and all finite-dimensional centrally symmetric nonclassical measured systems.

## 1. A planar body of nonconstant width

In angle coordinates take the support function
$$
 h(\theta)=1+c\sin(3\theta)+b\sin^4(2\theta),\qquad c=1/64,
                \qquad b=0\ \text{or}\ 1/64 .
$$
The sum $h+h''$ is positive. Indeed the odd term contributes at worst $-8c$, and for $g=\sin^4(2\theta)=(3-4\cos(4\theta)+\cos(8\theta))/8$ one has $|g''|\le16$. This defines a smooth strictly convex body. To see the support formula directly, put $n=(\cos\theta,\sin\theta)$ and $p=h n+h'n'$. Its derivative is $(h+h'')n'$, so the maximum projection of the curve in any unit direction occurs uniquely at the corresponding normal. Take the convex hull. The odd term excludes central symmetry, since the odd part for a centrally symmetric body would be linear in $n$. For $b>0$ the width $2(1+b g)$ is nonconstant with fourfold rotational symmetry. An affine image of a constant-width body has squared width quadratic in the direction, and fourfold symmetry would force such a quadratic to be constant on the unit circle.

The horizontal and vertical diameters have endpoints $(\pm1,3c)$ and $(0,-c\pm1)$, respectively, and meet at $(0,3c)$. The corresponding effects are $E=(1+x)/2$ and $F=(1+c+y)/2$. The crossing uses horizontal weights $1/2,1/2$ and vertical weights $1/2+2c,1/2-2c$.

For $0<a\le1/8$ put $\gamma=a^2/2+a^3$. The four points
$$
                 (i(1-\gamma),3c+ja),\qquad i,j=\pm1,
$$
belong to both bodies. In fact the support inequalities reduce, with $s=|\sin\theta|$, to the sufficient bound
$$
        1-(1-\gamma)\sqrt{1-s^2}\ \ge\ as+4c s^3 .
$$
Using $\sqrt{1-s^2}\le1-s^2/2$ it suffices that
$$
       (s-a)^2/2+a^3\ge 4c s^3+\gamma s^2/2 .
$$
For $s\le2a$ the right hand side is at most $a^3/2+2\gamma a^2\le a^3$. For $s\ge2a$ it is at most $s^2/8$, bounded by the first term on the left. Thus the four-state test of smooth.md gives $t=a$ and $4D/t^2=1+2a$. This includes an explicit example beyond affine constant width.

## 2. A measured space with no uniform finite-dimensional approximation

For the general criterion of smooth.md one may allow arbitrary dimension of $B$ if $\nu(z)>0$ for nonzero $z\ge0$ and the **closure** of the coordinate set (1) avoids the four corners. Indeed the proof in §§2–6 uses finite dimensionality of $B$ only for this compact separation. The closure is a compact subset of the square and gives the identical bound (13). Both rank-three constructions and the test of the four entries use only the specified effects and positive functionals.

We apply this observation to the state space in rigid.md §§1–2 (SHA-256 0436D729248D77E9FBD3662DF056E919E92B2805A10BE67DA1FA6BDFE4904DD5). Here is the notation needed for the calculation. In the Hilbert direct sum of four copies of real $\ell^2$, the support function on the unit sphere is $1+F(u)$ with
$$
 S(u)=\langle u,|u|\rangle,\qquad
 F(u)=\alpha S(u)+\beta S(u)\langle u,Lu\rangle
                      +\beta S(u)^3\langle u,Mu\rangle ,
 \qquad \alpha=2^{-6},\quad \beta=2^{-18}.
$$
The absolute value is coordinatewise. On the first block $Lu=u/4$ and $Mu$ is perpendicular to that block. The body contains the ball of radius $31/32$, has constant width two and has support point
$$
 p(u)=u+\nabla F(u)+(F(u)-\langle\nabla F(u),u\rangle)u.
$$
We use the support inequality established in rigid.md §2,
$$
          h(z)-\langle p(u),z\rangle\ge (27/32)(1-\langle u,z\rangle)
                             \qquad(\|z\|=\|u\|=1).             \tag{A}
$$
In particular a ball of radius $R=27/32$ centered at $p(u)-Ru$ lies inside the body.

Use four coordinates in the first block, with all others zero, and put
$$
 n=(1,1,-1,-1)/2,\quad w=(1,-1,1,-1)/2,\quad
 v=(1,1,1,1)/2,\quad c=\alpha+\beta/4,\quad m=2c v .
$$
They give orthonormal directions $n,w,v$. The four points $p(\pm n)=m\pm n$ and $p(\pm w)=m\pm w$ follow by $S=0$ and equal coordinate absolute values. Take $y_0,y_1$ to be the two states on the first diameter, each weighted by $1/2$, and $y_2,y_3$ likewise on the second. The common state $\nu$ corresponds to $m$. Use the affine coordinates in directions $n,w$ normalized to range $[0,1]$ as $e,f$.

To see uniform separation, take a nonzero positive measured element $(a,z)$, acting by $a+\langle z,\cdot\rangle$. Then $a\ge(31/32)\|z\|$ and $\|m\|<1/16$, so $\nu$ is strictly positive. After normalizing $\nu(a,z)=1$ we have $\|z\|\le32/29$. The two square coordinates are
$$
      (1+\langle n,z\rangle)/2,\qquad (1+\langle w,z\rangle)/2.
$$
Since $(32/29)^2<2$, orthogonality excludes all corners even in the closure.

For the curvature condition, write $u=(i n+\tau v)/\sqrt{1+\tau^2}$ with $i=\pm1$ and $|\tau|<1$. Then
$$
       |u|=(v+i\tau n)/\sqrt{1+\tau^2},\qquad S(u)=2\tau/(1+\tau^2).
$$
The support point simplifies to
$$
 p(u)=u+2c|u|-c S(u)u+2\beta S(u)^3 Mu
     =m+i(1-\tau^2/2)n+(\tau-3c\tau^2)v+O(|\tau|^3)
$$
in Hilbert norm. This expansion only follows those four coordinates in the first block and needs no second derivative of the coordinate absolute value on the whole Hilbert space. Set $\tau=ja+3c a^2$, $j=\pm1$, for small positive $a$. With $\gamma_a=a^2/2+a^{5/2}$ and
$$
                z_{ij}=m+i(1-\gamma_a)n+j a v ,
$$
we obtain $z_{ij}-p(u)=-i a^{5/2}n+O(a^3)$. Its inner product with $u$ is $-a^{5/2}+O(a^3)$ and its squared norm is $O(a^5)$. Thus $\|z_{ij}-(p(u)-Ru)\|^2\le R^2$ for all sufficiently small $a$. By (A) all four points belong to the body. Take $E,F$ given by normalized affine coordinates in directions $n,v$. As both widths are two, the four-state construction gives $t=a$ and $4D/t^2=1+2\sqrt a\to1$.

It follows that this infinite-dimensional measured system steers **every** nonclassical receiver using two binary measurements of the given unit and a state of rank at most three. In particular the uniform obstruction to finite-dimensional transfer in rigid.md coexists with this steering conclusion. The curvature argument uses the chosen measurements only. It imposes no approximation of the whole effect interval.

## 3. All finite-dimensional centrally symmetric measured systems

Let $K$ be a centrally symmetric state body of finite affine dimension at least two. Translate the center to zero and give the ambient translation space the norm with unit ball $K$. No smoothness assumption is needed.

For the crossing condition choose a point $p$ of contact with a largest origin-centered Euclidean ball contained in $K$, in any auxiliary Euclidean coordinates. There is a unique norming linear functional $l$ at $p$, since any supporting plane there also supports the ball. Choose $q$ of norm one in $\ker l$ and a norming functional $j$ at $q$. Use the states $p,-p$ and $q,-q$ in two equal-weight decompositions of zero, with effects $(1+l)/2,(1+j)/2$. The center is interior. A corner in (1) would require a nonzero positive affine function to vanish at one of $\pm p$ and one of $\pm q$. Its zero plane at $\pm p$ is determined by $l$ and contains neither $\pm q$, which excludes every corner.

For $0<t<1$, the [Day–Nordlander inequality, Nordlander's theorem on p. 15](https://archive.ymsc.tsinghua.edu.cn/pacm_download/116/6956-11512_2007_Article_BF02591317.pdf#page=1) and compactness give unit vectors $x,y$ with
$$
          \|x-y\|=2t,\qquad \|(x+y)/2\|\ge\sqrt{1-t^2}.
$$
Take the four states in the order $z_{++},z_{+-},z_{-+},z_{--}$ to be $x,y,-y,-x$. Form $\rho,\sigma,\eta$ as in smooth.md §1. For $E,F$ take one plus the respective norming functionals of $x+y,x-y$, divided by two. Then $4\eta(F)=t$ and
$$
      4D/t^2=2\big(1-\|(x+y)/2\|\big)/t^2
            \le 2/(1+\sqrt{1-t^2})\longrightarrow1 .
$$
The fixed-unit criterion therefore applies to every nonclassical receiver. The infinite-dimensional centrally symmetric measured case with arbitrary receiver is already covered by [Cao, §6.2](https://github.com/gitchw/physics-commons-contributions/blob/4dec2cc3984589d2e5ebd0f03fb569eae4a77aa1/pc91621/proof.md), by a different argument.

# A measured state space with a uniform obstruction to finite-dimensional approximation

## Theorem

There is a nonclassical real Archimedean order-unit space $B$ with state space $K$ and a state dominating every state times $1/3$, having all the following properties.

1. The mass-zero subspace of $B^*$ with the base norm is a separable infinite-dimensional Hilbert space.
2. The state space is not centrally symmetric, and the orbit of the unit under linear order automorphisms is not dense in the interior of $B_+$.
3. There is a constant $\eta>0$ such that for **every** finite-dimensional subspace $U\subset B^*$ of dimension at least three with generating induced cone, some mass-zero $z\in U$ satisfies
$$
              \|z\|_{\rm base,U}>(1+\eta)\|z\|_{B^*}.
$$
The intrinsic base norm uses the same mass functional as the ambient norm.

Thus the bounded-asymmetry steering result for [PC-91621](https://github.com/OpenRSI-Foundation/physics-commons/issues/15879) applies to this measured system and any finite-dimensional nonclassical receiver. All three measured hypotheses in [Cao, #16106, §§6.1–6.3](https://github.com/gitchw/physics-commons-contributions/blob/4dec2cc3984589d2e5ebd0f03fb569eae4a77aa1/pc91621/proof.md) fail. The gap in (3) persists when the dimensions of trial subspaces are allowed to increase. Section 6 spells out the scope of this obstruction.

## 1. Two self-adjoint operators

Take $H=H_0^{\oplus 4}$, where $H_0=\ell^2(\mathbb N_0;\mathbb R)$. Define two isometries on $H_0$ by $T_j e_i=e_{2i+j}$ for $j=0,1$, with orthogonal ranges. On $H$ put
$$
  L=\tfrac14\operatorname{diag}(I,2I,3I,4I),\qquad
  M=\tfrac13\begin{pmatrix}
  0&I&I&I\\ I&0&T_0&T_1\\ I&T_0^*&0&0\\ I&T_1^*&0&0
  \end{pmatrix}.
$$
Both are self-adjoint contractions, by the row and column sum bound for the matrix of block norms. The unital real algebra they generate contains $R_j=\operatorname{diag}(T_j,T_j,T_j,T_j)$. Indeed the four coordinate projections are polynomials in $L$. The first row and column of $3M$ then give all scalar matrix units by multiplication. Its blocks $(2,3)$ and $(2,4)$ can therefore be copied to every diagonal position.

There is no sequence of nonzero finite-rank orthogonal projections $P_n$ for which
$$
  \|(I-P_n)LP_n\|+\|(I-P_n)MP_n\|\longrightarrow0.             \tag{1}
$$
The vanishing condition passes to sums and products by inserting $P_n+(I-P_n)$, hence to each $R_j$. On $V_n=P_nH$ write $A_{jn}=P_nR_j|_{V_n}$. Since $R_i^*R_j=\delta_{ij}I$, we would get $\|A_{in}^*A_{jn}-\delta_{ij}I_{V_n}\|\to0$. Each $A_{jn}$ eventually has least singular value at least $1/2$, and so does its adjoint in finite dimensions. The product $A_{0n}^*A_{1n}$ cannot even have norm less than $1/4$.

## 2. Construction of $K$

Use the coordinate lattice on $H$, writing $|x|$ for the coordinatewise absolute value. For $x\in H$ set
$$
 \begin{aligned}
 S(x)&=\langle x,|x|\rangle,\quad l(x)=\langle x,Lx\rangle,\quad
 j(x)=\langle x,Mx\rangle,\\
 F(x)&=\alpha S(x)+\beta S(x)l(x)+\beta S(x)^3j(x),\qquad
       \alpha=2^{-6},\quad \beta=2^{-18},\\
 d(x)&=\nabla F(x)=2p(x)|x|+2\beta S(x)Lx+2\beta S(x)^3Mx,\\
 p(x)&=\alpha+\beta l(x)+3\beta S(x)^2 j(x).
 \end{aligned}                                                \tag{2}
$$
Here $S$ is continuously differentiable with gradient $2|x|$ because the scalar derivative of $s|s|$ has Lipschitz constant two, and the scalar remainder bounds sum to the squared norm of an increment. On the unit ball $p\ge\alpha-4\beta>0$. The quantities $|F|,\|d\|,\operatorname{Lip}(d)$ on this ball are bounded, respectively, by
$$
       \alpha+2\beta<1/32,\quad
       2\alpha+12\beta<1/16,\quad
       2\alpha+68\beta<1/16 .
$$
Indeed each factor $S,l,j$ has absolute value at most one and gradient of norm and Lipschitz constant at most two. A product of $k$ such factors has gradient of norm at most $2k$ and Lipschitz constant at most $2k+4k(k-1)$.

Define
$$
 h(0)=0,\qquad h(z)=\|z\|(1+F(z/\|z\|))\quad(z\ne0),\qquad
 K=\{x:\langle x,z\rangle\le h(z)\text{ for all }z\in H\}.
$$
At a unit vector $u$ put $m(u)=d(u)+(F(u)-\langle d(u),u\rangle)u$. The gradient of $h$ at every positive multiple of $u$ is $u+m(u)$. For unit $u,v$ set $s=1-\langle u,v\rangle=\|u-v\|^2/2$. Then
$$
 h(v)-\langle u+m(u),v\rangle
 =s(1+F(u)-\langle d(u),u\rangle)+F(v)-F(u)-\langle d(u),v-u\rangle
 \ \ge\ (1-1/32-1/16-1/16)s .
$$
Thus $u+m(u)\in K$ and attains $h(u)$, proving that $h$ is the support function. Differentiability makes the maximizer unique. Since $F$ is odd, $m$ is even, and $-u+m(u)$ uniquely minimizes the same functional. Hence
$$
                  K-K=2\overline{\mathbb B}_H.                  \tag{3}
$$
Indeed all widths are two and the extremizers realize every boundary difference. Also $K$ is weakly compact, containing the ball of radius $31/32$ and contained in that of radius $33/32$.

Use $B=\mathbb R\oplus H$, with unit $(1,0)$ and order $(b,z)\ge0$ if $b+\langle z,x\rangle\ge0$ for all $x\in K$. These ball bounds give an equivalent product norm, a closed proper cone and an interior unit. By separation, the positive dual cone consists of the pairs $(t,tx)$ with $t\ge0,x\in K$. Thus $S(B)$ identifies with $K$ and the state $(1,0)\in B^*$ dominates $(1,x)/3$ since $-x/2\in K$. All boundary points are extreme by support at boundary points of convex bodies and uniqueness of maximizers. Two different lines through zero give decompositions of the state $(1,0)$ along two disjoint pairs of extreme rays. A common positive refinement would have every entry on two distinct rays, which is impossible. The Riesz decomposition property therefore excludes lattice order on $B^*$.

## 3. Nearly maximal chords

We first prove the geometric statement that for some $0<\rho<1$, **every** affine finite-dimensional plane $t+V$ with $\dim V\ge2$ meeting $K$ has a unit direction in $V$ along which its section of $K$ contains no chord of length at least $2\rho$.

Suppose otherwise. There are subspaces $V_n$ of finite dimensions at least two, $t_n\in K$, and $\rho_n\uparrow1$ such that $K\cap(t_n+V_n)$ contains in every unit direction $u\in V_n$ a chord of length $2r$ with $r\ge\rho_n$. Let $P_n$ be the orthogonal projections onto $V_n$ and $Q_n=I-P_n$. We claim
$$
       \sup_{\|u\|=1,\ u\in V_n}\|Q_n(d(u)-t_n)\|\longrightarrow0 .       \tag{4}
$$
Indeed, writing the chord endpoints as $x\pm ru$ and using $m(u)\pm u\in K$, (3) gives $\|x-m(u)\pm(1+r)u\|\le2$. Averaging the squares gives $\|x-m(u)\|^2\le4-(1+r)^2\le4(1-\rho_n)$. Now $x\in t_n+V_n$, and $m(u)-d(u)$ is parallel to $u$. This proves (4).

## 4. A rigidity argument on two-planes

Fix a free ultrafilter on the positive integers, writing $\lim_{\mathcal U}$ for scalar limits along it. Use the space of bounded sequences in $H$ modulo sequences whose norms have ultralimit zero, with inner product given by the ultralimit of inner products. All the following calculations use bounded sequences and this inner product. Coordinate absolute value descends to the quotient by its Lipschitz bound. The operators $L,M$ act termwise, and $P,Q$ denote the orthogonal projections induced by $P_n,Q_n$. Put $V=\operatorname{ran}P$, $t=[t_n]$. There are at least two orthogonal unit vectors in $V$ by choosing them termwise. Every unit $u\in V$ has representatives with $u_n\in V_n$ and $\|u_n\|=1$, by projecting and normalizing, replacing any zero terms arbitrarily. Equation (4) thus gives
$$
                   Qd(u)=Qt\qquad(u\in V,\ \|u\|=1),          \tag{5}
$$
where (2) is evaluated in this inner product space. The gradient formula for $S$ remains valid by the same uniform Taylor remainder estimate.

We show $|x|\in V$ for each unit $x\in V$. First, (2) and (5) show that on the unit sphere of $V$
$$
 Q|u|=\frac{Qt-2\beta S(u)QLu-2\beta S(u)^3 QMu}{2p(u)}.       \tag{6}
$$
The denominator is bounded away from zero. By positive homogeneity of the absolute value, $u\mapsto Q|u|$ is continuously differentiable on $V\setminus\{0\}$. In particular for nonzero $u\in V$ and $s\downarrow0$,
$$
 QD_s(u,x)\longrightarrow0,\qquad
 D_s(u,x)=\frac{|u+sx|+|u-sx|-2|u|}{2s}
               =(|x|-|u|/s)_+.                              \tag{7}
$$
The last identity holds termwise, with positive part $f_+=(f+|f|)/2$.

Choose $y\in V$ orthonormal to $x$ and take representatives $x_n,y_n$ orthonormal termwise by Gram–Schmidt. For each coordinate $i$ write $(x_{n,i},y_{n,i})=b_{n,i}\omega_{n,i}$ with $b_{n,i}\ge0$, $\omega_{n,i}\in\mathbb S^1$ arbitrary when $b_{n,i}=0$. The map
$$
        J f=\big[(b_{n,i} f(\omega_{n,i}))_i\big]
        \qquad(f\in C(\mathbb S^1;\mathbb R))
$$
preserves absolute values and sends $\omega_1,\omega_2$ to $x,y$. There is a positive measure $\mu$ of mass two such that $\|Jf\|^2=\int f^2\,d\mu$. Indeed apply the representation theorem for positive functionals to $g\mapsto\lim_{\mathcal U}\sum_i b_{n,i}^2g(\omega_{n,i})$. By (6), all $Q|a x+b y|$ belong to the space
$$
             \operatorname{span}(Qt,QLx,QLy,QMx,QMy)           \tag{8}
$$
of dimension at most five.

If the support of $\mu$ consists of finitely many directions modulo sign, fix one such pair of antipodes and take $u=a x+b y$ with $(a,b)$ unit perpendicular to that pair. Then $D_s(u,x)$ equals, for all sufficiently small $s$, the image under $J$ of $|\omega_1|$ restricted to that pair on the support. One can extend the finitely many function values continuously to the circle, and functions agreeing on the support have identical images. Thus each such restriction has image in $V$ by (7). Summing proves $|x|\in V$.

Otherwise fix $\varepsilon>0$. Choose six points in the support, distinct modulo sign, and pairwise disjoint sign-invariant open neighborhoods of their directions in the ambient circle with total measure less than $\varepsilon$. This is possible by picking directions with sufficiently small combined atomic masses at both signs and then shrinking neighborhoods. Only one sign need belong to the support. In each neighborhood choose a nonzero even tent function of the form
$$
             f(\omega)=\big(|a\cdot\omega|-C |b\cdot\omega|\big)_+ ,
$$
where $a$ is the chosen unit direction, $b$ a perpendicular unit vector, and $C$ large. It is positive at $a$ and supported in the neighborhood. It is a linear combination of absolute values of linear forms by
$$
        (|A|-|B|)_+=\tfrac12(|A+B|+|A-B|)-|B|.
$$
The six $Jf$ are nonzero and mutually orthogonal. Their $Q$ projections all lie in (8), so a nonzero combination $u=Jg$ lies in $V$. For every $s>0$ the identity (7) and the support of $g$ give
$$
          \||x|-D_s(u,x)\|^2
              =\int\min\{|\omega_1|,|g(\omega)|/s\}^2\,d\mu
              \le\varepsilon .
$$
Let $s\downarrow0$ in (7) to obtain $\|Q|x|\|\le\sqrt\varepsilon$. Thus $Q|x|=0$ also in this case.

## 5. Contradiction and the remaining properties

The subspace $V$ is closed under absolute value, hence spanned by its nonnegative elements via positive and negative parts. On unit nonnegative elements $S=1$, and on their negatives $S=-1$. The unit sphere of $V$ is path connected, so $S$ also takes value zero. Equation (5) at such a point gives $Qt=0$. At nonnegative unit points it gives $Q(L+M)u=0$, hence $Q(L+M)|_V=0$ by linearity. Now (5) implies
$$
                  (S(u)^3-S(u))QMu=0
$$
on the sphere. The scalar is nonzero on a nonempty relatively open subset, which spans $V$. Thus $QM|_V=QL|_V=0$. Taking termwise unit vectors nearly attaining the operator norms shows that the left side of (1) has ultralimit zero, hence tends to zero along a subsequence. This contradicts §1 and proves the geometric statement in §3.

For a mass-zero vector $(0,u)$ of unit Hilbert length, a positive difference representation has equal masses on both terms, and their sum is at least one with equality possible by (3). Thus the dual norm on mass zero is the Hilbert norm, using the base norm formula (equivalently the dual unit ball is the weak-star compact convex hull of the states and their negatives by separation). In a finite-dimensional subspace $U$ as in the theorem, the mass-one affine space is $t+V$ for some $t\in K$ and $\dim V\ge2$. The intrinsic base norm of $(0,u)$ equals two divided by the maximal chord length of $K\cap(t+V)$ parallel to $u$, by the same two-mass calculation. The maximum is attained by compactness. The geometric statement therefore gives (3) of the theorem with $\eta=1/\rho-1$. Central symmetry would by (3) of §2 make $K$ a translated Hilbert ball, violating the chord conclusion.

It remains to exclude a dense unit orbit. For interior $b=(b_0,b_H)$ let $W_b(z)$ be the width of the mass-$b$-one dual base in direction $(0,z)$. It equals the maximum minus minimum on $K$ of
$$
                 \frac{\langle z,x\rangle}{b_0+\langle b_H,x\rangle}.
$$
It varies continuously in $b$, since denominators are locally uniformly positive. For $b=D\mathbf1$ with $D$ an order automorphism the base equals $(D^{-1})^*S(B)$, so (3) of §2 gives $W_b(z)^2=4\|\operatorname{pr}_H D^{-1}(0,z)\|^2$. A dense orbit would make these squared widths quadratic on every fixed two-plane for every interior $b$ by pointwise limits. Such limits preserve quadratic forms by evaluation on two basis vectors and their sum.

Use any three distinct coordinate vectors $e_1,e_2,e_3$ of $H$. Put $w=(e_1+e_2)/\sqrt2$, $v=(e_1-e_2)/\sqrt2$, $u=v\cos\theta+e_3\sin\theta$. At $b=(1,s w)$ the derivative at zero is
$$
        \left.\frac{d}{ds}W_{(1,s w)}(u)^2\right|_{s=0}
               =-8\langle w,m(u)\rangle=-8\langle w,d(u)\rangle .
$$
Indeed the unique extremizers at zero are $m(u)\pm u$. Weak compactness and uniqueness force perturbed extremizers to converge weakly to the corresponding points, and difference quotients are squeezed using old and new extremizers. Both denominator derivatives are $\langle w,m(u)\rangle$ since $w\perp u$. In (2) the first term of $\langle w,d(u)\rangle$ equals $2p(u)|\cos\theta|$ with a strictly positive continuously differentiable coefficient. The other terms are continuously differentiable. The resulting corner at $\pi/2$ contradicts smoothness on the circle of a pointwise limit of quadratic difference quotients.

## 6. Scope of the obstruction

Even a finite-dimensional compact convex body $C$ of arbitrary dimension at least two cannot be transferred into $K$ by an affine map while preserving the whole signed observable interval up to arbitrarily small uniform error. More precisely, suppose an affine map $A:C\to K$ allows every affine function $f:C\to[-1,1]$ to be approximated within $\varepsilon$ by $g\circ A$ with $g:K\to[-1,1]$ affine. Use the norm with unit ball $(C-C)/2$ on the translation space of $C$. For each unit $u$ write $2u=x-y$ with $x,y\in C$, and use a norming functional centered to give $f(x)=1$, $f(y)=-1$. By (3) of §2 the linear part of $g$ has Hilbert norm at most one. Thus the linear part of $A$ sends every unit $u$ to a vector of length at least $1-\varepsilon$. For $\varepsilon<1-\rho$ it is injective and its image section contains chords of length greater than $2\rho$ in every direction, contrary to §3. This also excludes approximate affine retractions converging uniformly to the identity on $C$ in that norm.

The obstruction concerns simultaneous approximation of the full signed interval. It does not exclude lifting selected effects, other steering constructions, or finite approximations with weaker convergence. The proof is qualitative and supplies no explicit numerical value for $\eta$.

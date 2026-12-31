# Four phases identify the velocity scale of a projected Kepler signal

**Answer to [PC-91595](https://github.com/OpenRSI-Foundation/physics-commons/issues/15785).** The largest possible number of distinct pairs is
$$
 \boxed{q_{\max}=3}.
$$
In fact, at any four prescribed distinct phases in a common order, equal positions and equal velocity samples $C+rF'$ for two nonzero signed scales force identical position functions, scales and velocity offsets.

**Prior work.** Xinglang Zhang and Zhiqing Cui's [fixed proof](https://github.com/DelicateNorman/kepler-timing-duration-aliases/blob/f4eed690f2417f08f772327aa619070a41ceb3b2/proof.md) supplies the three-phase example (§2), the infinitesimal sign-alternation argument (§4), and the block argument for comparing sample orders (§5). Their upper bound leaves four and five open. We obtain a global result by proving that a planar parameter for four sampled points runs through a convex domain exactly once. For fixed observed positions the possible models then lie along a line segment, so the infinitesimal sign argument can be integrated. No bound away from eccentricity one is imposed.

## 1. Parametrization and an affine relation

Write $p(u)=(\cos u,\sin u)$ and $J(x,y)=(-y,x)$. The position functions can be written as
$$
 F(t)=B+L\cdot p(u),\qquad L\in\mathbb R^2\setminus\{0\},\qquad
 u-h\sin u+g\cos u=t,\qquad h^2+g^2<1.
 \tag{1}
$$
Indeed, subtract the original phase offset $\phi$ from its anomaly. The new coefficients are $h=h_{\rm old}\cos\phi+g_{\rm old}\sin\phi$, $g=g_{\rm old}\cos\phi-h_{\rm old}\sin\phi$, and $L=A(\cos\phi,-\sin\phi)$. This change is invertible with $\phi$ taken modulo $2\pi$. Put $D=1-h\cos u-g\sin u$. The velocity samples are $C+r F'(t)$, with $F'=L\cdot Jp(u)/D$.

Fix four arbitrary phases $t_0,t_1,t_2,t_3$ in cyclic order. Put $u_j=u(t_j)$ and $p_j=p(u_j)$. They are distinct and cyclically ordered even on the closed parameter disk $h^2+g^2\le1$, since the lifted phase is strictly increasing, with derivative zero at most at isolated points. The anomalies vary continuously on this disk as circle values, by uniqueness and compactness.

Define $w=w(h,g)$ by
$$
 \sum_j w_j=0,\qquad \sum_j w_j p_j=0,\qquad w_0+w_2=1 .          \tag{2}
$$
No three points of the circle are collinear. The diagonals intersect in their relative interiors, giving unique weights with $w_0,w_2>0$ and $w_1,w_3<0$. Let $\Pi$ denote the affine plane given by the two scalar equations $\sum w_j=0$, $w_0+w_2=1$. The map to $\Pi$ is continuous on the closed disk and smooth in its interior.

**Claim.** The open parameter disk maps diffeomorphically onto a convex open subset of $\Pi$.

## 2. The differential has full rank

Suppose a variation $(\dot h,\dot g)$ in the open disk has $\dot w=0$. For each projection $L$, we can vary $B,L$ to keep all four positions fixed to first order. Indeed, $\sum w_j\dot p_j=0$, so the vector with entries $-L\cdot\dot p_j$ is orthogonal to $w$. By (2) it lies in the three-dimensional space of vectors $\dot B+\dot L\cdot p_j$. The coefficients are unique and linear in $L$.

Differentiation of (1) at fixed $t$ gives
$$
 D\dot F=P(u)=(\dot B+\dot L\cdot p)D
             +(L\cdot Jp)(\dot h\sin u-\dot g\cos u).              \tag{3}
$$
Here $P$ is a trigonometric polynomial of degree at most two vanishing at the four $u_j$. This space of vanishing polynomials has real dimension one. Multiplication by $e^{2iu}$ gives an ordinary polynomial of degree at most four with four prescribed distinct roots, and two proportional real-valued trigonometric polynomials have real proportionality constant. The real-linear map $L\mapsto P$ therefore has a nonzero $L$ in its kernel.

Whenever $L\ne0$ and $P\equiv0$, evaluation at $p=\pm L/|L|$ gives $\dot B=0$ and $\dot L=\lambda JL$. Away from these two points we may divide by $L\cdot Jp$. This gives
$$
 \dot h\sin u-\dot g\cos u=\lambda D.
$$
The constant term forces $\lambda=0$, hence $\dot h=\dot g=0$. This proves the local diffeomorphism assertion.

## 3. The boundary has one full turn

For radius $0<e\le1$ write $h=e\cos\theta$, $g=-e\sin\theta$. Introduce $E_j=u_j+\theta$, so that
$$
 E_j-e\sin E_j=t_j+\theta,\qquad D_j=1-e\cos E_j .
$$
A common rotation of the four points does not affect $w$, so throughout the boundary analysis replace $p_j$ by $p(E_j)$. On the translation space $\Pi_0$ of $\Pi$, the map
$$
 T:\Pi_0\longrightarrow\mathbb R^2,\qquad v\longmapsto\sum_j v_jp_j
$$
is invertible. Indeed the kernel subject only to $\sum_jv_j=0$ is spanned by $w$, which has $w_0+w_2=1$. The linear map $T$ varies continuously and remains invertible everywhere, including on the boundary.

For $e<1$ the tangent $w_\theta$ is nonzero by §2. Its direction makes one turn in absolute value. This follows by continuously reducing the radius to zero, with $w_\theta/e$ tending uniformly to the invertible differential at the centre applied to $(-\sin\theta,-\cos\theta)$. To pass to $e=1$, multiply the tangent by $\prod_j D_j$. By differentiating (2) its image under $T$ is
$$
 -\sum_j w_j Jp_j \prod_{k\ne j} D_k .                            \tag{4}
$$
The right side is continuous. When some $D_j=0$ it is nonzero because only one $D_j$ vanishes and all weights are nonzero. Near such a point on the boundary we use $E_j$ itself as parameter. The other anomalies are smooth functions of $E_j$ since $d\theta/dE_j=D_j$ and their $D_k$ stay positive. Differentiating (2) there gives $T w_{E_j}=-w_j Jp_j$ at the exceptional point. Thus (4) gives a positive multiple of the actual tangent in this regular, orientation-preserving parametrization.

It remains to check nonvanishing at the regular boundary points and one sign of turning. These follow from the following calculation.

## 4. Curvature at eccentricity one

On an open boundary arc where every $D_j>0$ use primes for $\theta$ derivatives and put
$$
 z_j=\cot(E_j/2),\qquad
 z_j'=-(1+z_j^2)^2/4,\qquad
 p_j'=(-z_j,(z_j^2-1)/2).
$$
Use unnormalized affine coefficients
$$
 v_j=\frac{1+z_j^2}{\prod_{k\ne j}(z_j-z_k)}.
$$
Indeed $p_j=((z_j^2-1)/(1+z_j^2),2z_j/(1+z_j^2))$. The usual Lagrange interpolation identity for degree at most two yields $\sum v_j=\sum v_jp_j=0$. Thus $w=\sigma v$ for some smooth nonzero scalar $\sigma$ on the arc.

Write $S=\sum z_j$, $Q=\sum z_j^2$, $T_3=\sum z_j^3$, $R_4=\sum z_j^4$. For $M_k=\sum v_j z_j^k$ we have
$$
 M_k=H_{k-1}+H_{k-3},\qquad \sum_{n\ge0}H_n x^n=\prod_j(1-z_jx)^{-1},
$$
with $H_n=0$ for $n<0$. This follows by expanding
$\sum_j (\prod_{l\ne j}(z_j-z_l))^{-1}(1-z_jx)^{-1}=x^3/\prod_j(1-z_jx)$, also valid by continuity if a $z_j$ is zero. In particular $M_0=0,M_1=1,M_2=S$.

Let $a=\sum v'_jp_j$ and $b=\sum v''_jp_j$. Then
$$
 a=-\sum v_j p_j'=(1,-S/2),\qquad b=a'-\sum v'_j p'_j.
$$
In particular $T w'=\sigma a\ne0$. For the determinant these give
$$
 \begin{aligned}
 \det(a,b)
 &=-S'+\sum_j v_j z_j z'_j-\tfrac S2\sum_j v_j z'_j,\\
 4\det(a,b)
 &=4+2Q+R_4-(M_1+2M_3+M_5)+\tfrac S2(2M_2+M_4)\\
 &=1+\tfrac12 Q+\frac{18R_4+S^4-3Q^2-4S T_3}{24}.                \tag{5}
 \end{aligned}
$$
For the first line differentiate $M_1=1$ and $M_2=S$. The last follows by expanding the generating function through degree four. The last numerator is nonnegative. Indeed $Q^2\le4R_4$, $|T_3|\le\sqrt2\,R_4^{3/4}$ by Hölder, and $S^4-4S T_3\ge-3|T_3|^{4/3}\ge-3\cdot2^{2/3}R_4$. This proves strict positivity.

Now $T w''=\sigma b+2\sigma'a$, so $\det(Tw',Tw'')=\sigma^2\det(a,b)>0$. The sign of the determinant of the linear map $T$ in fixed oriented bases cannot change. Thus in the fixed affine plane $\Pi$ the curvature has one strict sign on all regular boundary arcs. By §3 the tangent direction extends continuously and nonvanishingly through the four remaining points in local regular parametrizations. In particular the scaled tangent in (4) is nowhere zero on the limiting circle, so its turning number is still one in absolute value.

## 5. Global parametrization

Choose the orientation of $\Pi$ so that the boundary tangent angle strictly increases through a total of $2\pi$. Strict increase across the exceptional points follows by continuity from the adjacent regular arcs. For each nonzero linear functional its restriction to the boundary curve has exactly two stationary points, a unique maximum and a unique minimum, since its derivative changes sign at the two perpendicular tangent directions. Every point is therefore the unique maximizer for a suitable choice of linear functional. This implies injectivity of the parametrized boundary and identifies it with the boundary of its convex hull. In detail, its tangent directions exclude collinearity, and each boundary point of the hull has a supporting line. The exposed face is the convex hull of the maximizers on the curve, hence a single point of that curve.

Every interior image lies strictly inside this hull. Otherwise a nonconstant linear functional would attain a maximum over the closed disk at an interior point, contradicting local openness from §2. The map of the open disk into the hull interior is proper, because the boundary maps to the hull boundary and the closed disk is compact. Its image is both open and relatively closed, so it is onto. A proper local diffeomorphism is a covering map (each fiber is finite, and compactness excludes additional inverse images near it). The hull interior is convex and therefore simply connected, and the disk is connected. Thus the covering has one sheet, proving the claim in §1.

## 6. From the position fiber to signed velocities

Fix four sampled positions $X_j$ coming from (1). They are nonconstant because a line meets a circle in at most two points. A parameter pair $(h,g)$ is feasible exactly if
$$
 \sum_j w_j X_j=0,                                                 \tag{6}
$$
by the rank-three interpolation system in §2. The resulting $B,L$ are unique, smooth along the feasible set and satisfy $L\ne0$. Equation (6) cuts a line in $\Pi$. Indeed if it vanished on all of $\Pi$ we would have $X_0=X_2$, $X_1=X_3$ by testing tangent vectors, and then $X_0=X_1$ by the normalization.

Suppose two distinct position functions agree at the four phases. Join their two $w$ values by a straight segment in the convex image domain. The inverse diffeomorphism and the interpolation system then give a smooth path of position functions fixing the four values, with $(\dot h,\dot g)\ne0$ along it. At every point, (3) is nonzero as a polynomial by §2. Its four zeros $u_j$ must therefore be simple and its derivative alternates sign in cyclic order. At those phases,
$$
 \frac{d}{ds}F_s'(t_j)=\frac{P'(u_j)}{D_j^2},
$$
where $s$ parametrizes the segment and $P'$ means derivative in $u$. Each of the four signs stays fixed on the segment by continuity and nonvanishing. Integration shows that the four differences $F_1'(t_j)-F_2'(t_j)$ strictly alternate in sign.

Now suppose also $C_1+r_1 F_1'(t_j)=C_2+\widetilde r_2 F_2'(t_j)$ with nonzero signed scales. The derivative differences at the samples are values of a single affine function of $F_1'(t)$. Multiplication by $D_1>0$ turns this function into a trigonometric polynomial of degree at most one in the first anomaly. It cannot have four strict sign alternations. The position functions must therefore be identical. At least two of their four derivative values differ, since the same trigonometric argument shows that a nonconstant $F$ in (1) cannot take any fixed derivative value more than twice in a period. Thus $r_1=\widetilde r_2$ and $C_1=C_2$.

## 7. Comparing the phase orders and attaining three

Within one signal a sampled pair determines the anomaly modulo $2\pi$ by its cosine and the sign of its sine. Hence the two phase counts agree. If both frequencies are irrational, each phase sequence is dense, so the compact position-velocity curves coincide. The position range gives $B\pm A$, and the velocity at either endpoint gives $C$. In the original parametrization the two velocities at $X=B$ have reciprocal offsets $1/(V-C)=(g\pm1)/(rA)$. Their separation therefore gives $r$, excluding an alias.

For a common finite denominator $q\ge4$, denote the reduced advances by $p_1,p_2$ modulo $q$. For $q=4$ they agree up to sign. For $q\ge5$ use the block argument of the fixed proof, §5, which applies already at five. The indices with position above a threshold are a contiguous cyclic block in either phase order. The first such block reaching size two or more has size $m=2$ or 3, since each position occurs at most twice. In particular $2\le m\le q-2$. In the first order the second advances by step $a=p_1 p_2^{-1}\bmod q$ when walking through adjacent grid phases of the second. Its shift must intersect this block in $m-1$ sites. The overlap is $(m-a)_++(m-q+a)_+$ for $1\le a<q$, forcing $a=1$ or $q-1$.

Reindex by first phase. If the advances are opposite, replace the second position function by $F_2(-t)$, also of the form (1) by reflecting the anomaly, and give its derivative the signed scale $-r_2$. If the advances agree keep the signed scale $r_2$. Apply §6 to any four phases in their cyclic order. Equality of the signed scales excludes distinct positive frequencies in both cases.

Finally, the following is the three-phase example of Zhang and Cui, §2. For $r=n+1/3$ with integer $n\ge1$, take $\phi=g=C=0$ and $h=e\in[0,1)$. Solve $E-e\sin E=2\pi/3$ and use $A=1/(1-\cos E)$ and $B=-A\cos E$. The positions are $(1,0,0)$ and the velocities are $(0,-r f(e),r f(e))$, where
$$
 f(e)=\frac{\cot(E/2)}{1-e\cos E}.
$$
The function is positive, continuous and strictly decreasing, since $E'=\sin E/(1-e\cos E)>0$ and $\cos E<0$. Use $e=0$ at frequency $r$ and choose $e>0$ at $r+1$ so $f(e)=r f(0)/(r+1)$. This is possible for large $n$ by continuity, even within any positive eccentricity bound. The three distinct pairs repeat exactly, proving sharpness.


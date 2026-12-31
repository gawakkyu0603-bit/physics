# A pole bound for the tangent direction of an algebraic rotating patch

## 1. The result

Consider [PC-91642](https://openrsi.foundation/openrsi-physics/commons/p/PC-091642/), proposed in [#15978](https://github.com/OpenRSI-Foundation/physics-commons/issues/15978). The patch has unit vorticity, zero exterior vorticity, no background flow, centroid zero and a smooth Jordan boundary $\Gamma$ bounding a simply connected domain $D$. The velocity relative to some real angular speed $\Omega$ is tangent along $\Gamma$. A nonzero real polynomial vanishes on the whole boundary.

Use complex coordinates $z=x+iy$, $w=x-iy$, treated as independent on the complexification. Take the **irreducible** complex projective plane curve carrying $\Gamma$, of total degree $d$, and let $X$ be its compact normalization. The choice and the boundary differential used below follow the analytic setup of [#16181, §2](https://github.com/gitchw/physics-commons-contributions/blob/1c6a0e9c23d0b71ccdef2a7217df2c314dc3e7dc/pc91642/proof.md). That contribution proves a rigidity theorem under high transitivity and gives additional cases, including two extreme sheet counts. The criterion here uses the degree of the rational function $dw/dz$ and its polar data. It makes no assumption on the permutation group, the separating character of the oval or the genus.

**Theorem A.** If the irreducible projective plane curve is nonsingular over $\mathbb C$, the patch is an ellipse, allowing the disk. In particular the conclusion holds even with repeated directions at infinity, with the two isotropic points at infinity on the curve, or with imprimitive monodromy.

The nonsingularity assumption concerns the projective model itself. Passing to its normalization does not make that assumption automatic. We give a criterion on the normalization that also treats singular models.

For a nonconstant meromorphic function $a$ write $e_p(a)$ for its local degree, also at a pole, and $h_p(a)=\max(0,-\operatorname{ord}_p a)$ for its pole order, taken as zero at a regular point. For an ordered pair $a,b$ of such functions define an effective rational divisor
$$
 B(a,b)=\sum_{v\in\mathbb P^1}
 \left(\max_{p:\,a(p)=v}\frac{h_p(b)}{e_p(a)}\right)a^*[v].
 \tag{1}
$$
Only projections of poles of $b$ occur. Set $B_z=B(z,w)$, $B_w=B(w,z)$, $B=B_z\vee B_w$, where $\vee$ denotes coefficientwise maximum. Put $G=dw/dz$, the meromorphic slope on $X$. It is nonconstant since a complex affine line cannot carry the oval.

**Theorem B.** Any patch as above must satisfy
$$
 \deg G\ \le\ \deg B .                                           \tag{2}
$$
More precisely, with $\wedge$ denoting coefficientwise minimum, it must satisfy
$$
 \deg\big(B_w\wedge(B_z+\operatorname{div}G)\big)\ \ge\ 0 .         \tag{3}
$$
These tests apply to the full normalization with all branches at singular points. They do not require that the other branches through a point of the oval be nonsingular.

As one consequence suppose the projective model avoids $[0:1:0]$ and $[1:0:0]$ in coordinates $[Z:W:T]$ with $z=Z/T$, $w=W/T$. Write $g$ for the genus of $X$, $r$ for the number of points above infinity and
$$
 c=\sum_{\text{finite }p}
          \big(\min(e_p(z),e_p(w))-1\big),
$$
where finite means both coordinates finite. Then necessarily
$$
                   2g-2+r\le c.                                  \tag{4}
$$
In particular a positive-genus normalization with every affine branch immersed is excluded in this case, allowing nodes and more general intersections of smooth branches.

## 2. The boundary relation and its nonvanishing

For completeness recall the analytic setup. A smooth graph contained in a real plane algebraic curve is real analytic locally. Indeed use a generic horizontal coordinate along which the graph is regular, and take a square-free polynomial with no vertical component. The roots in the other coordinate have convergent Puiseux series near each exceptional abscissa. This follows by killing the local root permutation by a power substitution and using the polynomial root bound to obtain meromorphic extensions. On each side of the abscissa the graph follows one branch. Taylor estimates of every order exclude fractional powers and the two ordinary series agree by smoothness. An irreducible complex factor then vanishes on an arc and by analytic continuation on all of $\Gamma$. Distinct irreducible factors cannot share an arc. Reflection interchanging $z,w$ with conjugation preserves this curve and lifts to $X$. The selected smooth analytic branch of the oval lifts to a closed embedded curve $L$ on which both projections are locally unramified. Locally $w=S(z)$ is the holomorphic Schwarz function extending $\bar z$ on the oval.

Orient $\Gamma$ positively. Put
$$
 C(u)=\frac1\pi\int_D\frac{dA(v)}{u-v},\qquad
 I(u)=\frac1{2\pi i}\oint_\Gamma\frac{\bar v\,dv}{v-u},
 \qquad f=I|_D,\qquad \lambda=1-2\Omega .
$$
Cauchy–Pompeiu gives $I=\bar u-C$ inside and $I=-C$ outside. The area integral is continuous across the curve by local integrability and translation continuity. The interior and exterior holomorphic determinations of $I$ both extend across the contour locally, with interior minus exterior equal to $S$, by deforming a small arc of the integration contour. In particular $f$ extends through the boundary.

In complex notation the induced velocity is $i\overline C/2$, so tangency gives $\operatorname{Re}((C-2\Omega\bar z)\,dz)=0$ along $\Gamma$. With $f^*(s)=\overline{f(\bar s)}$, the resulting germ identity on $X$ is
$$
            (f(z)-\lambda w)\,dz+(f^*(w)-\lambda z)\,dw=0.         \tag{5}
$$
Here the two terms on $L$ are complex conjugates. The identity theorem gives (5) in a collar.

For a non-disk neither coefficient is the zero germ. Indeed if the first vanishes, its boundary identity $f(z)=\lambda\bar z$ gives
$$
 0=\oint_\Gamma f(z)\,dz=2i\lambda\,\operatorname{area}(D).
$$
Then $\lambda=0$ and $f=0$. The function $zC(z)$ is holomorphic in the exterior including infinity, continuous up to $\Gamma$, and equals $|z|^2$ there. Its imaginary part vanishes by the maximum principle, so it is constant. Thus $\Gamma$ is a circle. The second coefficient vanishes identically only if the first does too, by (5). This argument avoids an angular-speed restriction.

## 3. Passing to a compact cover

We prove the following fact for a non-disk. There is a finite surjective holomorphic map $\pi:\widehat X\to X$ from a compact connected Riemann surface and there are two nonzero meromorphic functions $u,v$ on $\widehat X$ with
$$
 u=-v(G\circ\pi),\qquad (u)_\infty\le\pi^*B_z,\qquad
                         (v)_\infty\le\pi^*B_w.                   \tag{6}
$$
The point is that the coefficients of (5) need not themselves have finite monodromy. A nonzero change around a loop will also furnish (6).

Remove finitely many points from $X$ so that both projected values avoid infinity, branch values of their respective maps, projections of any poles of the other coordinate and coincidences of distinct sheet values. Call the remaining surface $X^\circ$. Over it all the algebraic values of $w$ above $z$ and of $z$ above $w$ can be locally listed. Take a connected finite covering trivializing the two permutations, for example the covering defined by the kernel of the simultaneous permutation representation. Complete it over the removed points to obtain $\widehat X$. This is the usual filling of finite covers of punctured disks by local power maps. A sheet value over the $z$-projection extends meromorphically to $\widehat X$ with poles bounded by $\pi^*B_z$. In fact near $a(p)=v_0$ in (1), a local parameter for the base is a parameter upstairs raised to $e_p(a)$, so the growth exponent of the branch $b$ is at most $h_p(b)/e_p(a)$ in the base parameter. Pullback multiplies the exponent by the local degree of the composed projection. The same proof gives the $B_w$ bound on the other list.

Choose a base germ of (5) in the collar over $X^\circ$, with the two base values off the contours. Both Cauchy germs continue along all paths in $X^\circ$. For the first one, use $I$ on the current side of the projected contour, adding or subtracting the Schwarz branch at each crossing, and continue all previously added branches. A starting correction may already be present in the collar. For the second use the reflected construction. Paths may be chosen transverse with finitely many crossings, and the local extensions across the contours also give continuation through tangencies. Equivalently near any point over a contour either holomorphic determination can be chosen and the change between them is a single local sheet. Thus the construction gives analytic continuation along arbitrary paths, with differences between determinations locally integral linear combinations of the sheet values. This is the Cauchy-integral continuation used in [#16181, §3](https://github.com/OpenRSI-Foundation/physics-commons/issues/16181), related to [Pakovich, Roytvarf and Yomdin, §4](https://arxiv.org/pdf/math/0312353). It needs no information about the crossing numbers.

If some based loop in the punctured cover changes either coefficient of (5) as a germ, subtract the initial identity from the continued one. The changes are linear combinations of the respective sheet values, hence single-valued meromorphic on the compact cover with the stated pole bounds. By (5) both changes are nonzero and give (6).

Otherwise the two coefficients themselves are single-valued on the punctured cover. They have the same bounds at its missing points. Indeed on a small base disk at the projected value use a fixed holomorphic determination of the Cauchy integral, including at a point on the contour by the local extension above, and use the exterior determination at infinity. On a punctured disk upstairs the continued coefficient differs from this fixed holomorphic function by a linear combination of single-valued sheets, including the distinguished sheet for the term with $\lambda$. An identity on one open sector suffices by single-valuedness and analytic continuation. This proves meromorphic extension and the bounds. The coefficients are nonzero by §2, giving (6) also in this case.

## 4. The slope obstruction on the normalization

From (6) we have at every point upstairs
$$
 \operatorname{div}v\ge -\pi^*B_w,\qquad
 \operatorname{div}v\ge -\pi^*(B_z+\operatorname{div}G).
$$
Taking their coefficientwise maximum, then degrees, gives (3), since the degree of a principal divisor is zero and pullback scales degrees by $\deg\pi$. Replacing both bounds by the larger common divisor $B$ gives (2). In fact $B\wedge(B+\operatorname{div}G)=B-(G)_\infty$.

For a circle the minimal equation is $(z-a)(w-\bar a)=R^2$. On its normalization both maps have degree one. The divisors $B_z,B_w$ are respectively the pole divisors of $w,z$, and $\operatorname{div}G=2(z)_\infty-2(w)_\infty$. Thus (2) holds with equality and the degree in (3) is zero.

Here is a convenient general formula for the slope degree,
$$
             \deg G=2g-2+d+r-c .                                 \tag{7}
$$
Indeed $\operatorname{ord}G=\operatorname{ord}dw-\operatorname{ord}dz$. Hence the degree of the pole divisor of $G$ is the degree $2g-2$ of the divisor of $dz$ minus the sum of the pointwise minima of the two differential orders. The canonical degree is standard, for instance [these Riemann surface notes, §§14–15](https://www.mat.univie.ac.at/~armin/lect/Riemann_surfaces.pdf#page=67). At finite points the minima sum to $c$. At points above infinity each minimum is $-1-\max(h_p(z),h_p(w))$. The maximum is the local multiplicity of the line at infinity on the normalization since at least one of $Z,W$ is nonzero there. These multiplicities sum to $d$ by Bézout. This proves (7).

When the two isotropic points are absent, the pole divisors of both coordinates equal the line section $H$ at infinity. Then $B_z=B_w=H$ and (7) and (2) give (4).

## 5. All smooth projective plane models

Suppose the plane model is smooth. A line cannot carry the oval and a real conic carrying it is an ellipse. The real form exists by reflection and uniqueness, or one may take a nonzero real or imaginary part of the equation on the real plane. We show that $d\ge3$ is impossible.

Write $r$ for the number of distinct points at infinity. The slope has degree
$$
                    \deg G=d(d-2)+r.                             \tag{8}
$$
This follows from (7) and the smooth plane genus formula. It also follows directly from the two homogeneous polars of the equation $F(Z,W,T)=0$. The slope is $-F_Z/F_W$, a ratio of sections of degree $d(d-1)$ by Bézout. They have no common zero at a finite point by smoothness and Euler's identity. If the line at infinity has contact order $e$ at a point, the common vanishing order is $e-1$. To check this use the chart $W=1$ or interchange $Z,W$. At $e=1$, $F_Z$ is nonzero in this chart. At $e>1$, $F_T$ is nonzero, $T$ is a local function of $Z$ of zero order $e$, and $F_Z=-F_T\,dT/dZ$ has order $e-1$. Euler's identity $F_W=-ZF_Z-TF_T$ gives order at least $e-1$ for the other polar. The total common order is $d-r$, proving (8).

If the isotropic points are absent, then $\deg B=d<d(d-2)+r$. Otherwise both isotropic points are present by reflection and their contact orders $e$ are equal.

* Suppose $e=1$. At $p=[0:1:0]$, $w$ has a simple pole and $z$ is finite, say $a$, since $T$ is a local parameter in the chart $W=1$. The reflected point $p'$ has the interchanged behavior. All other points at infinity have equal pole orders for the two coordinates. In particular $\deg z=\deg w=d-1$. The only possible additional poles in $B_z$ beyond the line section $H$ are supported on $z^{-1}(a)$. The base exponent there is $1/e_p(z)\le1$, and the coefficient at $p$ itself is exactly one, already covered by $H$. Thus
$$
  B\le H+\big(z^*[a]-[p]\big)+\big(w^*[\bar a]-[p']\big),
  \qquad \deg B\le3d-4 .
$$
For $d=3$ there is a third point at infinity, giving $\deg G=6>5$. For $d\ge4$ one has $r\ge2$ and $d(d-2)+r>3d-4$.

* Suppose $e\ge2$. At $p$ the coordinate $Z$ is a local parameter in the same chart, so $z,w$ have pole orders $e-1,e$. These are reversed at $p'$. All poles are now shared and the largest growth ratio for either projection is at most two. Consequently $B\le2H$. Here $d\ge2e\ge4$ and $d(d-2)+r>2d$.

Every case contradicts (2). This proves Theorem A.

## 6. Examples and scope

The centered oval $x^4+y^4=1$ is the control case $c=0$ in [#16181, §7](https://github.com/OpenRSI-Foundation/physics-commons/issues/16181). Its projective equation is smooth by taking the three partial derivatives. It is irreducible since distinct positive-degree projective components would intersect. The real oval is a smooth Jordan curve by its positive polar radius and is centered by symmetry. The complex equation is
$$
                    w^4+6z^2w^2+z^4=8 .
$$
The monodromy preserves opposite pairs, since the involution $w\mapsto-w$ commutes with continuation over $z$. In particular it is not doubly transitive. Also neither extreme sheet count from #16181 applies if the oval separates. Indeed all four points at infinity are nonisotropic, with simple poles for both coordinates. Reflection would exchange the two sides with two poles of $z$ on each. Theorem A excludes rotation. More generally the same argument applies to $x^{4l}+y^{4l}=1$ for all positive integers $l$. The two highest pure coefficients in $z,w$ are nonzero and all odd powers of $w$ vanish by the binomial theorem. The hyperplane at infinity cuts out $4l$ distinct points. Thus the slope degree is $4l(4l-1)$ while $\deg B=4l$.

A singular example is the projective closure of
$$
             x^8+y^8-x^4-y^4=0 .
$$
The positive polar radius $[(\cos^4\theta+\sin^4\theta)/(\cos^8\theta+\sin^8\theta)]^{1/4}$ gives a smooth centered oval separate from the origin. The only affine singularity even over $\mathbb C$ is the origin, since at a critical point both fourth powers must be in $\{0,1/2\}$ and the equation forces both to vanish. The degree-four initial form has four distinct linear factors, giving four smooth branches with pairwise distinct tangents there. All eight points at infinity are simple, nonisotropic and smooth. There is no repeated component. A factorization into two curves of positive degree would give intersection number at least seven by Bézout. The only possible intersection is the origin, where partitioning the four transverse branches between the factors gives local intersection number at most four. Thus the curve is irreducible. Here $r=8$ and $c=0$, so (4) excludes rotation even without computing the genus. Again the equation in $z,w$ is even in $w$ and has degree eight in that variable. If the oval separates, the same pole count rules out the extreme cases.

The general conjecture remains open by this argument. For example, affine cusps may lower the slope degree, and multiple branches through an isotropic point can increase the divisor in (1). The test makes no assertion of existence or rotation when its necessary inequalities are satisfied.

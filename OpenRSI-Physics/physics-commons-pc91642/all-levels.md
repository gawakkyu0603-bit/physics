# Rigidity of every rational lemniscate under vortex-patch rotation

This gives a partial solution to [PC-91642](https://github.com/OpenRSI-Foundation/physics-commons/issues/15978). A common rational parameter for the two coordinates supplies simultaneous inverse sheets. At each boundary crossing a pair of Cauchy residues is exchanged with a change of sign. The argument uses the boundary identity and jump rule of [#16181, §§2–3](https://github.com/gitchw/physics-commons-contributions/blob/1c6a0e9c23d0b71ccdef2a7217df2c314dc3e7dc/pc91642/proof.md) and requires no permutation-group hypothesis.

**Theorem.** Let $D$ be a bounded simply connected domain with smooth Jordan boundary $\Gamma$ and centroid zero, with vorticity one inside and zero outside and no imposed flow. Suppose the velocity relative to uniform rotation is tangent along $\Gamma$. If a nonconstant rational function takes $\Gamma$ into a generalized circle on the Riemann sphere, then $D$ is a disk.

In particular the conclusion holds for $|R(z)|=r$ with $R$ rational, $0<r<\infty$, even if $|R(\infty)|=r$. It is enough for $\Gamma$ to lie on the level. The remaining level set can have other components. An equivalent hypothesis in terms of function fields is given at the end.

## 1. The boundary identity

Choose a fractional linear transformation of the values so that the resulting nonconstant rational function $T$ maps $\Gamma$ into the extended real line. By a further real fractional linear transformation we can take $a=T(\infty)$ to be either nonreal or infinity. Write $T^*(w)=\overline{T(\bar w)}$, and use the same star convention for other functions. In the complex coordinates $z=x+iy$, $w=x-iy$, the real boundary then lies on
$$
                        T(z)=T^*(w)=t .
$$
Take the compact normalization $X$ of the unique irreducible component carrying the entire boundary. As in §2 of #16181, a smooth algebraic graph is real analytic by Puiseux expansions and Taylor estimates of all orders, and analyticity extends one irreducible factor from an arc to the whole boundary. Distinct factors cannot share an arc. Reflection $(z,w)\mapsto(\bar w,\bar z)$ preserves this component and lifts to the normalization. The selected branch gives a regular lifted oval on which both projections are locally unramified and have the same degree on $X$ by reflection.

Assume a nondisk. By [Gómez-Serrano, Park, Shi and Yao, Theorem 2.2](https://arxiv.org/abs/1908.01722), we may take $\lambda=1-2\Omega\in(0,1)$. With the boundary oriented counterclockwise, set
$$
 C(z)=\frac1\pi\int_D\frac{dA(v)}{z-v},\qquad
 I(z)=\frac1{2\pi i}\oint_\Gamma\frac{\bar v\,dv}{v-z},\qquad f=I|_D .
$$
Cauchy–Pompeiu gives $I=-C$ outside and $f=\bar z-C$ inside. In particular $C(z)=M/z+O(z^{-2})$ at infinity, $M=|D|/\pi>0$. Locally the two Cauchy determinations extend across $\Gamma$, with interior minus exterior equal to the Schwarz branch $w$ by deforming the contour across its simple kernel pole. The complex velocity is $i\overline C/2$, so the normal condition gives $\operatorname{Re}(f\,dz)=\lambda\operatorname{Re}(w\,dz)$ on $\Gamma$. Continuing this identity gives
$$
                f(z)\,dz+f^*(w)\,dw=\lambda\,d(zw)
 \tag{1}
$$
on the lifted collar.

## 2. Pairing the crossings

Write $k$ for the local degree of $T$ at infinity. Take a small sector at $t=a$ away from the real axis and set $s=(t-a)^{1/k}$ if $a$ is finite, $s=t^{-1/k}$ otherwise. List all inverse sheets $z_i(t)$ of $T$ and $w_j(t)$ of $T^*$. Call a label infinite or finite according to its limit on this starting sector. The designation stays attached to the label along any continuation. There are infinite $z$ labels. An infinite $w$ label is possible only for $a=\infty$. Infinite labels have expansions $z_i=b_i/s+O(1)$ or $w_j=a_j/s+O(1)$ with nonzero coefficients. Finite labels approach their limiting point with leading deviation a nonzero constant times $s^{k/l}$, where $l$ is the local degree of the corresponding rational function at that point. These are convergent Puiseux expansions by the local power map description. In all residues at $s=0$ use a common parameter $s=\xi^e$ resolving the sheets, and divide ordinary residues by $e$.

Fix **any** pole $p$ of $z$ on $X$. It is over $t=a$. Pick one local branch above the starting sector approaching $p$, corresponding to a pair of labels, at least the first infinite. Choose a path on $X$ from that branch to a generic point of the lifted oval, and project to the $t$-sphere. Avoid all critical values of $T,T^*$ and the values $\infty,a,\bar a$, removing their finitely many preimages on $X$ when choosing the path. One may also avoid the singularities of the plane model and their fibers. The punctured normalization is connected. Arrange finitely many transverse real-axis crossings, continuing slightly beyond the endpoint, by using piecewise analytic arcs in unramified charts. All the inverse sheets can be followed along this single projected path.

At each real-axis crossing, each $z_i$ meeting $\Gamma$ is paired with the unique $w_j=\bar z_i$, and conversely for $\bar\Gamma$. Locally $w_j(t)=\overline{z_i(\bar t)}$ and the real axis parametrizes the two contours because the maps are unramified there. Thus the two labels have opposite interior and exterior status immediately before the crossing and exchange these statuses afterwards. Simultaneous pairs are disjoint, so can be processed in any order. The initially chosen pair occurs among the crossings by the choice of endpoint.

## 3. A residue exchange

At any time between crossings take the **ordinary current-side** germs $I(z_i)$ and $I^*(w_j)$ and continue them **backward** along the path so far to the starting sector. Write $F_i,H_j$ for the resulting functions there, and put
$$
                 U_i=\operatorname{Res} F_i\,dz_i,\qquad
                 V_j=\operatorname{Res} H_j\,dw_j .
$$
These are normalized residues at $s=0$. Initially each residue is $M$ for an infinite label and zero for a finite label. Indeed $-C(z)\,dz$ has residue $M$ at infinity, and finite starting limits give holomorphic germs, using the local extension even if the limit is on the contour.

At a crossing $(i,j)$ put $\epsilon=1$ if $z_i$ enters the interior and $-1$ if it leaves. The jump rule replaces the two transported functions by
$$
                 F_i+\epsilon w_j,\qquad H_j-\epsilon z_i .
 \tag{2}
$$
All other labels outside the pair are unaffected by this update. Thus the functions always have convergent Laurent series in the common power parameter. Just before the crossing, continuing (1) back along the same path gives
$$
 \left(F_i+\frac{1+\epsilon}{2}w_j\right)dz_i+
 \left(H_j+\frac{1-\epsilon}{2}z_i\right)dw_j
                         =\lambda\,d(z_iw_j).
 \tag{3}
$$
Indeed one side already uses its interior germ and the other requires its Schwarz correction. All formulas here use the starting-sector labels, including the factors added at this crossing.

Let $r_{ij}=\operatorname{Res} w_j\,dz_i=-\operatorname{Res}z_i\,dw_j$. Taking residues in (3) gives $U_i+V_j+\epsilon r_{ij}=0$. Thus by (2) the new residues are
$$
                  U_i'=-V_j,\qquad V_j'=-U_i .
 \tag{4}
$$
In particular every residue is real and every currently interior label has zero residue. The latter follows by induction since the two statuses exchange and every infinite label starts outside.

## 4. Mixed crossings

Call a crossing mixed if exactly one label is infinite. At each mixed crossing before the first pair of infinite labels, or throughout if no such pair occurs, the finite label has starting limit zero. To see this, induct on those mixed crossings. Suppose $z_i$ is infinite and $w_j$ tends to $b$. All earlier corrections to $F_i$ were finite branches tending to zero by induction. Thus $F_i=o(1)$, while $H_j=O(s^{-1})$ by (2). We have $dz_i/ds\sim-b_i s^{-2}$ and $dw_j/ds=O(s^{-1+k/l})$. Comparing the $s^{-2}\,ds$ terms of (3) gives
$$
                  \left(\frac{1+\epsilon}{2}-\lambda\right)b=0 .
$$
Hence $b=0$. The other case follows by interchanging the lists and reversing $\epsilon$.

At least one crossing involves an infinite label by construction. The first such crossing must be mixed since every infinite label starts outside and two exterior labels cannot be paired. Consider the first mixed one, taking $z_i$ infinite by symmetry. It is still exterior, so $\epsilon=1$, $F_i=-C(z_i)$ and $H_j$ is bounded since all earlier corrections involved only finite labels. With $\mu=l/k>0$, write $z_i\sim c\,w_j^{-\mu}$, $c\ne0$. Equation (3) becomes
$$
     H_j=\lambda z_i+\big((\lambda-1)w_j+C(z_i)\big)
                                 \frac{dz_i}{dw_j}.
$$
For $\mu>1$ the term of order $w_j^{-\mu}$ has nonzero coefficient $(\lambda+(1-\lambda)\mu)c$. For $\mu<1$ the leading term is $-M\mu/w_j$. Both contradict boundedness. Thus $l=k$.

This fixes the local degree at zero for both $T$ and $T^*$, independent of the labels. Every mixed crossing in this initial portion therefore pairs a simple pole in $s$ with a simple zero in $s$, so $r_{ij}\ne0$. Since the interior residue is zero, the exterior residue before that crossing is nonzero by (3), and the same holds after the crossing by (4). It follows inductively that every currently exterior infinite label has nonzero real residue up to the first crossing of two infinite labels.

## 5. No crossing pairs two infinite labels

If a crossing ever pairs two infinite labels, necessarily $a=\infty$. At the first such crossing one residue is zero and the other is nonzero real. Thus (3) forces $r_{ij}$ to be nonzero real. But this pair lies on a branch at $(\infty,\infty)$ fixed by the antiholomorphic involution $(z,w)\mapsto(\bar w,\bar z)$. Indeed $T(z)=T^*(w)$ has exactly $k$ local branches there, with $w/z$ tending to distinct numbers of modulus one. This follows by taking local $k$th roots of the reciprocals of the two functions at infinity. Reflection sends the limiting slope $d$ to $1/\bar d=d$ and hence fixes each branch. At this point on the normalization, conjugation of residues gives
$$
                 \overline{\operatorname{Res} w\,dz}
                   =\operatorname{Res} z\,dw=-\operatorname{Res} w\,dz .
$$
These are the same residues as in the starting-sector calculation since $s$ is a local parameter on this branch. Thus $r_{ij}$ is purely imaginary, a contradiction.

## 6. Conclusion and function fields

The pair chosen at $p$ does cross. Its $z$ label is infinite, so its $w$ label must be finite. By §4, $w(p)=0$ and the local degree of $T^*$ at zero equals $k$. Hence $w$ has a zero of the same order as the pole of $z$ at $p$, by $T(z)=T^*(w)$. This holds at every pole of $z$. Reflection gives the reverse cancellation at every pole of $w$. Thus $zw$ is holomorphic on the compact normalization and is constant. On $\Gamma$ this makes $|z|$ constant, the desired contradiction.

**Corollary.** For the algebraic boundary in PC-91642, the same conclusion holds if the intersection $\mathbb C(z)\cap\mathbb C(w)$ inside $\mathbb C(X)$ contains a nonconstant function.

Indeed let $\sigma$ be reflection on $X$ and define $h^\#(p)=\overline{h(\sigma p)}$. This conjugate-linear involution interchanges the two coordinate fields, hence preserves their intersection. For nonconstant $h$ in the intersection at least one of $h+h^\#$ and $i(h-h^\#)$ is nonconstant. Both are fixed by the involution, so their values on the lifted oval belong to the extended real line. The nonconstant one is a rational function of $z$ and the theorem applies. Conversely a nonconstant rational $T$ real on the oval gives $T(z)=T^*(w)$ in the intersection by continuation.

The common-parameter argument does not give a conclusion for curves whose two coordinate fields meet only in the constants.

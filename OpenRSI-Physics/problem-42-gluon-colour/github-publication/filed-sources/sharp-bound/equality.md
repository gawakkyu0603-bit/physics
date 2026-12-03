# Equality in the sharp six-direction bound

Assume six distinct projective points $X$. Use the positive first squared orbit in the global certificate. Its antiholomorphic multidegree is $001111$. Send any two chosen points to $0$ and $\infty$; let the other four finite nonzero points be $a,b,c,d$. Define

$$
  U=ab+cd,\quad V=ac+bd,\quad W=ad+bc,\quad T=U+V+W.
$$

The two antiholomorphic matchings in the first covariant are the conjugates of $V-W$ and $U-V$. Exact expansion of its twelve nonzero graph coefficients gives

$$
 f=-(ad-bc)\{5(U-V)(\bar V-\bar W)+(4U-V-W)(\bar U-\bar V)\}.
$$

An elementary certificate for this expansion is `verify_equality.py`. The two holomorphic polynomial coefficients of the matchings each have degree at most two in each variable; they agree on $\{-1,0,1\}^4$.

If the sharp inequality is an equality, $f=0$ for every permutation. Suppose all three differences $ab-cd,ac-bd,ad-bc$ are nonzero. We have $B_W=0$ and both cyclic translates, where

$$
 B_W=5(|U|^2-|V|^2)-5(U-V)\bar W - T(\bar U-\bar V).
$$

Summing the three equations shows that the triangle with vertices $U,V,W$ has oriented area zero. These three numbers are pairwise distinct because $a,b,c,d$ are. Rotate all three by a common unit scalar, which leaves the equations unchanged, and write $U=u+iy,V=v+iy,W=w+iy$ with real $u,v,w,y$. Substitution yields

$$
 0=B_W/(u-v)=4(u+v)-6w+2iy .
$$

Cycling the indices implies $u=v=w$, a contradiction. Consequently at least one partition gives equal products. For instance $ad=bc=t$ induces the Möbius involution $z\mapsto t/z$; it exchanges $0,\infty$, $a,d$ and $b,c$. Repeating for every initially chosen pair shows that the projective automorphism group $G$ of $X$ acts transitively and contains at least five fixed-point-free involutions on $X$. Each such involution exchanges only three of the fifteen unordered pairs.

The group is finite because a Möbius map is determined by the images of three distinct points. Its double cover in $\mathrm{SL}(2,\mathbb C)$ is finite as well. Averaging the usual Hermitian inner product over the cover conjugates $G$ into the rotation group of the two-sphere. The stabilizer of any point $x\in X$ is cyclic of size $s$, and $|G|=6s$. If $s=1$, a group of order six with at least five involutions has exponent two, hence is abelian of order a power of two. Thus $s>1$. If $-x\notin X$, the stabilizer acts freely on the remaining five points, hence $s=5$ and it acts transitively on them. They all have the same distance to $x$. Transitivity of $G$ then gives six pairwise equidistant distinct vectors in $\mathbb R^3$, which is impossible. Thus $X$ consists of three antipodal pairs.

If their three axes lie in a plane, all directions lie on a circle. In coordinates with that circle real, the evaluation determinant has duplicate columns, so $D=0$, whereas $S>0$. Otherwise the axes are linearly independent. The kernel of the action $G\to S_3$ on the axes is nontrivial because $|G|\ge12$. Any nonidentity kernel element acts by signs along the three independent axes. Its determinant is positive, so it fixes one axis pointwise and reverses the other two. Orthogonality of the rotation implies its fixed axis is perpendicular to each reversed axis. Transitivity on the three axes now makes all three mutually orthogonal. These are the six vertices of a regular octahedron.

Conversely the regular octahedron attains equality by direct evaluation, as does every projective image. For coincident points, $S=0$ exactly when some three coincide. The three edges on such a triple cannot all lie on a six-cycle. If every coincidence class instead has size at most two, the disjoint coincident pairs form a matching that extends to a Hamiltonian cycle, giving a nonzero complementary product. Any coincidence gives $D=0$. Thus for positive denominator the octahedral Möbius orbit is exactly the sharp equality locus; the polynomial equality additionally holds at triple collisions where both sides vanish.

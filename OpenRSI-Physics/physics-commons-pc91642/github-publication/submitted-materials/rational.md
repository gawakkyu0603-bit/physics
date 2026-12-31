# Rigidity for a rational level away from its value at infinity

This completes the rational-level application of [the limit test](limits.md) for [PC-91642](https://github.com/OpenRSI-Foundation/physics-commons/issues/15978). Use its hypotheses, notation and intermediate conclusions. In particular $R$ is a nonconstant rational function, $\Gamma$ lies on $|R(z)|=r$ with $0<r<\infty$, and $|R(\infty)|\ne r$. Only the irreducible component carrying the boundary is used. No condition on the other components of the level set is required.

**Theorem.** Under these hypotheses a rotating patch is a disk.

Suppose instead that it is a nondisk. By the limit test all poles of $z$ on $X$ lie over $w=0$, and the ratio $q=l/k$ of local degrees in that test is an integer greater than one. In particular every divergent inverse branch on a sector at $w=0$ has the form
$$
          z_j(w)=a_j w^{-q}B(w)+O(1),\qquad B(0)=1,             \tag{1}
$$
where $B$ is holomorphic and common to all these branches. The different $a_j$ have equal absolute value and are distinct. Indeed the equation in local coordinates there is a $k$-th power equal to $w^{kq}$ times a nonvanishing unit. Each of the $k$ choices yields an ordinary meromorphic graph over $w$, with leading coefficients differing by $k$-th roots of unity. Only a subset may occur on the component in question. Thus $w$ is unramified at these points and the order of each pole of $z$ is exactly $q$.

Put $\beta=[w^{q-1}]B$. By the coefficient calculation following (2) in the limit test,
$$
          (1-\lambda)(1-q)\,\beta a_i=q M                       \tag{2}
$$
at a pole reached through the exterior component $E$, where $M=|D|/\pi>0$. In particular $\beta\ne0$. Such a pole exists by properness of $z$ on $E$. Fix a path $P$ from a regular boundary base point along the exterior collar through $E$ to a terminal sector at this pole. As in the limit test we mean the projection of that path when prescribing how other labels are transported. Avoid the finitely many exceptional values before the endpoint.

On the common terminal sector at $z=\infty$ choose a determination of $s=z^{-1/q}$. Label the direct sheets there by $j$ and write
$$
                  w_j(z)=c_j s+O(s^2).
$$
Then $c_j^q$ is the coefficient $a$ in (1) at the corresponding pole. The $c_j$ are all distinct with the same nonzero modulus. Each pole gives the $q$ different roots of its $a$ by inversion. Labels in what follows refer to these direct sheets. Let $i$ be the one reached by the distinguished lift of $P$.

Prepend to $P$ any based loop in the thickened interior from the limit test, with the same exceptional values deleted. This may change the distinguished terminal label from $i$ to $j$. It **does not change the terminal germ of $f$**, since $f$ is holomorphic and single-valued on the thickened interior. For both paths its value is
$$
                    f(z)=w_i(z)-C(z)=c_i s+O(s^2).              \tag{3}
$$
The index in this expression stays $i$ even if the physical $w$-sheet is now $j$.

On this new path the continued $f^*$ at $w=0$ has the form
$$
                f^*(w)=H_j w^{-q}B(w)+O(1).
$$
Here $H_j$ denotes a number for the chosen path, with no assertion yet of path independence. This follows from the signed jump rule and (1), since all other branches are bounded on a sector. The order-one coefficient is $\beta H_j$. If zero belongs to the contour use an extended local determination of the Cauchy integral for its bounded term. An approach along a Puiseux arc permits these computations on a sufficiently small sector.

Use $s$ as local coordinate. Although bounded terms in a jump description can individually have fractional powers, the identity below expresses $f^*(w_j)\,dw_j$ as a meromorphic differential in $s$, because (3) and each $w_j$ are meromorphic there. Take residues in
$$
               f(z)\,dz+f^*(w_j)\,dw_j=\lambda\,d(zw_j).
$$
The right side is exact. The first residue is independent of $j$ by (3). The second is $\beta H_j$, since $w_j=c_js+O(s^2)$ is a local coordinate too. Consequently $H_j=H_i$ by $\beta\ne0$. No jump coefficient is assumed to be zero for the path with the prepended loop.

Comparison at $s^{-q}\,ds$ in the same equation gives
$$
           -q c_i+H_j c_j^{1-q}=\lambda(1-q)c_j .
$$
Put $u=c_j/c_i$, so $|u|=1$. Comparing with the unmodified path and using $H_j=H_i$ yields
$$
             u^{q-1}\big(q-\lambda(q-1)u\big)
                          =q-\lambda(q-1).
$$
Since $0<\lambda<1$ and $q>1$, the absolute value of the expression in parentheses attains the right side only at $u=1$. Hence $j=i$. The projected path $P$ transports sheets bijectively, so every loop of the thickened interior fixes the original distinguished sheet.

It follows that the distinguished inverse of $z$ near $\Gamma$ extends to a section over $D$. Indeed the loops just considered give a single-valued lift away from finitely many points. A local inverse around an omitted value can return to itself after one turn only at an unramified preimage, where it extends by the local power map description. The lift agrees on the collar with the boundary section, hence extends across $\Gamma$. Its image on $D$ is open in $X$ and relatively closed in $X\setminus L$, since the continuous extension to the compact closure takes the boundary to $L$. It is thus a component of the complement and fills only the local interior side along $L$. The other side remains outside this component. Accordingly $L$ separates and the side over $D$ has no poles of $z$. This is the $k=0$ sheet-count case of [#16181, §4](https://github.com/gitchw/physics-commons-contributions/blob/1c6a0e9c23d0b71ccdef2a7217df2c314dc3e7dc/pc91642/proof.md), which forces a circle. Here the letter $k$ in that reference denotes a pole count, independent of the local degree used above. This contradiction proves the theorem.

The argument above does not treat $|R(\infty)|=r$.

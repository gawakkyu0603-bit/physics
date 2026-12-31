# Comparing continuations on the two sides

Use $X,L,z,w,D,\lambda,f,C,E$ and pole ratios from [the exterior note](exterior.md). See [#16181, §§2–3](https://github.com/gitchw/physics-commons-contributions/blob/1c6a0e9c23d0b71ccdef2a7217df2c314dc3e7dc/pc91642/proof.md) for the boundary identities and [Gómez-Serrano, Park, Shi and Yao, Theorem 2.2](https://arxiv.org/pdf/1908.01722#page=9) for the angular restriction.

**Limit test.** Suppose $z$ and $w$ have disjoint pole sets. Suppose at each finite $w$-value $b$ attained at a pole of $z$ the spread of $\mu_p$ is strictly less than one. Then for a rotating nondisk every pole of $z$, even outside $E$, lies over $w=0$.

Start with the distinguished germ at a generic boundary point, with label 1. Whenever continuing this sheet continue both germs in
$$
       (f(z)-\lambda w)\,dz+(f^*(w)-\lambda z)\,dw=0.
$$
Exclude finitely many base values for regularity, including the $z$-images of the exceptional points for $w$. End any path over a ray to infinity. Put $s=w-b$ at its endpoint. The crossing argument in [the exterior note](exterior.md) gives $f^*(w)=O(|s|^{-\mu_{\max}(b)})$. The terminal Puiseux arc eventually stays on one side or lies on the analytic contour, where one can use the local extension. Since $|dw/dz|=O(|s|^{\mu_p+1})$, every such continuation satisfies
$$
                         \lim f(z)=\lambda b.                       \tag{1}
$$

Declare labels equivalent when their $w$-limits agree after transport along every common path to infinity. This relation is invariant under monodromy by prepending loops. Thicken $D$ and its exterior by a thin common open collar on which $f$ and $-C$ extend holomorphically from their respective sides. Delete the exceptional values throughout. For a based loop in the thickened interior, $f$ returns unchanged. Compare any path to infinity with that path preceded by this loop. By (1) and $\lambda\ne0$ the loop preserves the class of 1. For a loop in the thickened exterior $f-w=-C$ returns unchanged instead, giving the same conclusion since $\lambda-1\ne0$.

The overlap, a collar minus finitely many points, is path connected. Thus these loops generate the full fundamental group, by subdividing loops and joining the subdivision points to the base point in the overlap. Transitivity implies that all sheets belong to the class of 1. Their limiting values therefore coincide. At least one pole belongs to $E$ and its finite value must be zero by the exterior test. This proves the claim.

**Application to a rational level set.** Suppose the boundary lies in $|R(z)|=r$, $R$ nonconstant rational, $0<r<\infty$. Use the centered coordinates of the problem and assume $|R(\infty)|\ne r$. Write $k$ for the local degree at infinity and $l$ for that at zero. A rotating nondisk requires all the following.

1. $R^*(0)=r^2/R(\infty)$ on the Riemann sphere.
2. $k\ge2$ and $l/k$ is an integer at least two.
3. On the selected irreducible component all poles of $z$ project to $w=0$. Thus even a single pole projecting elsewhere suffices to exclude rotation.

On $X$ we have $R(z)=r^2/R^*(w)$, so there are no shared poles. At $z=\infty,w=b$ comparing orders gives $\mu_p=e_b(R^*)/k$, constant above $b$. This proves items 1 and 3 by the limit test. The common ratio $\mu=l/k$ must be at least one by the exterior note. If it were one, all poles of $z$ would cancel zeros of $w$ of the same order. Since both projections have the same degree, these exhaust the zeros of $w$. By reflection the same holds with $z,w$ reversed. Then $zw$ is constant, giving a circle.

For $\mu>1$ let $p\in E$ lie above $z=\infty$. On a sector near $w=0$ every divergent inverse sheet has an expansion
$$
                 z_j(w)=a_j w^{-\mu} B(w)+O(1),\qquad B(0)=1,
$$
where $B$ is holomorphic and common to all the sheets. Indeed choose a coordinate in the target vanishing at $R(\infty)$. In that coordinate the two sides become the $k$-th power of a local parameter at infinity and $w^l$ times a holomorphic unit. Inverting the former local parameter gives a simple Laurent pole plus a holomorphic term. The different $a_j$ are nonzero and distinct since the possible choices differ by $k$-th roots of unity.

Write $z=z_i(w)$ for the distinguished continuation along $E$. The jump expression for $f^*(w)$ is a bounded term plus integer multiples of inverse sheets. The coefficient of label $i$ in this expression is zero. Start on the exterior side of the $z$ collar, where $w$ is on the conjugate interior side and no correction is needed. A crossing adds or subtracts the branch meeting $L$. Such a branch can only end at label $i$ if the chosen lift itself meets $L$, by uniqueness of path lifting away from the exceptional points. The lift stays in $E$.

By (E) in the exterior note the leading term of $f^*$ is $D_0 a_i w^{-\mu}$ where $D_0=\lambda+(1-\lambda)\mu>1$. There must be at least two divergent sheets and hence $k\ge2$. The common factor $B$ now implies $f^*(w)-D_0 z=O(1)$. Substituting (E) gives
$$
      (1-\lambda)(-\mu z-w z')-\mu M/w=O(1),                       \tag{2}
$$
since $C(z)z'=M z'/z+O(w^{\mu-1})$ and $z'/z=-\mu/w+O(1)$. All series are convergent Puiseux series on this sector. If $\mu$ is nonintegral the first parentheses have no $w^{-1}$ term, contrary to $M>0$. Otherwise the coefficient $a_{-1}$ of $w^{-1}$ in $z_i$ satisfies
$$
                  (1-\lambda)(1-\mu)a_{-1}=\mu M.
$$
In particular $a_{-1}$ must be negative real. This proves item 2 and a further necessary condition.

If the whole relation $R(z)=r^2/R^*(w)$ is irreducible, item 3 means that $R^*(w)=r^2/R(\infty)$ has just one distinct preimage and $l=\deg R$. No irreducibility of the full relation is assumed elsewhere in this argument. The case with infinity on the level and the exceptional configurations passing these tests are not settled in general here.

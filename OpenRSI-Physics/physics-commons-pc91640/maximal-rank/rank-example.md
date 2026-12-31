# A pair outside both earlier sufficient conditions

Let the first factor be the two-by-six example in [the earlier appendix](https://github.com/gawakkyu0603-bit/physics/blob/9b2acce06e0d87a198e7844940326c17d9700cea/OpenRSI-Physics/physics-commons-pc91640/rectangular/example.md). Its minimum $X_1$ has full row rank and has a right copy $B_1$. Its transverse growth along one direction is quartic.

For the second factor take the complex span of the following three-by-five matrices, with one-based matrix units:
$$
 X_2=(2E_{11}+E_{22})/\sqrt{5},\quad
 B_2=(2E_{13}+E_{24})/\sqrt{5},\quad
 H=E_{12}+E_{14}+E_{35}.
$$
Here $B_2$ is a right copy of $X_2$. There is no common zero row or column even after changing bases. Indeed the ranges of the three matrices span the entire output space, and the ranges of their adjoints span the input space. For each nonzero $z$ the minor on columns $1,2,5$ of $X_2+zH$ equals $2z/5$. Thus the second minimum has rank two, although rank three occurs arbitrarily near it.

To prove local minimality let $q=(4/5)^{p/2}+(1/5)^{p/2}$ and let $D=uX_2+vB_2+zH$ have unit Hilbert–Schmidt norm. Set $a=|u|^2+|v|^2=1-3|z|^2$. In the leading two-by-four block the unperturbed output of $uX_2+vB_2$ is $a\,\mathrm{diag}(4/5,1/5)$. The derivative of the Schatten $p$-power there vanishes in the direction $z(E_{12}+E_{14})$, since the weighted entrywise pairing is zero. The power is convex for $p>1$, so the perturbed block contributes at least $q a^{p/2}$. The remaining singular value from the disjoint last row and column contributes $|z|^p$. Consequently
$$
 f(D)-q\ \ge\ |z|^p-3q |z|^2\ \ge\ 0
$$
for all sufficiently small $|z|$, using $a^{p/2}\ge a$ on $[0,1]$ and $p<2$. There is equality at $z=0$ for every unit pair $(u,v)$.

Both factors have a right copy, and the second lacks full row or column rank after removing common zero coordinates. The first lacks full column rank. Thus neither Theorem 1 nor the two-full-row theorem of [#16156](https://github.com/OpenRSI-Foundation/physics-commons/issues/16156) applies directly. The new one-full-row theorem proves local minimality of $X_1\otimes X_2$ throughout $1<p<2$. The example separates the hypotheses of the results. It does not assert necessity of any one hypothesis.

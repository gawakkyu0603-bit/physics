# Compression of one factor with changing rank

For [PC-91640](https://github.com/OpenRSI-Foundation/physics-commons/issues/15993) keep $1<p=2\alpha<2$ and use $f(T)=\sum_i s_i(T)^p$, with Hilbert–Schmidt norms. Let $X_i$ be unit elements of complex linear spaces $K_i$ of finite matrices, with $X_2$ a local minimum on the unit sphere of $K_2$. Set $q_i=f(X_i)$. We use [the moving-base lemma of §1](https://github.com/gawakkyu0603-bit/physics/blob/9b2acce06e0d87a198e7844940326c17d9700cea/OpenRSI-Physics/physics-commons-pc91640/proof.md) from [#16156](https://github.com/OpenRSI-Foundation/physics-commons/issues/16156) and the [one-full-row theorem](full-one.md).

**Theorem.** Let $P,Q$ project onto the ranges of $X_1,X_1^*$, respectively. Assume

1. $X_1$ is a local minimum on the unit sphere of the compressed space $P K_1$.
2. For $H\in K_1$, $(I-P)H(I-Q)=0$ implies $(I-P)H=0$.

Then $X=X_1\otimes X_2$ is a local minimum, with no rank restriction on either factor. The hypotheses and conclusion may also be used with exchanged factors or after taking both adjoints. In fact, at unit $Z$ tending to $X$ in $K_1\otimes K_2$, with $D=((I-P)\otimes I) Z\ne0$,
$$
 \frac{f(Z)-q_1q_2}{\|D\|^2}\ \longrightarrow\ +\infty .
$$
When $D=0$ the one-full-row theorem suffices. In verifying the first hypothesis only, a basis of the range of $P$ is used for the output of the compressed matrix. The hypothesis is additional and does not follow merely by deleting zero rows of the base point.

**Proof.** Put $Y=(P\otimes I) Z$, $t=\|D\|$. We have $\|Y\|^2=1-t^2$. The first hypothesis and the one-full-row theorem on the compressed space imply
$$
                  f(Y)\ge q_1 q_2(1-t^2)^{p/2}
$$
for $Z$ near $X$. The function $s\mapsto f(Y+sD)$ is even, by left multiplication by the row reflection $(2P-I)\otimes I$. Its derivative at zero is zero since $p>1$.

For any sequence with $t>0$, pass to a subsequence with $D/t\to W$ of norm one in $((I-P)K_1)\otimes K_2$. By hypothesis 2, right multiplication by $I-Q$ is injective on $(I-P)K_1$. Tensoring this linear map with the identity on $K_2$ preserves injectivity. Thus $W((I-Q)\otimes I)\ne0$. These input columns belong to the kernel of $X$, and the range of $W$ is orthogonal to the range of $X$. Hence the product null–null block of $W$ is nonzero. The infinite alternative in the moving-base lemma at $Y\to X$ yields
$$
                  [f(Y+D)-f(Y)]/t^2\ \longrightarrow\ +\infty .
$$
Normalization can cost at most $q_1q_2t^2$ since $(1-t^2)^{p/2}\ge 1-t^2$. The argument applies on a further subsequence of every candidate sequence, which proves the assertion.

## A pair outside three previous tests

Take $K$ from the [rectangular example of #16156](https://github.com/gawakkyu0603-bit/physics/blob/9b2acce06e0d87a198e7844940326c17d9700cea/OpenRSI-Physics/physics-commons-pc91640/rectangular/example.md). In the notation of that example, its orthonormal generators are
$$
 X_0=(2E_{11}+E_{22})/\sqrt5,\qquad B=(2E_{13}+E_{24})/\sqrt5,\qquad
 U=(\sqrt3 E_{12}+\sqrt2 E_{25})/\sqrt5,\qquad
 V=(7E_{14}+E_{15})/10+E_{26}/\sqrt2 .
$$
In three-by-seven matrices pad these by zeros. For fixed complex $c$, form the space
$$
 K(c)=\mathrm{span}_{\mathbb C}\{X_0,B,U,V+cE_{31}+E_{37}\}.
$$
The projection onto the first two rows recovers $K$ with a zero column. By the cited determinant estimate $X_0$ is a local minimum in the projected space. The third row of each element is $z(c e_1^*+e_7^*)$, and the seventh column detects $z$. Both compression hypotheses hold. To see local minimality of $X_0$ in $K(c)$ itself, apply the theorem with a scalar second factor. Its proof uses only minimality in the projected space and minimality in the second factor. Equivalently use the same row-reflection proof directly for one matrix. Thus the product at $(X_0,X_0)$ in $K(c_1)\otimes K(c_2)$ is locally minimizing for arbitrary $c_1,c_2$.

Here are the distinctions.

- The matrix $B$ is a right copy in each space. The no-common-copy test of [#16156](https://github.com/OpenRSI-Foundation/physics-commons/issues/16156) does not apply.
- Each base has rank two. Along $X_0+z(V+cE_{31}+E_{37})$ the minor in columns $1,2,7$ equals $2z/5$. Each subspace therefore has maximal rank three. The two-full-row test of #16156 and the [one-factor maximal-rank corollary](max-rank.md) both fail.
- [#16187](https://github.com/OpenRSI-Foundation/physics-commons/issues/16187) proves a one-factor criterion based on regular zero curvature. Its [theorem and §5](https://github.com/gitchw/physics-commons-contributions/blob/3e41f18ffa8320c6cca44838c3546a330c539938/pc91640/proof.md) include quantitative and equality results under that hypothesis. In **each** of our spaces the orthogonal direction $U$ has zero null–null block and normalized growth of order four by the earlier determinant formula. Its support-to-support entry at $(1,2)$ is nonzero, whereas that whole block vanishes on the span of left copies and on the span of right copies. Thus neither factor satisfies the curvature hypothesis of #16187.

For $c\ne0$ the third row can overlap the old input support, so the output Gram matrix need not split into a direct sum. The conclusion is local. No conclusion is asserted for arbitrary minima in the absence of the stated hypotheses.

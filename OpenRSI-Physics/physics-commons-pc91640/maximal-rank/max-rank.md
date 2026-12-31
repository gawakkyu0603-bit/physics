# A maximal-rank corollary and the remaining rank-changing case

Use the setting of [PC-91640](https://github.com/OpenRSI-Foundation/physics-commons/issues/15993) with $1<p=2\alpha<2$, complex matrix subspaces $K_i$ and normalized local minima $X_i$. The following combines the singular mixed-curvature criterion and the one-full-row theorem. The block notation is that of [Yang and Gour](https://arxiv.org/pdf/2612.06433), (35).

**Corollary.** If
$$
       \operatorname{rank}X_i=\max_{U\in K_i}\operatorname{rank}U
$$
for at least one $i$, the product is a local minimum. The other factor may have arbitrary rank and degeneracy.

**Proof.** Work with the maximal-rank factor $X\in K$, let $r=\operatorname{rank}X$, and write $X=\operatorname{diag}(S,0)$ in singular bases, where $S$ is positive invertible of size $r$. For every $C\in K$, the Schur complement of the top block of $X+tC$ is identically zero near $t=0$ by maximal rank. Thus
$$
                t C_{22}-t^2 C_{21}(S+tC_{11})^{-1}C_{12}=0,
$$
and in particular $C_{22}=0$.

A right copy means $B\in K$ with $XB^*=0$ and $BB^*=XX^*$. Such a matrix has only block $B_{12}$, of full row rank. If a right copy exists, apply the same Schur complement identity to $X+bB+cC$. The coefficient of $bc$ gives
$$
                   C_{21}S^{-1}B_{12}=0 .
$$
Since $S^{-1}B_{12}$ is onto, $C_{21}=0$ for all $C\in K$. Removing the common zero rows makes $X$ full row rank. The one-full-row theorem now applies. A left copy gives the same conclusion after taking adjoints in both factors. With neither type of copy the singular mixed-curvature criterion already gives the assertion. This exhausts the cases.

## Additional restrictions on any remaining counterexample

A counterexample would require both minima to have strictly submaximal rank and both to admit a copy on a common side. After simultaneous adjoints take these to be right copies. For each factor the increase in rank can then occur along a single line, with at least one new singular value of order $|t|$ or $|t|^2$.

Indeed, if some $C_{22}\ne0$, the Schur complement above has that nonzero first-order coefficient. Otherwise all $C_{22}$ vanish. There must be some $C_{21}\ne0$, since common zero rows would suffice for the theorem. Taking $H=C+bB$ gives the quadratic Schur coefficient
$$
             -C_{21}S^{-1}(C_{12}+bB_{12}).
$$
It is nonzero for some $b$ by surjectivity. In both cases block elimination uses transformations with uniformly bounded norms and inverses, so the largest new singular value has the stated order. If the same factor admits both a right copy $B$ and a left copy $C$, taking $H=B+C$ gives rank $2r$ along $X+tH$ for small nonzero $t$, since $C_{21}S^{-1}B_{12}$ has rank $r$.

## Scope of the unresolved step

The one-full-row proof uses the bounded inverse of the first marginal to orthogonalize the large Schmidt matrices and to expand its trace power through second order. At a rank-changing minimum the inverse may diverge on the small spectral subspace. For example, with $L$ a left copy, the mixture $(1-s)XX^*+sLL^*$ has trace power $f(X)((1-s)^\alpha+s^\alpha)$, whereas the normalized superpositions $\sqrt{1-s}X+\xi\sqrt{s}L$ have constant trace power for every unit phase $\xi$. Hence the marginal Jensen gap can be of order $s^\alpha$ along a flat family. A bounded-Hessian replacement of that gap at scale $s$ is unavailable. The remaining task is to control those small spectral components together with the mixed perturbation, including a possible left-copy sector. These observations do not decide the unrestricted problem.

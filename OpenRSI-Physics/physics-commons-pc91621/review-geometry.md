# Independent geometry review of PC-91621

I checked `proof.md` at SHA-256
`DB6E55340E767140823CD0A59D010A1FA8D2718E9BAC9569095F308787A6C96D`
against the [question](https://github.com/OpenRSI-Foundation/physics-commons/issues/15879),
[Cao's fixed proof for #16106](https://github.com/gitchw/physics-commons-contributions/blob/4dec2cc3984589d2e5ebd0f03fb569eae4a77aa1/pc91621/proof.md)
and [Umekawa, Ono and Wen, Lemma 4.6(ii)](https://arxiv.org/pdf/2612.45218#page=14).
I found no gap in the theorem under the stated assumptions. The argument keeps both measured totals equal to the original unit. It leaves the unrestricted problem open.

## Crossings and the passage to limits

The uniform domination of all states is equivalent to an interior point in the full mass-one hyperplane for the base norm. Weak-star compactness suffices for both maximizing the upper semicontinuous infimum and attaining the peaks of individual effects. No sequential compactness of the state space is needed.

In the four-map calculation the summed table divided by two has total exactly $v$ and first column $(v+4\eta(f)w)/2$. For each fixed split of $v$ take a convergent subsequence of tables in the finite-dimensional receiver. The resulting inequality holds separately for every split, so maximizing over the splits is valid. UOW (27) contradicts it for every strictly positive limiting parameter.

In (2) each of the four error terms is nonnegative. The crossed form on the first row equals $y_2(e)x_0+y_3(e)x_2$ up to a norm error bounded by a fixed multiple of the first two errors. On the first column replace $y_2(f)$ by $\nu(f)$ with error $y_3(f)$. These replacements use absolute errors even for diverging $\nu(1)$. The two signs force all four nonnegative evaluations to tend to zero. The $11$ entry is bounded since the first column has mass at most a fixed multiple of $\nu(f)\le y_2(1)+y_3(f)$. The exposed ray in the dual kite fixes its limiting direction. Evaluation at $a_2$ kills the potentially unbounded leading row remainder $y_3(e)x_2$ exactly. Evaluation at $a_3$ kills $y_1(f)x_3$ in the column. Both evaluations determine the same scalar. This establishes (3) in the unbounded case.

The proof of (4) uses bounded $\nu$ throughout. Norm closure of the product cone is sufficient by separation in a finite product of copies of $B$. For a fixed kite, compactness of its normalized base gives the weighted corner estimate by splitting at any fixed positive distance from the corners, then letting that distance decrease. The perturbation direction is chosen once from one kite. Rigidity controls the new peak uniformly as $h\to0$, and for each new fixed kite $h$ can decrease slowly enough to absorb both unperturbed errors divided by $h$. The subsequent diagonalization first fixes the kite, including $g$, then makes the approximation and weighted errors small. Only the negative-coefficient loss uses the uniform $\epsilon H$ bound. If $\|b_i\|$ stays above a positive constant, positivity and $\|e-b_2-b_3\|\to0$ imply $y_1(b_i)\to0$. Together with the norm sum and peak evaluation this validates the new use of (3).

## Minimax, clusters and the quotient

The finite-subcover argument requires strict separation of a compact convex image from a closed orthant. Unboundedness of the orthant in every positive direction forces nonnegative coefficients, and division by their sum gives the convex combination. The total discarded weight is at most $1/n$ by the excess over $\lambda$. The positive slack has norm at most $1/(\lambda n^2)$ by domination. Dividing the retained weights by $\lambda$ gives the asserted limits. The uniform cluster estimates follow by contradiction along offending pairs of indices. Evaluating at a representative incurs only a uniform $o(1)$ times a bounded sum of weights. Thus each cluster has weight $1+o(1)$ uniformly, which bounds the number of clusters and justifies fixing $k$ on a subsequence.

The finite-dimensional span $J$ is weak-star closed, and $\pi K$ is compact and contains zero. In Case I, testing $-h$ gives $-r\min_K h\le\max_K h$ whenever $\min_K h<0$. This proves the inclusion with the required sign. The lifted opposite point has $v(f)=(m-r)/(1+m)$. The representative evaluation matrix is uniformly invertible for fixed $k$, hence the total correction to negative coefficients is $o(1)$. It is added to the residual of the second split as required.

In Case II, first extract limits for every **fixed** dyadic penalty. Those limits increase to a number in $[\lambda,1]$. For $L=2^j$ take indices far enough along the extracted subsequence to approximate both consecutive limits within $1/j$, and to make all three class errors less than $1/(jL)$. Then the infimum error can also be made less than $1/j$, and $Lm\to0$ follows by comparison to $L/2$. No uniform convergence of the infima over all penalties is necessary.

For (5) the compact set to separate is $L\pi\operatorname{conv}(\{0\}\cup K)$. The lower support inequality for positive maximum follows by multiplying the defining inequality for $\gamma_L$ by the maximum, using $\gamma_L\ge0$. For maximum zero, $\tau(l)-\gamma_L x(l)\ge\min_K l\ge L\min_K l$. This covers all functionals since each vanishes on $J$. Testing both signs establishes membership. On the near minimizer, $\tau(h)-\gamma_L=-Lm+o(1)$ and $m\xi(1)\le Lm$, as needed. The inverse evaluation matrix gives $\sum |a_i|=O(1+L)$. Consequently the errors multiplied by these coefficients vanish even when the selected original contact has a different peak than the representative. The final application is to (3), which permits growing mass. It gives a contradiction since $y_2(e)\ge\lambda^2-o(1)$.

## Scope relative to the prior

Cao's finite kite result and crossed pairing are essential inputs. The receiver transfer is the one in Cao §6.3. On the measured side that section assumes an exact finite-dimensional base-norm agreement. The present proof never takes such a subspace. The following example distinguishes these hypotheses. It makes no claim about every possible adaptation of the other arguments in the prior.

### A bounded-asymmetry example with no such finite-dimensional subspace

In the real Hilbert space $H=\ell^2$ take a dense sequence of unit vectors $a_n$ on the unit sphere with support in the first $n$ coordinates and $a_{n,n}>0$. To do this, approximate a repeated dense list of finite vectors at sufficiently late indices by adding a small positive last coordinate and normalizing. Fill any gaps by the corresponding basis vector. Take $c_1=1$ and $c_{n+1}=c_n a_{n,n}/8$. Then $\sum_{k>n}c_k<c_n a_{n,n}/2$. In particular,
$$
 \sum c_n t_n a_n=0,\quad \sup_n |t_n|<\infty
 \quad\Longrightarrow\quad t_n=0\ \text{for all }n.
$$
Indeed coordinate $n$ bounds $|t_n|$ by half the supremum.

For small fixed $\epsilon>0$, define a positively homogeneous function on $H$ by $h(0)=0$ and
$$
 h(u)=\|u\|+\epsilon\Phi(u),\qquad
 \Phi(u)=\sum_n c_n\,\frac{\langle a_n,u\rangle|\langle a_n,u\rangle|^{3/2}}{\|u\|^{3/2}}
 \quad (u\ne0).
$$
It is convex and lies between $\|u\|/2$ and $3\|u\|/2$. Indeed each unweighted summand of $\Phi$ has uniformly bounded first and second derivatives on $1/2<\|u\|<2$ by the scalar power rule. The Hessian of $\Phi$ kills the radial direction by homogeneity. On the unit sphere the Hessian of the norm is the identity on the perpendicular space, so the Hessian of $h$ is positive semidefinite for small enough $\epsilon$. Lines through zero obey the slope condition by positivity.

Let $K$ be the weakly compact convex body with support function $h$, given by all $z$ satisfying $\langle z,u\rangle\le h(u)$ for every $u$. The support is attained at $\nabla h(u)$ for $u\ne0$, uniquely by differentiability. The body contains the half ball and lies in the ball of radius $3/2$. Take $B=\mathbb R\oplus H$ with elements acting as affine functions on $K$ and the pointwise cone. This is an order-unit space with norm equivalent to the Hilbert product norm by the two ball inclusions. Separation identifies its states with $(1,z)$ for $z\in K$. It satisfies (1), for instance with center zero and $a=1/4$. Each boundary point is exposed by a supporting hyperplane and uniqueness of support. Two distinct lines through zero give decompositions along distinct pairs of extreme rays without a positive refinement. Thus $B^*$ is not a lattice.

Oddness of $\Phi$ gives $K-K=2\overline{\mathbb B}_H$. For unit $v$ the only pair in $K$ realizing the difference $2v$ is $\nabla h(v),\nabla h(-v)$, with midpoint $\epsilon\nabla\Phi(v)$. The ambient base norm of $(0,v)$ is one. If a finite-dimensional generating ordered subspace $E$ as in Cao §6.3 existed, its section at mass one would lie in an affine plane $z_0+L$, with $L=\{v:(0,v)\in E\}$. Nonsimpliciality requires $\dim L\ge2$. For every unit $v\in L$, attainment of the finite-dimensional base norm would then realize $2v$ by two points of that section. In particular all the indicated midpoints would lie in $z_0+L$.

Choose a two-plane $P\subset L$. On its unit circle the projection to $L^\perp$ of
$$
       \sum_n c_n a_n|\langle a_n,v\rangle|^{3/2}
$$
would be constant, since $\nabla\Phi(v)$ equals $5/2$ times this sum plus a radial term. Group the indices with nonzero projection onto $P$ according to the **line** of that projection. There are infinitely many groups by density. For each such line choose an orthogonal unit vector $v_0\in P$, and parametrize the circle by angle from $v_0$. Take the centered second difference at zero divided by $|s|^{3/2}$ with angular step $s\to0$. Each term for which $\langle a_n,v_0\rangle\ne0$ gives zero in the limit. Terms for the chosen line give twice the corresponding coefficient times $\|\pi_P a_n\|^{3/2}$. Passage through the sum is valid because the derivatives of the scalar powers along the circle are uniformly Hölder of exponent $1/2$, and $\sum c_n<\infty$. Thus for every group $G$,
$$
      \sum_{n\in G} c_n\|\pi_P a_n\|^{3/2}a_n \in L .
$$
These vectors are linearly independent by disjointness of the groups and the bounded-coefficient implication above. This contradicts finite dimensionality. The same midpoint test rules out central symmetry, since it would make the midpoints constant on every circle.

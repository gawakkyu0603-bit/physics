# The first four-dimensional code near the eleven-site pair

This is a partial result for [PC-273](https://openrsi.foundation/openrsi-physics/#commons/p/PC-273). We study the fixed center of [issue 943](https://github.com/OpenRSI-Foundation/physics-commons/issues/943), with the same scale as [Soga, Table 1 and §§6–7](https://github.com/gawakkyu0603-bit/physics/blob/23bf92ab38243bfcd3414e054794942464011c52/OpenRSI-Physics/physics-commons-pc273/lifted-radius/expanded/lifted.pdf). The earlier [19 December supplement](https://github.com/OpenRSI-Foundation/physics-commons/issues/943#issuecomment-7867586196) gave $d_4<0.343939591$. [Zhang and Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/8491) proved $d_4>0.27126$ and exact maximum dimension three throughout the closed $0.09445$ ball. Here we improve the upper bound and determine a restricted distance globally.

## 1. Results

Let $A,B$ be diagonal on $\mathbb C^{11}$. Their entries in order are
$$
\begin{aligned}
a&=(-1-i,3+i,-2+3i,-3-2i,-3+i,3+3i,1-i,-2+3i,-i,-3+i,-3i),\\
b&=(-2i,-1,3+3i,1-2i,2i,-2-3i,i,1+i,2+i,-3-3i,-1+2i).
\end{aligned}
$$
For a four-plane $P$ let $d(P)$ be the minimum of $\max(\|C-A\|_{\rm op},\|D-B\|_{\rm op})$ over complex matrices whose four products $M^*N$ for $M,N\in\{C,D\}$ compress to scalars on $P$. The two errors may vary independently. The identity is absent from the list of errors. Set $d_4=\min_P d(P)$. Compactness on bounded sets gives attainment.

A **disjoint code** here means a four-plane admitting an orthonormal basis with pairwise disjoint coordinate supports. Equivalently, the eleven coordinate projections compressed to the code commute. Indeed, in a joint eigenbasis each compressed projection has at most one nonzero diagonal entry by its rank. Let $d_{\rm dis}$ be the minimum of $d(P)$ over these codes. The perturbations remain arbitrary complex matrices in this minimization.

**Theorem.** The unrestricted distance satisfies
$$
 d_4<0.342201610970707662612856074849.
$$
In particular the supremal radius guaranteeing maximum dimension exactly three is at most $d_4$. For disjoint codes,
$$
 0.350690877498236033793422152833
 <d_{\rm dis}<
 0.350690877498236033793422152834.
$$
There is a unique optimal partition, up to ordering. It consists of
$$
 J=\{8,9\},\qquad I=\{1,4,11\},\qquad
 K=\{2,3,10\},\qquad L=\{5,6,7\}.
$$
Every other partition requires distance **strictly larger than $0.352$**. Unused coordinates may be assigned to any support to make a partition. Consequently a minimizer uses all sites.

**Structure of the improvement.** For a set of sites write a block of dimension $m$ for an $m$-plane supported there. Take orthogonal sums on the indicated disjoint groups. The three rows give exact stationary codes, with distance in the open interval from each printed decimal to that decimal plus $10^{-30}$. The case numbers index the data files.

| Case | Blocks with dimensions | Lower endpoint for $d(P)$ | Index |
|---|---|---|---|
| 2 | $J:1,\ I:1,\ K:1,\ L:1$ | $0.350690877498236033793422152833$ | 4 |
| 0 | $J:1,\ I:1,\ K\cup L:2$ | $0.342229264141114291185678805868$ | 2 |
| 1 | $J:1,\ I\cup K\cup L:3$ | $0.342201610970707662612856074848$ | 0 |

Case 2 realizes $d_{\rm dis}$ and the minimizing code is unique up to diagonal unitary transformations. Case 0 is a strict local minimum of $d(P)$ within its block class, modulo the same symmetry. Case 1 is a strict local minimum among **all** four-planes modulo that symmetry. Global optimality for the last two classes remains open.

The index counts negative real directions on the smooth locus of the equations in §4 where both residuals have all four singular values equal to the common distance. The first row has two such directions mixing $K,L$ and two mixing $I,L$. The second row has two mixing $I$ with $K\cup L$. These give actual decreases of $d(P)$ upon allowing the mergers. The index statement concerns constrained second variation. It does not presume differentiability of the maximum of two operator norms.

The unrestricted upper bound, the interval for $d_{\rm dis}$ and the separation of all other partitions follow already from §§2–3 and [elementary.py](elementary.py), using only Python integer arithmetic. The stationary codes, uniqueness and indices use [check.py](check.py) in addition.

## 2. Frame formulation and three direct upper bounds

Take an isometry $X$ onto the code. Write
$$
 Z=(AX,BX),\quad Y=(Y_1,Y_2),\quad E_j=Y_j-Z_j,\quad
 G=\begin{pmatrix}u&a'+ib'\\ a'-ib'&v\end{pmatrix}.
$$
The exact problem for $d(P)^2$ is
$$
 \min R,\qquad Y^*Y=G\otimes I_4,\quad E_j^*E_j\preceq R I_4\quad(j=1,2).
 \tag{1}
$$
Necessity follows by taking $Y=(CX,DX)$. Conversely take $C=A+E_1 X^*$ and $D=B+E_2 X^*$. This also explains why an upper bound on $d_4$ gives an upper bound on the radius for maximum dimension exactly three. No failure of three-dimensional existence follows.

Each case in [centers.json](centers.json) supplies an integer vector $x$ with common denominator $D_0=2^{160}$ and a vector of multipliers. The first 264 entries of $x$ encode the rows of $(X,Y_1,Y_2)$, in that order within each row, real then imaginary for each complex entry. The last five encode $(u,v,a',b',R)$. For these rational data let $\epsilon=10^{-42}$. The script verifies the stated block supports of $X$, $G\succ (3/2)I$, $R>0$, and
$$
 \|X^*X-I\|,\quad\|Y^*Y-G\otimes I_4\|,\quad
 \|E_j^*E_j-RI\| < \epsilon
$$
by absolute row sums. It also verifies $R<h^2-10^{-40}$ for the respective upper endpoint $h$ in §1.

Replace $X$ by its polar isometry and $Y$ by its polar isometry times $(G\otimes I_4)^{1/2}$. Each replacement changes the operator by less than $\epsilon$. For $Y$ one uses $\|S^{1/2}-T^{1/2}\|\le\|S-T\|/(\sqrt{\lambda_{\min}(S)}+\sqrt{\lambda_{\min}(T)})$ on the two Grams. This follows by solving the Sylvester equation for the difference with the integral of $e^{-t S^{1/2}}(S-T)e^{-t T^{1/2}}$ over $t\ge0$. The polar correction of $X$ preserves the block supports since $X^*X$ is block diagonal. As $\|A\|,\|B\|<5$, both corrected residuals are bounded by $\sqrt{R+\epsilon}+6\epsilon<h$. Equation (1) gives all three direct upper bounds.

## 3. A global certificate over every disjoint partition

We use the scalar completion of a square from [the lifted proof, §6](https://github.com/gawakkyu0603-bit/physics/blob/23bf92ab38243bfcd3414e054794942464011c52/OpenRSI-Physics/physics-commons-pc273/lifted-radius/expanded/lifted.pdf). For each support $S_l$ choose
$$
 H_l=\begin{pmatrix}a&c+id\\c-id&b\end{pmatrix},\qquad
 W_l=\operatorname{diag}(s,t),\quad s,t>0,\quad W_l-H_l\succ0,\qquad
 \sum_{l=1}^4 H_l=0.
$$
The six scalar parameters may depend on $l$. Let $z_j=(a_j,b_j)^T$ and
$$
 q_{lj}=z_j^*\big[W_l-W_l(W_l-H_l)^{-1}W_l\big]z_j.
$$
For the $l$th unit basis vector $v$ and each site $j$, put $y_j=((Cv)_j,(Dv)_j)^T$. Then
$$
 (y_j-z_j v_j)^* W_l(y_j-z_jv_j)-y_j^* H_l y_j
 \ \ge\ q_{lj}|v_j|^2.
$$
Sum over the sites and the four vectors. The $H_l$ terms cancel by scalar compression. The weighted residuals are bounded above by $R\sum_l\operatorname{tr} W_l$. Hence
$$
 R\sum_l\operatorname{tr}W_l\ \ge\ \sum_l\min_{j\in S_l} q_{lj}.
 \tag{2}
$$
The bound even allows the four output pairs of vectors to overlap arbitrarily.

For the winning partition in order $J,I,K,L$, the routine `lower` uses rational multipliers from the third case, correcting the last $H_l$ to make the sum zero exactly. Their provenance is immaterial to (2). Each $q_{lj}$ is rounded down by integer division in the common integer scale. The result exceeds the square of the claimed lower endpoint times the total weight.

Here is the exhaustive check of all other partitions. A singleton at $j$ implies that the combination $b_jC-a_jD$ has norm on the code at most $r(|a_j|+|b_j|)$ when $R=r^2$. Indeed it has that bound on the coordinate vector at $j$, and has constant norm on the unit sphere of the code. Thus $b_jA-a_jB$ has norm at most twice that much on the code. Its fourth smallest diagonal modulus is a lower bound by intersecting the code with the span of the eight largest coordinates. For every $j$ the square of this fourth smallest modulus exceeds $8(44/125)^2(|a_j|^2+|b_j|^2)$, excluding singletons through $0.352=44/125$.

The remaining unordered partitions have sizes $(2,2,2,5)$, $(2,2,3,4)$ or $(2,3,3,3)$. The routine `partitions` chooses each subset by combinations, requiring increasing lexicographic order within equal sizes. It enumerates 56,980 possibilities. Each of the 86 lines in [planes.txt](planes.txt) consists of four sextuples $(a,b,c,d,s,t)$ as in (2). The script verifies all sign and balance conditions. It evaluates the minimum of the rounded scores on every subset by adjoining one site at a time. For each surviving partition, all permutations of the four modes are available. A single strict violation of (2) at $r=44/125$ excludes that partition. Only $J,I,K,L$ survives. Together with §2 this proves the global interval and separation.

## 4. Exact stationary frames

For the remaining statements we isolate real zeros of quadratic systems. In this section $x$ denotes the real vector of 269 **unscaled** variables of §2. Define $F(x)$ by concatenating the Hermitian entries of
$$
 X^*X-I,\qquad Y^*Y-G\otimes I_4,\qquad
 E_1^*E_1-RI,\qquad E_2^*E_2-RI.
 \tag{3}
$$
Take the upper triangle in row order, with real part followed by imaginary part for off-diagonal entries. Thus $F$ has $16+64+16+16=112$ components. Its zero set is the locus mentioned in §1. Let
$$
 J(x)=F'(x),\qquad
 \mathcal L(x,w)=R+w^TF(x),\qquad H(w)=\sum_j w_j F_j'' .
$$
Here $w\in\mathbb R^{112}$. The code builds integer symmetric matrices $F_j''$ by multiplying out (3). For example the imaginary part of $\bar u v$ uses real-imaginary product minus imaginary-real product. The routine `evaluate` gives $D_0^2 F$, $D_0 J$, $D_0 H$ and $D_0^2\nabla_x\mathcal L$ on the rational data.

### Fixing the symmetries

Let $(x_0,w_0)$ be a rational center. Simultaneously multiplying the rows of $X,Y_1,Y_2$ by site phases or multiplying the three frames on the right by a common unitary preserves the problem. Let $L_0$ have rows given by infinitesimal actions at $x_0$, as real vectors. Include the eleven site phases and the usual skew-Hermitian generators of $U(4)$, omitting one diagonal phase per block since the phase of a whole block is already represented by its row phases. For each off-diagonal pair take the real antisymmetric and imaginary symmetric generators with entries of modulus one. The gauge equations are $L_0(x-x_0)=0$. Cases 2, 0 and 1 have respectively 23, 24 and 25 rows in $L_0$.

In the checker, blocks are labeled starting from zero. In case 2 the groups in order are $J,I,K,L$. In case 0 they are $I,K\cup L,J$, with code columns assigned labels $(0,2,1,1)$. In case 1 they are $I\cup K\cup L,J$, with labels $(0,1,0,0)$. Entries in (3) acquire their block labels from their column indices, repeated for $Y$.

We solve for $x,w,\nu$ by setting
$$
 \mathcal T=
 \begin{pmatrix}
 e_R+J(x)^T w+L_0^T\nu\\
 F(x)\\ L_0(x-x_0)
 \end{pmatrix}
 =0,\qquad
 \mathcal T'=
 \begin{pmatrix}
 H(w)&J(x)^T&L_0^T\\
 J(x)&0&0\\
 L_0&0&0
 \end{pmatrix},
 \tag{4}
$$
where $e_R$ picks the last variable. The system has at most 406 variables. Here and below $J(x)$ denotes a derivative and the site set $J$ occurs without an argument.

### Integer checks and existence

All numerical proposals in [check.py](check.py) are rounded to integer matrices with known scales. The arithmetic deciding the tests uses exact integers. For a symmetric matrix $T$ the routine `pd` checks that a proposed congruence $B T B^T$ has positive diagonal dominating the sum of magnitudes of all off-diagonal entries in each row. This proves positive definiteness and in particular forces $B$ to be invertible. The routine uses a floating-point Cholesky factor only to propose $B$.

At $(x_0,w_0,0)$ let $K_0=\mathcal T'$. Using the maximum norm and its induced matrix norm, the checker certifies
$$
 \|\mathcal T\|_\infty<10^{-45},\qquad
 \|B\|_\infty<10^4,\qquad \|BK_0-I\|_\infty<1/4
$$
for a numerical inverse proposal $B$ rounded to multiples of $2^{-44}$. Thus $\|K_0^{-1}\|_\infty<2\cdot10^4$. Each second partial of $\mathcal T$ is bounded by 40 by the coefficient test. In the closed maximum-norm ball of radius $10^{-40}$ about the center, $K_0^{-1}(\mathcal T'-K_0)$ has norm at most $2\cdot10^4\cdot40\cdot406^2\cdot10^{-40}<1/2$. Subtracting $K_0^{-1}\mathcal T$ from the identity is a contraction there, since its displacement at the center is less than $2\cdot10^{-41}$. This defines a unique zero $(x_*,w_*,\nu_*)$ in the ball. The last test for $R$ places $\sqrt{R_*}$ strictly between the two endpoints in the table, accounting for the full displacement.

The zero has exactly the prescribed block form. Indeed the data $(x_0,w_0)$ have vanishing entries between distinct blocks. Independently negate any group of site rows and its corresponding code columns. On $x$ this fixes all within-block entries and changes signs on some off-block entries. On the equations $F$ and their multipliers it acts by the corresponding signs of matrix entries. Each gauge row has a definite sign under the same involution, so $\nu$ transforms by those signs as well. Thus the involution preserves the solutions of (4) and the isolating ball. Uniqueness forces all off-block entries to vanish. Each row of $X_*$ is nonzero by the verified squared norm bound $>1/100$ at the center.

Put $U_0=\binom{J(x_0)}{L_0}$ and $H_0=H(w_0)$. The script checks
$$
 U_0 U_0^T\succ I/200,\qquad \|H_0\|_\infty<20.
 \tag{5}
$$
From this point norms without a subscript on real vectors and matrices are Euclidean and spectral respectively. Replacing $x_0,w_0$ by $x_*,w_*$ changes $J,H$ in spectral norm by less than $10^{-30}$. This follows by bounding each entry change by $40\cdot406\cdot 10^{-40}$ and using the dimension. The generator matrix $L(x_*)$ formed as $L_0$ at the new point changes by less than $10^{-36}$. In particular $L_0 L(x_*)^T$ remains invertible, since $L_0L_0^T\succ I/200$ and the entries of $L_0$ are bounded by 10. Each generator is tangent to $F=0$ at $x_*$ and fixes $R$. Pairing the first line of (4) with these generators gives $\nu_*=0$. This proves genuine stationarity. By (5), $F=0$ and its gauge slice are smooth there. The same invertibility allows us to put nearby frames on the slice by a small symmetry using the implicit function theorem. For frames with $X$ restricted to the stated blocks we can instead use just the within-block generators and corresponding gauge equations, by the same principal submatrix bound.

## 5. What is minimized

The last two groups of $w_*$ define Hermitian matrices $W_1,W_2$ by the real trace pairing on the last two blocks of (3). Their off-diagonal entries are half the real multiplier plus $i$ times half the imaginary multiplier. The checker tests the realification of twice each matrix at the center, giving $W_j(w_0)\succ I/100$. Thus $W_j\succ I/200$. The Hessian $H_*=H(w_*)$ contains only the variables of the three frames and is a direct sum over the sites. Its submatrix on the $Y$ variables alone repeats the same matrix on each site. This matrix exceeds $I/40$ at the center by the test on indices 8 through 23 counted from zero. In particular
$$
 (H_*)_{YY}\succ I/50.
$$

For any feasible point of (1), including the condition $X^*X=I$, put $s_j=RI-E_j^*E_j\succeq0$ and $\Delta=x-x_*$. Stationarity in every variable and exact quadratic expansion give
$$
 R-R_*=\tfrac12\Delta^TH_*\Delta+\sum_j\operatorname{tr}(W_j s_j).
 \tag{6}
$$
For fixed $X=X_*$ this proves a **global** minimum with unique outputs $Y_*$, hence unique $G_*,R_*$. In particular $d(\operatorname{ran}X_*)=\sqrt{R_*}$ for each of the three cases.

More generally the same global lower bound $R\ge R_*$ holds if every row of $X$ is an arbitrary complex multiple of the corresponding row of $X_*$, subject to orthonormal columns. To see this, the frame part of $H_*x_*$ vanishes by stationarity, since the frame dependence of $\mathcal L$ is homogeneous quadratic up to a constant. Its site kernels are complex subspaces by invariance under the site phases. For any proposed row factors $t_j$, the three frames obtained by scaling all rows of the stationary frames by $t_j$ still lie in the kernel. Subtract these frames in the quadratic form of (6) and only $Y$ differences remain. Equality forces the same scaling of $Y$ and $s_1=s_2=0$. We use this below for case 2.

## 6. Local sharpness and the two mergers

Write $U_*=\binom{J(x_*)}{L_0}$. Let $S$ be the coordinate subspace imposing the block patterns of the case on the three frames, leaving the last five variables free. In cases 0 and 2 the test on the principal submatrix labeled `support` proves
$$
 H_0+1000 U_0^T U_0\succ I/4000\quad\text{on }S.
 \tag{7}
$$
In case 1 it proves (7) on the entire space. This yields a strictly positive Hessian at the exact point on the corresponding slice tangent space. Indeed if $U_*d=0$ then $\|U_0d\|\le10^{-30}\|d\|$, and the Hessian changes by less than $10^{-30}$ in norm.

For the restricted cases, we need positivity even when **only $X$** obeys the stated pattern. Use the gauge equations of the within-block generators. A tangent vector satisfying these equations and $J(x_*)d=0$ splits into its part in $S$ and off-block $Y$ entries. The part in $S$ satisfies all the gauge equations and the full linearized equations. This follows by averaging over the independent block sign changes of §4. The Hessian has no cross terms between these parts by the same invariance. The off-block part therefore contributes positively by $(H_*)_{YY}\succ I/50$.

This second-order test on the equations implies strict local minimality for the inequalities in (1). Work in the appropriate gauge. Suppose otherwise and take distinct feasible $x$ tending to $x_*$ with $R\le R_*$. Equation (6) and $W_j\succ I/200$ imply $\sum_j\operatorname{tr}s_j=O(\|\Delta\|^2)$. Consequently $F(x)=O(\|\Delta\|^2)$. Any accumulation point of $\Delta/\|\Delta\|$ is a unit tangent vector satisfying the relevant gauge equations and support restrictions. By (6) the quadratic form on this limit is nonpositive, contradicting the previous paragraph.

The conclusion holds for the distance as a function of the **code alone**. If nearby codes have distance at most $\sqrt{R_*}$, choose frames converging to $X_*$ by projection and orthonormalization, separately on the site groups in the restricted cases. The minimizing outputs stay bounded by (1). Every limit of a convergent subsequence must minimize at $X_*$ and hence equals $Y_*$ by §5. The same holds for $G,R$. After applying the small gauge correction of §4, strict local minimality forces equality to the stationary frame. Thus the only such nearby codes are related by site phases.

For case 2 this also proves global uniqueness modulo these phases. Indeed consider another minimizer for its partition. Each row is necessarily a scalar multiple of the corresponding nonzero row of $X_*$. By §5 its outputs have the same row multipliers $t_j$, and it satisfies the equalities (3). Interpolate by scaling all three frames at site $j$ by
$$
 \sqrt{1-\tau+\tau |t_j|^2},\qquad 0\le\tau\le1.
$$
All Grams in (3), including the residual Grams, interpolate linearly in $\tau$ because the center is diagonal. Interpolate $G$ linearly as well. This preserves $R_*$ and yields feasible disjoint codes. Strict local minimality forces each row norm to remain unchanged for small $\tau$, so $|t_j|=1$ for all $j$. In addition, every disjoint frame on this partition has the global lower bound $\sqrt{R_*}$ by §5. Since this case has distance below $0.352$, §3 excludes all other partitions.

### Negative directions on the equality locus

For case 0 take $m=2$, and for case 2 take $m=4$. The certificate supplies real $269\times m$ matrices $V$ via rounded numerical proposals. With Frobenius norm denoted by $\|\cdot\|_F$, the integer tests give
$$
\begin{aligned}
 &\|V\|_F<3,\qquad \|U_0V\|_F<10^{-9},
       \qquad V^T H_0 V\prec-I/4000,\\
 &H_0+1000 U_0^T U_0+V V^T\succ I/4000 .
\end{aligned}
\tag{8}
$$
In case 0 both columns have only entries joining $I$ and $K\cup L$. In case 2 the first two join $I,L$ and the last two join $K,L$. Joining two groups means an entry has its site in one and its column in the other, in any of the three frames.

Project $V$ orthogonally to $\ker U_*$ to obtain $\widetilde V$. By (5) and the perturbation estimates, $U_*$ has smallest singular value greater than $1/20$. Thus $\|\widetilde V-V\|_F<3\cdot10^{-8}$. Since $\|H_*\|<21$, the compression $\widetilde V^T H_*\widetilde V$ differs from $V^T H_0 V$ in norm by less than $5\cdot10^{-6}$. It is negative definite. The projection preserves the indicated pairs of groups. Indeed the tangent kernel is invariant under the independent block sign changes, and the entries joining a given pair form the common character space with the product of those two signs.

On $\ker U_*\cap\ker V^T$ the last line of (8) gives strict positivity of $H_*$ by the argument following (7). Thus on the gauge slice the index is exactly $m$ with no null direction. In case 1 equation (7) gives index zero with the same nondegeneracy. Off the slice the symmetry directions contribute zero and have no mixed Hessian terms with tangent vectors. This follows by differentiating invariance of $R$ along the symmetry orbits on the equality manifold at a stationary point.

Finally, each projected negative vector integrates to a curve in the equality manifold with just its indicated pair of groups merged. To see this, take the subgroup of block sign changes assigning equal signs to that pair. Its fixed space in the variables imposes the merged block pattern. Restrict the equations $F$ and gauge equations to this fixed space and to their invariant output components. The derivative remains onto the invariant output space, since one can average a preimage under the subgroup. The implicit function theorem gives the curve with the prescribed tangent. Along the curve the first derivative of $R$ vanishes and the second derivative is the negative quadratic form by (6). Equation (1) therefore gives smaller distances of actual codes arbitrarily close to the starting code. This proves the index and merger assertions in §1.

## 7. Reproduction and scope

Keep [centers.json](centers.json) and [planes.txt](planes.txt) beside both scripts. Run with assertions enabled.

```text
python elementary.py
python check.py
```

The first script suffices for the unrestricted upper bound and the exhaustive interval and partition result for disjoint codes. The second also uses NumPy and python-flint for the stationary equations and exact matrix certificates. Changes in floating-point proposals are harmless if all integer checks still pass. The checks establish three isolated stationary solutions in their gauges. They leave open whether a different four-plane outside the certified local neighborhoods lowers the unrestricted distance. The general guaranteed dimension in PC-273 also remains open.

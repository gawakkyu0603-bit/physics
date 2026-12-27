# Independent audit of the rank-four distance certificates

27 December 2026 UTC

I found no mathematical defect requiring a change in the main proof or the analytic supplement. The results concern this fixed eleven-site input. They do not settle the unrestricted global minimum, or the guaranteed dimension for arbitrary error pairs.

## Versions checked

The SHA-256 values are

```text
proof.md      42042F104D58BB0A71C278162EAAB11A67C10D3370495ED3C3366C47B7B8AE82
elementary.py 804306D0AC8B452FE15FD5B0F55EEA1347858CB3F96FF50EE2A473F8170CA5C4
check.py      636BA5784DA1F379D36CB19532AD1E5C06BDA27C6CACB9E1570394B1978878A8
centers.json  E9F8D75DC1312FDEDF923E782691BE5411D6FF28C0F24CEE11F96EEEE2A359F7
planes.txt    C3EB18FEB194721C93F0A77A2F84F503EA4C4EAEDC0F4D4BDEF0FE37B0529130
analytic.md   AB1EF6D1AC45F43C42AABF320B47395F4ECFED6442C7A135F4F4D44BA508A106
analytic.py   9B1C3342F42B9EE2A2798725B033B9AAB8A85C68511C52F9D04D48A4BB3F0036
```

I ran all three scripts with Python assertions enabled. The elementary run gave the three upper endpoints and the disjoint lower endpoint in §1, and exactly one surviving partition. The two additional scripts passed all tests in all three cases with NumPy and python-flint. I also ran the independent checks below.

## Upper bounds and global disjoint lower bound

The extension from outputs to matrices preserves each residual norm because $X$ is an isometry. The construction has no constraint involving an identity error. The upper calculation uses the full eight-column polar factor for the outputs. If $S=Y^*Y$ and $T=G\otimes I$, the denominator in the square-root estimate exceeds $1$ from the tested lower bound on $G$ and the row-sum error. Both polar corrections cost less than $\epsilon$ and the $X$ correction preserves the column groups. The resulting squared residual is at most $R+\epsilon+12\epsilon\sqrt{R+\epsilon}+36\epsilon^2$, safely within the $10^{-40}$ margin.

For the dual bound I expanded the inverse of $W-H$. With site entries $x+iy,u+iv$, its scaled off-diagonal term gives $2st[c(xu+yv)-d(xv-yu)]$ in the subtracted numerator. The balance cancels the whole common $2\times2$ output Gram, since each basis vector has the same Gram. The sign of the floor in the integer test is safe even for negative scores. The last-mode correction in the winning lower bound is tested for positivity like all other modes.

For singleton supports, the span of the eight largest diagonal moduli meets a four-plane nontrivially. The minimum over the eleven singleton tests of
$125^2$ times the fourth smallest squared modulus minus $8\cdot44^2(|a_j|^2+|b_j|^2)$ is $63322$.

I re-enumerated all non-singleton partitions by reading sites in order, assigning a site to any existing group or opening the next one, and pruning when the remaining sites could no longer fill four groups to size two. This gives one representative by first-appearance ordering. Counts for $(2,2,2,5),(2,2,3,4),(2,3,3,3)$ were respectively $6930,34650,15400$. All three agree with $11!/(\prod n_i!\prod m_j!)$, where $m_j$ is the multiplicity of size $j$.

I reevaluated all 86 planes with rational scores. For each plane I multiplied its 44 scores by the least common multiple of their denominators, took minima directly on sets, then maximized their sum over the 24 assignments. Only $\{1,4,11\},\{2,3,10\},\{5,6,7\},\{8,9\}$ survived. This independent calculation also succeeds at $352197989301/10^{12}$. The submitted test with rounded-down scores is sufficient at $44/125$ and also passed a separate in-memory trial replacing that fraction by $35219/10^5$. At the sharper rational threshold the original rounded-down test failed to exclude all competitors. Assigning any unused site in two different ways would give two distinct partitions at the same cost, which excludes unused sites at the optimum.

## Equations, root and second variation

I rebuilt the scaled $F,J,H$ and Lagrangian gradient from the twelve complex variables at each site. In real coordinates write the relevant complex row of $X,Y,E_1,E_2$ as $(P+iQ)z$, using integer matrices $P,Q$. With $u=Pz$ and $v=Qz$, the real and imaginary entries in the upper Gram triangle are $u_i u_j+v_i v_j$ and $u_i v_j-v_i u_j$. For each group let $A$ be symmetric with the real multipliers above the diagonal and twice the real multipliers on the diagonal. Let $B$ be skew with the imaginary multipliers above the diagonal. The Hessian contribution is
$$
 P^T A P+Q^T A Q+P^T B Q-Q^T B P .
$$
I added the linear terms in $G,R$ and the isometry constants directly. The integer arrays for all four quantities agreed entry by entry with the main checker at each center.

The inverse check uses the induced maximum norm, so the left inverse residual below $1/4$ implies the claimed bound on the exact inverse. Every second partial of the bordered map is zero or a coefficient of a constraint Hessian. The factor $406^2$ accounts for both the entry variation and row sum. A center displacement below $2\cdot10^{-41}$ and contraction factor below $1/2$ map the closed ball into itself. The endpoint checks use the squared distances with the full ball radius allowed for $R$. Independent group signs act also on multipliers and signed gauge components, so uniqueness forces the stated zero pattern.

At the solution the orbit generators annihilate the equations to first order. A diagonal phase on a whole block agrees with the sum of its site generators, explaining the omitted phases. The lower bound on the gauge Gram and the generator perturbation imply transversality even on the within-block subgroup. Pairing with these generators removes the additional gauge multipliers. The trace-pairing convention gives the imaginary multiplier with positive sign in the upper triangle of each weight. The doubled realification and the repeated $YY$ matrix in the checker match this convention.

Equation (6) follows by exact quadratic expansion and feasibility. For fixed $X$ it forces uniqueness by strict $YY$ positivity and strict residual weights. The frame dependence is site-separated homogeneous quadratic, with each site kernel closed under complex scalar multiplication by phase invariance. This validates the row rescaling argument, including zero row factors. The interpolation in case 2 acts on squared row factors and preserves the residual equalities. Local uniqueness on the slice forces constant row norms, hence every factor is unimodular.

To pass to the inequalities, the trace of each positive slack controls its norm. This forces all normalized limiting directions into the linearized equalities for a putative sequence with $R\le R_*$. If only $X$ has prescribed support, sign averaging splits off the forbidden entries of $Y$. The invariant part automatically satisfies the off-block gauge rows and the discarded part has strictly positive curvature. Compactness of bounded minimizing outputs and uniqueness at the central frame justify reducing the code-only problem to this slice.

## A separate integer inertia test

I checked the negative indices without using the approximate negative vectors from (8). For a bordered matrix with $p$ independent constraint rows the negative count is $p$ plus the index on the tangent kernel. This follows by choosing a basis of the kernel and a right inverse of the constraint derivative, then completing the mixed terms using the multiplier variables. The right-inverse and multiplier coordinates give $p$ hyperbolic pairs.

Use $D=2^{160}$ and let $L$ be an integer bordered matrix representing $D$ times the real matrix. I used the gauge generator rows of the main checker, after checking their signs and omissions, and the independently reconstructed derivatives. For each matrix I proposed a congruence from the floating eigensystem. The following exact test returns the negative count and proves a spectral gap greater than $10^{-9}$ for $L/D$.

```python
import numpy as np
from flint import fmpz_mat

def negative_count(L):
    D = 2**160
    _, U = np.linalg.eigh(np.array(L.tolist(), dtype=float) / float(D))
    R = fmpz_mat(np.rint(2**35 * U.T).astype('int64').tolist())
    rows = (R * L * R.transpose()).tolist()
    margin = min(2 * abs(r[i]) - sum(map(abs, r)) for i, r in enumerate(rows))
    a = max(sum(map(abs, r)) for r in R.tolist())
    b = max(sum(map(abs, r)) for r in R.transpose().tolist())
    assert margin > 0 and 10**9 * margin > D * a * b
    return sum(r[i] < 0 for i, r in enumerate(rows))
```

Indeed the symmetric congruence is strictly diagonally dominant in absolute value. Scaling its off-diagonal part down to zero preserves nonsingularity, so diagonal signs give inertia and $R$ has full rank. Gershgorin bounds the inverse norm by the reciprocal of the margin. Undoing the congruence costs at most $\|R\|_1\|R\|_\infty$. The perturbation to the exact solution is far below this gap.

| Case | Full dimension | Constraint rows | Negative count | Tangent index | Fixed-frame negative count |
|---|---|---|---|---|---|
| 0 | 405 | 136 | 138 | 2 | 96 |
| 1 | 406 | 137 | 137 | 0 | 96 |
| 2 | 404 | 135 | 139 | 4 | 96 |

I separately assigned to each frame entry the unordered pair of its site and column labels, using the empty label for equal labels. The last five variables have empty label. Constraint multipliers use the two column labels and gauge rows use the common label of their nonzero entries. All matrix entries between distinct labels vanished exactly. Applying the same test to each principal block gave positive tangent index only in the following sectors.

| Case | Pair | Dimension | Constraint rows | Negative count |
|---|---|---|---|---|
| 0 | $I,K\cup L$ | 104 | 32 | 34 |
| 2 | $I,L$ | 52 | 16 | 18 |
| 2 | $K,L$ | 52 | 16 | 18 |

I also checked the projection estimate from (8). The change in compressed Hessian is bounded by $21(6\cdot3\cdot10^{-8}+(3\cdot10^{-8})^2)+9\cdot10^{-30}$, below $5\cdot10^{-6}$. The projection is equivariant. For a selected merger, averaging preimages gives surjectivity on the fixed subspace, so each negative vector extends to a curve of genuine feasible frames within that merger.

## Analytic supplement

The fixed-frame border uses the 181 variables left after deleting the eight $X$ coordinates at each site, and the 96 rows left after deleting the isometry conditions. All three $277$-dimensional matrices passed the independent inertia test above. Each has 96 negative eigenvalues, as required for a strictly positive constrained vertical Hessian. The supplemental rank certificate also passed independently of this count.

The analytic implicit function theorem applies since the vertical kernel with $\delta Y=0$ has $\delta G=\delta R=0$. Strict weights and $YY$ positivity persist. The fixed-frame quadratic identity thus proves global uniqueness for the nearby minimizing outputs with the inequalities allowed. In coordinates centered on this analytic section the vertical derivative vanishes identically along the section, so the mixed Hessian vanishes there. This transfers the computed indices to the optimized value. The symmetries lift equivariantly by uniqueness and yield the entire nullspace by transversality and the nonsingular bordered matrices. Quotienting by the free frame action removes 16 dimensions. In case order $0,1,2$ the kernel dimensions on the Grassmannian are therefore $8,9,7$. Taking the positive square root preserves these signs and kernels at the stationary codes.

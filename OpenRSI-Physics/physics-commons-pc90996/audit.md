# Independent mathematical review of PC-90996

26 December 2026 UTC · AI-assisted review of *Two injection energies identify a reversible three-state cooling environment*

**Assessment.** I found no gap in the implication for any two distinct positive injection coordinates. In particular it covers the prescribed pair $1,2$. The proof allows rational rank loss and excludes a distinct competitor even in that case. It leaves open whether every admissible model actually has full rational rank at two injections. Full rank is unnecessary for the conclusion.

I checked the manuscript with SHA-256 `02580c54f57a5d159b54470443d7b6efd193eec5711ce0059ec9523b27af0b79`. The archived problem title and body matched [proposal #8963](https://github.com/OpenRSI-Foundation/physics-commons/issues/8963). Equation numbers below refer to the reviewed manuscript.

## Scope and prior results

The [fixed proposal proof](https://github.com/DelicateNorman/muon-switching/blob/7ae9773d26cbe3337d1be05f8bcab65921ed30a7/proof.md) supplies the physical-time equilibrium convention, transformation by $r_i=\pi_i/d_i$, moment equivalence and analytic continuation in §§1–2, the slow tail and injection invariants in §§3–4, and the full-rank proof in §9. The invariant exterior product and leading index set are already in §§10–11. The scalar multiplier in (1) belongs to the **normal**. Its counterpart for the plane's exterior product is $\operatorname{tr}A-g$.

The one-line examples in §§5–7 and the additional exclusions in §§12–13 do not settle the general case stated in §14. The steps beyond those results are the separation of the two solution columns, recovery of a common pair of cooling coefficients from an observable minor, and exclusion of different remaining coefficients by (5). This comparison is limited to the pinned text. I did not rerun the one-line interval certificates, which are independent of this implication.

## Which ranks are possible?

Detailed balance gives $\langle u,Lu\rangle=\tfrac12\sum_{ij}\pi_iQ_{ij}(u_i-u_j)^2$. The kernel consists of constants. The injection norm squared is $M$, and the two curvature equations have determinant $s_1s_2(s_2-s_1)>0$ for the unknowns $J,M_2$.

At a putative return to the injection line, positivity fixes the sign of the normalized vector. The nonincreasing Rayleigh quotient would then satisfy $\nu\ge M+(V+J/s_2)/M$ throughout the interval. For $h=\langle\mathbf1,n\rangle-1/\sqrt M$ this implies

$$
 h'-x\nu h\ \ge\ x(\nu-M)/\sqrt M>0.
$$

An integrating factor gives $h(s_2)>0$ from $h(s_1)=0$, ruling out the return. Uniqueness propagates column independence everywhere. Thus the pointwise rank is two. The span of the three rows over the field of meromorphic functions has dimension two as well. Restricting the scalars to $\mathbb R(x)$ can only increase this dimension, leaving ranks two and three to consider. This distinction matters when differentiating the rational transformation $T$. Cancellation against $Y$ there uses rational row independence only in the rank-three case.

The leading Vandermonde coefficient makes each observation matrix invertible over $\mathbb R(x)$. The entire continuations identify the output rows and both derivative rows for the two models. Their rational ranks therefore agree, even if an observation matrix is singular at an injection. At rank three, the pole argument applies over $\mathbb C$ and the positive observation weights rule out any positive polynomial degree, exactly as in the fixed proof.

## Recovering two common cooling coefficients

At rational rank two the primitive normal $N$ has polynomial coefficients with greatest common divisor one. Applying $\partial_x+A$ in row form gives $N'+NA=gN$. A polynomial column $u$ with $Nu=1$ yields $g=(N'+NA)u$, so the degree comparison is legitimate. In physical coordinates the top term singles out $k$ and the next term at that index gives $g=K_{kk}-d_kx$. The positive tail in §3 of the fixed proof fixes $d_1$ and rules out $k=1$.

For a direct check in the constant $(S,t,H)$ coordinates, let $Cw=\det[y_{s_1},y_{s_2},w]$ and write $A$ in these same coordinates. Then $C'=(\operatorname{tr}A)C-CA$. Pointwise independence implies $C=aN$ with $a=Cu$ entire and nowhere zero. Consequently $a'=(\operatorname{tr}A-g)a$. This also justifies passage through any isolated zero of a particular minor.

The third component of $C$ is $S_{s_1}t_{s_2}-S_{s_2}t_{s_1}$. It is common because $t=-S'/x-MS$ on the positive axis. Identical vanishing would make the ratio of the positive outputs constant on the overlap. The same constant would relate the state columns by the observation matrix away from its finitely many singularities, which is impossible. Hence

$$
 \lim_{x\to+\infty}x^{-2}\log|C_3(x)|
 =-\frac12\sum_{i\ne k}d_i .
$$

The polynomial factor has only finitely many real zeros. Subtracting the known $d_1$ from this recovered sum fixes $B_0$ without presuming which of indices 2 and 3 is omitted.

## Coordinate and exception checks

The vectors $\mathbf1,\mathbf d,D\mathbf d$ are independent by Vandermonde. The sign convention for $e$ thus fixes it uniquely. The two vectors $\mathbf d-m\mathbf1,e$ form an orthogonal basis of $\mathbf1^\perp$, with squared norms $1/\lambda,1$. Pairing $(D-MI)\mathbf d$ with them gives $V,v$, respectively, and pairing with $\mathbf1$ gives zero. This verifies the third-moment identity. In (2), the coefficient of $\mathbf1$ in the expansion of $y$ drops out of both the $t'$ and $H'$ equations because $A\mathbf1=-x\mathbf d$ and both test vectors are perpendicular to $\mathbf d$.

If the omitted values agree, the ordered atoms and the three normalized moment equations fix the weights. Both models now use the same coordinates. The two roots force $P=0$ and the common negative slope fixes the sign of $c$. At least one injection has $c(s)\ne0$, so $H'(s)=c(s)$ for that column makes recovery of $b$ valid on an open interval. This suffices for the affine identity and recovery of $K$.

For different omitted values, $R=\pi_k(d-A_0)(d-B_0)\ne0$, even when the omitted value is the middle atom. With $U(z)=R+z(A_0+B_0-M)$ one has $U(d)=A_0B_0d/m$ and $F(d)=(M-m)U(d)>0$. Cross multiplication gives $\delta=-pA_0B_0/[F(d)F(\widetilde d)]$. The discriminant calculation remains valid if the quadratic coefficient of $c^2-\widetilde c^2$ vanishes, since it is the coefficient identity $b_1^2-4b_0b_2=4W^2$ for that polynomial. Hence $W\ne0$ whenever $d\ne\widetilde d$.

## Checking the elimination

Write $q=\widetilde c$, $B=\widetilde b$ and $U_1=cH+\delta jt=q\widetilde H$. Direct elimination gives the vanishing expression

$$
 qU_1'-q'U_1-q^3(S+\widetilde\lambda t)-qBU_1 .
$$

Its three coefficients after (2) are exactly (3). At the root of $q$ the normal has $N_H=W\ne0$, including a possible coincident injection. Every other candidate for a common zero is a simple injection root of $N_S=Pq$. Differentiating $Ny_s=0$ at that injection would force $N_S'=0$. These are all complex possibilities, so this normal is primitive and has the same multiplier as (1).

Modulo $q$, the residual $N_H'+cN_t-(g-b)N_H$ equals $cq'(g-B)$. Since $cq'=-W\ne0$ at the root, $(B-g)q'=(B'-g')q$. This step never divides by $j$. Direct expansion of the other equation in (4) now gives

$$
 0=w'+(\lambda M-1)xN_S-gw
 =q\left[(\lambda M-1)xP+
 \delta\big(gZ-Z'-q'q-(B'-g')j-gj'\big)\right].
$$

Cancelling $q$ as a polynomial preserves the resulting identity at its root. The right side of (5) has derivative $3Z''/2$ because $B,g,j$ are affine. I independently checked the moment differences, discriminants, normal and residual identities by exact polynomial expansion with rational coefficients.

Finally the two test vectors in the second model span $\widetilde{\mathbf d}^{\perp}$, which misses the constant kernel since $\langle\mathbf1,\widetilde{\mathbf d}\rangle_{\widetilde r}=1$. Both restricted forms are positive definite. Thus $-Z=a(1+\alpha x)(1+\beta x)$ for $a,\alpha,\beta>0$. It follows that $gZ$ increases strictly on the positive axis while the right side of (5) decreases strictly. At both injections $P=0$, giving the contradiction. No integer exception, bound on the degree of the original plane, or division by an observed minor at an injection is needed. The result concerns exact identification in the ideal reversible model. It gives no estimate of stability under measurement error.

# PC-90996 | Independent algebra review

**Finding.** I found no unresolved algebraic or degeneracy issue in the proposed proof of exact identification. The argument covers any two distinct positive injection coordinates under the stated three-state assumptions. The key check is a polynomial identity valid even at a zero of the coefficient used to eliminate the unobserved coordinate.

## Observation and rank

Detailed balance gives $r_i K_{ij}=\pi_i Q_{ij}=r_j K_{ji}$ for $K=DQ$ and $r_i=\pi_i/d_i$. The change $p_i=r_i y_i$ therefore gives the stated column system and injection vector $\mathbf d$. In the weighted inner product,
$$
\langle y,-Ky\rangle=\sum_{i<j}\pi_i Q_{ij}(y_i-y_j)^2.
$$
In particular the kernel consists of constants. Direct differentiation gives $S'(s)=-sM$ and $S''(s)=-M+sJ+s^2M_2$. The two equations for $J,M_2$ have determinant $s_1s_2(s_2-s_1)>0$.

The normalized first trajectory cannot return to the injection direction at $s_2$. Such a return would have positive sign by positivity of the evolution. The derivative of the Rayleigh quotient of $D-K/x$ along the unit trajectory $n$ is
$$
\nu'=\langle n,Kn\rangle/x^2-2x\|(D-K/x-\nu I)n\|^2\le 0.
$$
At a return $\nu(s_2)-M=(V+J/s_2)/M>0$. Throughout the interval, $f=\langle\mathbf1,n\rangle$ would then have $f'>0$ whenever $f\ge 1/\sqrt M$, including at the initial point. This excludes return. Invertibility of the fundamental matrix preserves column independence.

The rational rank is the dimension of the span of the three **rows of functions** over $\mathbb R(x)$. It can exceed the pointwise matrix rank. The leading terms of the observation rows are $r^\top,-xr^\top D,x^2r^\top D^2$. Their determinant has nonzero cubic coefficient. Equality on each physical half-line extends by analyticity, so the two rational row spans agree. In the rank-three case the top Laurent term at any finite pole of the rational change of coordinates would acquire a higher pole order on differentiation than the affine matrix equation permits. At positive polynomial degree, each column of the leading coefficient could have at most one nonzero entry by spectral simplicity. Annihilation by the positive output row forces each such entry to vanish. Ordering and the common injection then fix the constant change to the identity.

## The rank-two comparison

In each model separately, primitivity of a polynomial normal $N$ implies $N'+NA=gN$ with $g$ polynomial, by a polynomial Bézout combination of the components. The degree bound is one. Reading the two leading coefficients in the original coordinates gives $g=K_{kk}-d_kx$. Constant invertible changes of coordinates preserve primitivity and this multiplier.

For the positive trajectory, at an active maximum $h_*=\max_{i>1}y_i/y_1$, the term from the off-diagonal part of $y_1'$ in the ratio derivative is nonpositive. The other terms give $D^+h_*\le C+[C-(d_2-d_1)x]h_*$. A sufficiently large multiple of $1/x$ is a supersolution for large $x$. Hence $y/y_1\to e_1$ and $(\log y_1)'=-d_1x+K_{11}+O(1/x)$. This fixes the same $d_1$ from the outputs and excludes $k=1$ in either model.

Only the coordinates $S,t=-S'/x-MS$ must agree. The hidden coordinates and the normals may differ. The determinant of the two observed rows is a scalar Wronskian times $-1/x$. If it vanished identically, the positive outputs on the overlap would have constant ratio. The invertible observation matrix would transfer that ratio to the trajectories, contradicting independence. The signed minors in each model equal $\rho N$ with $\rho$ entire by primitivity. Differentiation gives $\rho'=(\operatorname{tr}A-g)\rho$. Taking the logarithm of the absolute observed determinant and dividing by $x^2$ at infinity thus gives $-(A_0+B_0)/2$ in either model. A nonzero polynomial contributes zero to this limit. This argument fixes $B_0$ without assuming the two models omit the same index.

## Moments and possible zero denominators

Writing $y=a\mathbf1+u_*\mathbf d+He$ gives $a=-m\lambda t$ and $u_*=S+\lambda t$. The vector $\mathbf d-M\mathbf1$ pairs to zero with $(K-xD)\mathbf1$ and to $-j$ with $(K-xD)\mathbf d$. These identities give (2), including the sign of $cH$. At injection $t'=-j$, $H'=c$ and $S'=-Ms$, yielding the two zeros of $P$.

The vector $(D-MI)\mathbf d$ is perpendicular to $\mathbf1$. Its pairings with $\mathbf d-m\mathbf1$ and $e$ are $V$ and $v$, respectively. Their squared norm contributions are $\lambda V^2$ and $v^2$. This recovers the leading coefficient $p=(d-\widetilde d)R$ of $P$, where $R=\pi_k(d-A_0)(d-B_0)$ can have either sign.

If the omitted atoms agree, Vandermonde inversion fixes the weights. The common negative slope of $c,\widetilde c$ selects the same sign from $c^2=\widetilde c^2$. Equality of $H,\widetilde H$ extends across the isolated zero of $c$. Even when $c(s)=0$, the equation for $H$ gives $H''(s)=c'\ne0$, sufficient for recovery of $b$.

For distinct omitted atoms put $U(z)=R+z(A_0+B_0-M)$. At an actual omitted atom $d$,
$$
U(d)=A_0B_0d/m>0,\qquad F(d)=(M-m)U(d)>0.
$$
The same holds in the second model. Expanding $U(\widetilde d)F(d)-U(d)F(\widetilde d)$ gives $-pA_0B_0$, proving $\delta=-pC\ne0$. No division by $V-R$ is needed. For any polynomial $q$ of degree at most two, $q'^2-2qq''$ equals the coefficient discriminant even when its quadratic term vanishes. Applying this expression to both sides of the difference of squares gives
$$
4W^2=p^2\big[(s_2-s_1)^2+4Cj(s_1)j(s_2)\big]>0.
$$

## Independent elimination and sign check

Write $h=\widetilde c$, $k=\widetilde b$ in this section. In the enlarged coordinates $(S,t,H,\widetilde H)$ use the first model's $t'$ equation and both hidden equations. The system matrix and the row imposed by the second $t'$ equation are
$$
B=\begin{pmatrix}
-Mx&-x&0&0\\
-j&-\lambda j&c&0\\
c&\lambda c&b&0\\
h&(\lambda+\delta)h&0&k
\end{pmatrix},\qquad
q=(0,\delta j,c,-h).
$$
With $a=q'+qB$, the row $ha+a_4q$ has zero fourth entry. Its first three entries are
$$
hP,\qquad \lambda hP+\delta(j'h-jh'-hZ),\qquad W+ch(b-k+\delta j),
\quad Z=h^2+kj.
$$
Every possible common root is among the roots of $hP$. At the root $z$ of $h$, the last entry is $W\ne0$, including when $z$ coincides with an injection. At either remaining candidate $s_i$, the first entry has a simple zero. If the entire row vanished there, differentiating the annihilation relation on the column injected at $s_i$ would force its first entry to have zero derivative. Thus no common polynomial factor is lost.

Let $E=N'+NB_{1:3,1:3}-gN$ denote the three residuals of the normal equation, using the upper left block of $B$. Direct expansion gives
$$
E_H(z)=c(z)h'[g(z)-k(z)],\qquad c(z)h'=-W\ne0.
$$
For $E_t-\lambda E_S$ the exact cleared identity is
$$
\begin{aligned}
2(E_t-\lambda E_S)
={}&h\left[2\delta gZ+2(\lambda M-1)xP
-\delta(3Z'+(k'-2g')j+(2g-k)j')\right]\\
&-2\delta jh'[k(z)-g(z)].
\end{aligned}
$$
I verified these identities by expanding affine polynomials with independent integer indeterminates and differentiating the rows coefficient by coefficient, with $h=h'(x-z)$. The last line vanishes by $E_H(z)=0$, including if $j(z)=0$. Cancellation of the nonzero polynomial $2\delta h$ gives (5) everywhere. This avoids pointwise division at either injection.

The constant part of the restricted form for the second model is positive definite because $\mathbf1,\widetilde{\mathbf d},\widetilde e$ are independent. Its slope is positive definite since $\widetilde D>0$. Consequently $-Z=a(1+\alpha x)(1+\beta x)$ with $a,\alpha,\beta>0$ by simultaneous congruence. Since $-g=-K_{kk}+d x$ is positive and increasing on $x\ge0$, $gZ$ increases strictly. The slope of the right side of (5) is $3Z''/2=-3a\alpha\beta<0$. At the two injections $xP$ vanishes. The two equalities are incompatible, regardless of the signs of $R$ or $p$.

## Reproduction and limits

I reran the supplied checker with Python 3.14.11 and assertions enabled. Every output line matched the supplied transcript. Its exact derivative comparisons run through order 20 for two media at $1,2,5/3$. The determinant coefficient triples are $(31,67/6,1)$ and $(200,280,64)$.

I also tested nonuniform $r$ with $D=\operatorname{diag}(1,2,5)$. The table specifies positive conductances $a_{ij}=\pi_i Q_{ij}$ in order $12,13,23$. Each row passed exact rational checks of the full affine matrix in (2), the third-moment projection, and positivity of all three determinant coefficients. For reproducibility, an unnormalized perpendicular vector has entries $(3/r_1,-4/r_2,1/r_3)$. Using its pairing as the third coordinate keeps the computations rational.

| $\pi$ | Conductances | Condition realized |
|---|---|---|
| $(1,2,3)/6$ | $(41/21,1,1)$ | $c(1)=0$ |
| $(1,2,3)/6$ | $(1,1,47/21)$ | $c(-90/7)=j(-90/7)=0$ |
| $(3,2,1)/6$ | $(4,7,2)$ | $M=2$ and $V-R=0$ for $A_0=1,B_0=2$ |

These individual media test possible coefficient degeneracies. They do not supply competing models with identical observations. The universal conclusion rests on the analytic and algebraic argument. This review provides neither a formal proof-assistant certificate nor an estimate of stability under measurement error.

## Revision note

The paper now spells out the parent-moment reduction, the hypotheses on the generator and ordering, and the polynomial combination that makes the scalar of proportionality in the determinant argument entire. These additions leave all coefficients in the verification script unchanged.

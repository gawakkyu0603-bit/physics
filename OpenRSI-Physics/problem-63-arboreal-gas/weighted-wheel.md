# Sharp Rayleigh-difference bounds for weighted wheel forests

Let $W_n$ have hub and $n\ge3$ cyclic rim vertices. Give spoke $i$ activity $x_i>0$ and rim edge $i\to i+1$ activity $y_i>0$. Give each spanning forest weight equal to the product of its selected activities (isolated vertices allowed). With all $2n$ activities independently variable, we determine the sharp lower envelope of each type of Rayleigh numerator as a function of the rim activities. We also identify the full interval of universal negative correlation after introduction of an independent multiplier for the complete rim. The qualitative strict sign on weighted graphic wheels follows indirectly from earlier three-terminal and seven-vertex results, as detailed in [the priority comparison](priority-and-scope.md). The requested positive covariance for genuine graph forests remains open.

## Transfer formula and complementing rim edges

Put $t_i=1/y_i$, $Y=\prod y_i$, and

$$
E=\begin{pmatrix}0&1\\0&0\end{pmatrix},\quad
C=\begin{pmatrix}1&0\\1&0\end{pmatrix},\quad
U_i=I+x_i E,\quad T_i=I+t_i C.
$$

For the forest polynomial $Z$, Bado's multivariate transfer formula is equivalent to

$$
F=Z/Y=\operatorname{tr}(U_1T_1\cdots U_nT_n)-2.
$$

Here is a direct check. Expand multilinearly in the $t_i$, which mark *missing* rim edges. With no missing rim the constant term is $\operatorname{tr}\prod U_i-2=0$. With at least one missing rim the circle decomposes into paths. Rank-one insertions $C=uv^\top$, $u=(1,1)^\top,v=(1,0)^\top$, split the trace into a product of $v^\top(\prod_{j\in P}U_j)u=1+\sum_{j\in P} x_j$ over the paths. Each component can choose at most one spoke. This enumerates exactly the legal forests, with every weight counted once.

For distinct variables $z,w$ use $\Delta=F_zF_w-FF_{zw}$. Multiaffinity makes $\Delta$ independent of $z,w$, so evaluate at $z=w=0$. The covariance of the indicators for these *variables* is $-zw\Delta/F^2$. Both spoke variables mark presence. Both rim variables mark absence. Thus equal-type edges require $\Delta>0$ and a mixed pair requires $\Delta<0$.

Write cyclic products of the unmarked matrices as $A=(\begin{smallmatrix}a&b\\c&d\end{smallmatrix})$, $B=(\begin{smallmatrix}e&f\\g&h\end{smallmatrix})$, with determinants $D_A,D_B$. Products of $U,T$ have nonnegative entries, positive diagonal entries and determinant $\prod(1+t_i)\ge1$. The empty product is $I$.

### Two spokes

The trace has form $\operatorname{tr}[(I+zE)A(I+wE)B]-2$. Direct expansion gives

$$
\Delta=c^2D_B+g^2D_A+2cg.
$$

The two cyclic arcs between distinct spokes each contain a rim factor $T_i$, hence both $c,g>0$.

### Two rims

Use the same cyclic form with both insertions $C$; conjugate all matrices by $P=(\begin{smallmatrix}1&0\\1&-1\end{smallmatrix})=P^{-1}$ so $PCP=\operatorname{diag}(1,0)$. In this paragraph let $a,b,c,d,e,f,g,h$ denote the entries *in that basis*. Expansion gives

$$
\Delta=bcfg-aedh+2ae
=2ae-D_AD_B-D_Afg-D_Bbc.
$$

For an original product $M$ of the nonnegative factors, the top left entry of $PMP$ is the first component of $M(1,1)^\top$, at least $\det M$: from the right, every $T$ multiplies the first component by its determinant and every $U$ adds a nonnegative term. The top right entry of $PMP$ is $-M_{12}\le0$. Its bottom left entry is the difference of the two components of $M(1,1)^\top$. It is nonnegative since $T$ preserves the difference and $U$ increases it. Hence $a\ge D_A,e\ge D_B$, $bc,fg\le0$. In particular $\Delta\ge D_AD_B>0$.

### One spoke and one rim

Use original coordinates throughout this paragraph. The trace takes the cyclic form $\operatorname{tr}[(I+zE)A(I+wC)B]-2$, where the distinguished spoke precedes $A$. Direct expansion gives

$$
\Delta=2e(c+d)-D_Ae(e-g)-D_Bd(c+d).
$$

We claim $D_A d\ge c+d$, $D_B(e-g)\ge e$. For the first, define $R=D_A d-c-d$, initially zero. Appending $T(t)$ on the right multiplies $R$ by $1+t$; appending $U(x)$ adds $xc(D_A-1)\ge0$. For the second, build $B$ by prepending matrices on the left. Put $S=D_B(e-g)-e$. Prepending $T(t)$ multiplies $S$ by $1+t$; prepending $U(x)$ adds $xg(D_B-1)\ge0$.

By the alternating word of the wheel, $A$ consists of zero or more pairs $TU$, and $B$ of zero or more pairs $UT$. Their pair counts sum to $n-1$. A first $TU$ makes $R>0$ by the second step, and a first $UT$, built from the right, makes $S>0$. With all positive activities at least one block is nonempty. Therefore

$$
\frac{D_A(e-g)}{c+d}\frac{D_Bd}{e}
=\frac{D_Ad}{c+d}\frac{D_B(e-g)}e >1.
$$

The two factors on the left are positive. Their sum exceeds two by arithmetic-geometric mean, and division of the displayed expression for $\Delta$ by $e(c+d)>0$ gives $\Delta<0$. Complementing the rim indicator reverses this sign for the claimed covariance. This completes all edge pairs.

The theorem excludes wheels of arbitrary size and arbitrary positive edge activities as candidates for a positive covariance. It leaves the forest conjecture on general graphs open and supplies no official counterexample. Bado proved strict negativity at unit weights on every wheel and gave the underlying multivariate transfer formula. Wagner previously reported the arbitrary-weight property for one fixed wheel. [Bado](https://doi.org/10.1016/j.spl.2026.110960)

## Sharp interpolation from the wheel to its whirl

Give the single additional configuration consisting of the entire rim and no spokes weight $\lambda Y$, with $\lambda\ge0$. For each fixed $n\ge3$, every pair of distinct edges has strictly negative covariance at every positive choice of all edge activities **if and only if $\lambda\le1$**. In particular the independent-set measure on every wheel and every rank-$n$ whirl is strictly Rayleigh in the sense of strict pairwise negative correlation under all positive external fields. At $\lambda=1$, relaxing the graphic matroid's rim circuit-hyperplane adds exactly the missing rim configuration; this identifies the support with the standard whirl.

Indeed the normalized polynomial is now $\operatorname{tr}\prod U_iT_i-\kappa$, $\kappa=2-\lambda$. In each of the three expressions above for $\Delta$, the explicit coefficient 2 originating from the constant trace correction becomes $\kappa$. All other terms remain unchanged. For $1\le\kappa\le2$ the two-spoke formula is positive. The two-rim formula is bounded below by $\kappa ae-D_AD_B$. In each arc of the rim–rim decomposition there is at least one unmarked spoke factor. Its positive $x$ strictly increases the first coordinate of the positive vector propagated from $(1,1)^\top$. All rim factors multiply that coordinate by their determinants. Hence $a>D_A$, $e>D_B$, giving strictness even at $\kappa=1$. For the mixed pair, the same arithmetic-geometric mean argument proves that the sum of the two positive terms exceeds 2, hence exceeds or equals $\kappa$ strictly.

Conversely take any two distinct rim edges and initially set *every* spoke activity to zero. In the conjugated rim–rim basis each arc is diagonal with entries $(D,1)$, so $\Delta=(\kappa-1)D_AD_B=(1-\lambda)D_AD_B$. For every $\lambda>1$ this is strictly negative. Continuity preserves strict negativity for sufficiently small positive spoke activities, including common rational choices for all such activities and unit rim weights. The two present-rim indicators then have strictly positive covariance. This sharpness example is for the enlarged support, not a counterexample to the official forest question.

An alternate expression for the mixed result avoids a cancellation between large positive numbers. With $R=D_A d-c-d,\ S=D_B(e-g)-e$, set $u=D_A(e-g)/(c+d),\ v=D_Bd/e$. Then

$$
 -\Delta/[e(c+d)]=(\sqrt u-\sqrt v)^2+
 2\{\sqrt{(1+R/(c+d))(1+S/e)}-1\}+\lambda .
$$

The recurrence in the mixed proof produces $R,S$ as nonnegative polynomials in the positive activities $x,t$, at least one strictly positive. This gives an explicit quantitative covariance certificate for an arbitrary pair of activities.

An independent internal reviewer supplied a rational positivity identity eliminating the square roots. Set $Q=e(c+d)$, $H=D_Ae(e-g)$, $K=D_Bd(c+d)$. Then $\Delta=(2-\lambda)Q-H-K$ and $HK=Q(c+d+R)(e+S)$, whence

$$
 H(-\Delta-\lambda Q)=(H-Q)^2+Q\big((c+d)S+eR+RS\big)>0 .
$$

The strict inequality follows from the nonempty arc pair discussed above. This certificate uses only polynomial operations. The quantities $H,Q$ are positive at positive activities.

## Sharp Rayleigh differences over spoke activities

Fix all rim activities and vary the positive spoke activities arbitrarily. Each of the following is the exact infimum of the indicated signed **unnormalized Rayleigh difference of $F$**. These values are approached when all spoke activities tend to zero. The signed differences are converted to physical covariances by the variable-product and $F^{-2}$ factors above. Let $D_A,D_B$ be the arc determinants as defined for the indicated pair; they depend only on the rim activities. For $0\le\lambda\le1$ the formulas are

$$
\begin{array}{ll}
\text{spoke--spoke:}&(D_A-1)^2D_B+(D_B-1)^2D_A+(2-\lambda)(D_A-1)(D_B-1),\\
\text{rim--rim:}&(1-\lambda) D_AD_B,\\
\text{spoke--rim:}&\lambda D_AD_B \quad\text{for }-\Delta .
\end{array}
$$

For two spokes, the entries $c,g$ of the nonnegative transfer products are polynomials with nonnegative coefficients in $x,t$. At zero spokes they equal $D_A-1,D_B-1$, as $T(t_1)\cdots T(t_k)=I+(D-1)C$. Hence the formula is sharp. At $\lambda=0$ it simplifies to $(D_AD_B-1)(D_A+D_B-2)$.

For two rims, write $\Delta=(\kappa-1)D_AD_B+\kappa(ae-D_AD_B)-D_Afg-D_Bbc$ in the $P$-basis. Every remainder term is nonnegative; every one vanishes at zero spokes. In the original, uncomplemented forest polynomial $Z$, this gives the sharp quantitative lower bound

$$
 \Delta_{y_i,y_j} Z \ \ge\ \prod_{k\ne i,j}y_k(1+y_k),\qquad \lambda=0 .
$$

Indeed $\Delta_{y_i,y_j}Z=Y^2t_i^2t_j^2\Delta_{t_i,t_j}F$. For the mixed pair, the preceding square-root expression gives $-\Delta\ge\lambda e(c+d)$. In original coordinates $e\ge D_B$ by propagating $(1,0)^\top$ through $B$. The lower component of $A(1,1)^\top$ is $c+d\ge D_A$: its upper component is at least $D$ at every step, multiplication by $T(t)$ increases the lower by $t$ times the upper, and multiplication by $U$ preserves the lower. At zero spokes both component inequalities and the arithmetic-geometric mean step are equalities.

For both same-kind pairs the Rayleigh difference **minus its stated infimum is coefficientwise nonnegative** in all $x_i,t_i$. For spokes this follows term by term. For rims, the recurrences for the upper component of $M(1,1)^\top$ prove coefficientwise $a\ge D_A$, and the difference of the two components is a polynomial with nonnegative coefficients (unchanged by $T$, incremented by $x$ times the lower component under $U$). The transformed $b=-M_{12}$ is coefficientwise nonpositive. These signs prove the assertion via the last rim–rim expression. This coefficientwise statement also holds after clearing denominators and returning to the original activities, since a variable inversion only reverses exponent order in that variable.

## Which edge pairs have a coefficientwise certificate?

Semple and Welsh's Theorem 4.2 implies that some ordinary wheel pair fails the coefficientwise test because the binary wheel matroid has a $K_4$ minor. Opposite edges of $K_4$ are the classical obstruction in Wagner's Example 5.2, and Wagner's Conjecture 5.4 asks for a minor retaining the actual offending pair. The result below resolves the individual pairs within each wheel and tracks the obstruction as the extra full-rim weight varies. [Semple and Welsh](https://ir.canterbury.ac.nz/server/api/core/bitstreams/1cf68e98-580e-4f92-8ab6-371751ffd382/content#page=12) · [Wagner](https://arxiv.org/pdf/math/0602648#page=23)

At every $0\le\lambda\le1$, the signed Rayleigh polynomial (positive for physical negative covariance) has nonnegative coefficients **if and only if the distinguished edges are not a nonincident spoke–rim pair**. In every coefficientwise nonnegative case the excess above the stated sharp envelope is itself coefficientwise nonnegative. Variable inversion and the positive monomial factor preserve this classification in the original edge variables.

It remains to consider the mixed case. At $\lambda=0$, if the marked edges meet then one of the two transfer arcs is empty. For $A=I$, put $q=e-g$. Substitution into the mixed formula gives

$$
 -\Delta=(e-D_B)(q-1)+S .
$$

Here $e-D_B$ is coefficientwise nonnegative by propagation of $(1,0)^\top$ from the right. The difference of its two components starts at one, is preserved by $T$, and increases by a polynomial with nonnegative coefficients under $U$. Therefore $q-1$ is coefficientwise nonnegative as well. For $B=I$ we obtain instead

$$
 -\Delta=(c+d-D_A)(d-1)+R .
$$

The first factor is coefficientwise nonnegative by the preceding propagation of $(1,1)^\top$. Also $d-1$ is coefficientwise nonnegative since both kinds of factor have nonnegative entries and diagonal entries with constant coefficient one. At $\lambda>0$ add $\lambda Q$ in each case, and subtracting the sharp envelope still leaves the coefficientwise nonnegative term $\lambda(Q-D_AD_B)$.

For a nonincident mixed pair, preserve the rim vertices $i,j,j+1$ for the distinguished spoke $s_i$ and rim $r_j$. Set all other spoke variables $x_k$ to zero. On each of the two arcs from $i$ to the two ends of $r_j$ keep one rim variable and set the other $t_k=0$. In the cyclic trace these specializations replace the respective letters by the identity. The remaining word is the three-spoke wheel, with $s_i$ opposite $r_j$, and still has the same final constant $-(2-\lambda)$. It suffices to exhibit a negative coefficient for that wheel since specialization to zero and relabeling preserve coefficientwise nonnegativity.

After naming the marks $s_0,r_1$, the unmarked blocks are $A=T(t_0)U(x_1)$, $B=U(x_2)T(t_2)$. Thus $c=t_0,\ d=1+t_0x_1$, $e=1+t_2+x_2t_2,\ g=t_2,\ D_A=1+t_0,\ D_B=1+t_2$. In $-\Delta=D_Ae(e-g)+D_Bd(c+d)-(2-\lambda)e(c+d)$, the first term has no $x_1$ and the second has no $x_2$. The coefficient of $t_0x_1x_2t_2$ in the last term is $\lambda-2<0$. This proves the characterization for arbitrary $n$.

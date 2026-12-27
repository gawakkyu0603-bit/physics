# Structural appendix to PC-273

**Prescribed supports, local compression geometry and continuous phase choices**

The center $(A,B)$ is the unscaled diagonal pair of [Yohtaro Soga, issue #943](https://github.com/OpenRSI-Foundation/physics-commons/issues/943). The boundary method builds on [Soga's lifted proof](https://github.com/gawakkyu0603-bit/physics/blob/23bf92ab38243bfcd3414e054794942464011c52/OpenRSI-Physics/physics-commons-pc273/lifted-radius/expanded/lifted.pdf). See also [Xinglang Zhang and Zhiqing Cui, issue #8491](https://github.com/OpenRSI-Foundation/physics-commons/issues/8491) for the earlier refinement for the same pair. We use the Knill–Laflamme condition on the span of the two errors. Write $r=\max(\|C-A\|_{\rm op},\|D-B\|_{\rm op})$. An isometry $J$ corrects the pair if $J^*M^*NJ$ is scalar for every $M,N\in\{C,D\}$. The error list has no extra identity.

**Two distances.** For three orthonormal correcting vectors prescribe respective supports contained in
$$
 I_1=\{1,6,8\},\qquad I_2=\{3,7,10,11\},\qquad I_3=\{2,5,9\}.
$$
Site 4 is unused. Minimize the radius among pairs admitting these supports. Denote the minimum for general complex perturbations by $d$, and the minimum for diagonal perturbations by $d_{\rm diag}$. We prove
$$
 \begin{aligned}
 a&<d<a+10^{-50},&
 a&=0.11513927204502936380840571338642697017543087766395,\\
 b&<d_{\rm diag}<b+10^{-50},&
 b&=0.11652582077810156396818940007856514886319205613658 .
 \end{aligned}
$$
Allowing general perturbations reaches the specified support pattern strictly sooner. Both distances ask when **some** physical pair acquires this pattern. The separate guaranteed-radius result at $0.116621$ asks whether **every** pair has a code when the code can adapt. Neither distance gives an upper bound for that guarantee. The arguments here are independent of the numerical certificate for the guaranteed radius.

Sections 1–5 derive the two distances. Section 6 constructs codes for all pairs near the diagonal contact by allowing the frame to move off its prescribed supports. Section 7 computes the local signature of the worst physical boundary pairing at the general contact. Section 8 determines sharp losses for continuous phase choices in a separate frame estimate.

**Reproduction.** Keep the four Python scripts together. Each includes the inputs it needs or imports them from another script in the list. The following commands were checked with Python 3.14.11, NumPy 2.4.2 and python-flint 0.9.0.

~~~text
python -B contact.py
python -B diagonal.py
python -B saddle.py
python -B inertia.py
~~~

The first script uses the standard library. The second uses NumPy and imports the first. The third imports the second. The fourth imports the first and uses NumPy and python-flint. Section 8 is analytic.

The columns $(\Re A,\Im A,\Re B,\Im B)$ of diagonal entries are
~~~text
-1 -1  0 -2
 3  1 -1  0
-2  3  3  3
-3 -2  1 -2
-3  1  0  2
 3  3 -2 -3
 1 -1  0  1
-2  3  1  1
 0 -1  2  1
-3  1 -3 -3
 0 -3 -1  2
~~~

## 1. The general test

Use real inner products $\langle M,N\rangle=\Re\operatorname{tr}(M^*N)$, added over tuples. Unsubscripted matrix norms are Frobenius. Put
$$
 \mathcal H(X,Z)=(X^*X,Z^*Z,\operatorname{Re}(X^*Z),\operatorname{Im}(X^*Z)),
 \quad
 \Xi(Y)=\begin{pmatrix}Y_1&R/2\\R^*/2&Y_2\end{pmatrix},
 \quad R=Y_3+iY_4,
$$
where the real and imaginary parts of a matrix are Hermitian. For a block row $N=[X,Z]$ one has $\langle Y,\mathcal H(X,Z)\rangle=\operatorname{tr}(\Xi(Y)N^*N)$.

Take any pair on $\mathbb C^n$, any target dimension $k$, and a closed ball with variable $u\in\mathbb R^{4k^2}$ of norm at most one. Use continuous functions
$$
 W\in\mathbb C^{n\times k},\qquad L\in\mathbb R^4,
 \qquad Y\in\operatorname{Herm}(k)^4,\qquad U\in\mathbb C^{n\times 2k}.
$$
Assume $W$ has full rank throughout the ball and $Y=Y_0+\mathcal Y u$ is affine with $\mathcal Y$ invertible and $\|\mathcal Y^{-1}Y_0\|<1$. We keep the four scalar compression values as variables. They are $L+r^2 e$ for $e=(1,1,0,0)$ and a fixed radius bound $r$.

Write $Q=W^*W$, $K=\mathcal H(AW,BW)$, $P=[AW,BW]\Xi(Y)$. On the boundary use Hermitian $D_1,D_2$ and $T$ satisfying
$$
 D_i\succeq Y_i\quad(i=1,2),\qquad
 G=\begin{pmatrix}D_1&R/2\\R^*/2&D_2\end{pmatrix}\succ0,\qquad T\succeq G^{-1}.
$$
Define the response residual $J_0=P-UG$ and
$$
 \mathcal P_r=\langle Y,K-LQ\rangle
 -r^2\operatorname{tr}(Q(D_1+D_2))
 -\langle P+J_0,U\rangle-\langle J_0 T,J_0\rangle. \tag{1}
$$
Here $LQ$ denotes the tuple with entries $L_aQ$.

**Boundary lemma.** Strict positivity of (1) on the sphere guarantees a dimension-$k$ code for every allowed pair. For affine $W,L,Y,U,D_1,D_2$ and constant $T$, (1) has degree at most four.

Indeed set $E_1=C-A$, $E_2=D-B$, $S_i=E_iW$ and $S=[S_1,S_2]$. Write the actual residual as
$$
 f=\mathcal H(CW,DW)-(L+r^2e)Q.
$$
Subtract the two nonnegative terms $\operatorname{tr}((D_i-Y_i)(r^2Q-S_i^*S_i))$ from $\langle Y,f\rangle$. The result is
$$
 \langle Y,K-LQ\rangle-r^2\operatorname{tr}(Q(D_1+D_2))
       +2\langle P,S\rangle+\langle SG,S\rangle .
$$
Minimizing the last two terms over unrestricted $S$ gives $-\langle PG^{-1},P\rangle$. For any $U$ one has
$$
 \langle PG^{-1},P\rangle=\langle P+J_0,U\rangle
                              +\langle J_0G^{-1},J_0\rangle.
$$
This proves (1) is a lower bound. The response $U$ approximates the negative of the minimizing output. When $J_0=0$ the inverse estimate has zero cost and zero first derivative. Both quadratic diagonal terms in the errors are absorbed exactly and the full mixed term enters the off-diagonal block of $G$.

If $f$ never vanished, the continuous self-map $-\mathcal Y^*f/\|\mathcal Y^*f\|$ of the ball would have a fixed point by Brouwer. At that boundary point $\langle Y,f\rangle\le(\|\mathcal Y^{-1}Y_0\|-1)\|\mathcal Y^*f\|<0$, a contradiction. At a zero, $WQ^{-1/2}$ is a correcting isometry. This reasoning also works if strict positivity is established directly on the actual residual.

## 2. A general certificate for reaching prescribed disjoint supports

For a diagonal pair use labels $a_j=(A_{jj},B_{jj})^T$. For $z\in\mathbb C^2$ define $h(z)=(|z_1|^2,|z_2|^2,\Re(\bar z_1z_2),\Im(\bar z_1z_2))$ and
$$
 H(m)=\begin{pmatrix}m_1&(m_3-i m_4)/2\\(m_3+i m_4)/2&m_2\end{pmatrix},
 \qquad z^*H(m)z=m\cdot h(z).
$$
The sign in this two-component column convention is the transpose of the block-row convention of §1.

For each group of a prescribed list of disjoint supports $I_g$, choose real normals $m_g\in\mathbb R^4$, positive diagonal $T_g=\operatorname{diag}(s_g,t_g)$, and real $b_g$ such that
$$
 \sum_g m_g=0,\qquad \sum_g\operatorname{tr} T_g=1,\qquad
 T_g-H(m_g)\succ0.
$$
For $j\in I_g$ put
$$
 c_j=(T_g-H(m_g))^{-1}T_g a_j,\qquad
 a_j^*T_g(c_j-a_j)\le b_g. \tag{2}
$$
The left side is real. Completing the square in the two output entries on each physical row gives, for any unit vector $x$ supported on $I_g$,
$$
 m_g\cdot\mathcal H(Cx,Dx)\le b_g+r^2\operatorname{tr}T_g.
$$
In fact the penalty subtracted before maximizing is $s_g\|E_1x\|^2+t_g\|E_2x\|^2$. Outside the support the optimal output entries are zero, so arbitrary off-support leakage is covered. If all these vectors form one code, their compressed scalars coincide. Summation yields $r^2\ge-\sum_g b_g$.

**Attainment criterion.** Suppose all inequalities (2) are equalities and there exist positive weights $p_j$ with $\sum_{j\in I_g}p_j=1$ in each group, a common $\lambda$ and a positive $\delta$ with
$$
 \sum_{j\in I_g}p_j h(c_j)=\lambda,\qquad
 \sum_{j\in I_g}p_j |(c_j-a_j)_i|^2=\delta
                   \quad(i=1,2). \tag{3}
$$
Then the distance to this support pattern is exactly $\sqrt\delta$. Choose any phases and write $X=[x_g]$, where $x_g(j)=\zeta_j\sqrt{p_j}$ on its support and zero elsewhere. Set $E_i x_g$ equal to the vector with entries $(c_j-a_j)_i x_g(j)$ on this support and zero elsewhere. Extend by zero on the orthogonal complement of the columns of $X$. Each perturbation has norm $\sqrt\delta$, as the images are mutually orthogonal with equal lengths. All code equations follow by (3) and disjointness. Equality holds in the completed squares, so $m_g\cdot\lambda=b_g+\delta\operatorname{tr}T_g$ and $\delta=-\sum_g b_g$.

There is also a stationarity identity. Let $\widehat H_a$ denote the four Hermitian products for this attaining pair. Then
$$
 \sum_a m_{ga}(\widehat H_a-\lambda_a I)x_g=0 . \tag{4}
$$
Indeed $H(m_g)c_j=T_g(c_j-a_j)$. On expanding the adjoint output map, its unperturbed part contributes $a_j^*T_g(c_j-a_j)x_g(j)=b_g x_g(j)$ and the remaining part contributes $\delta\operatorname{tr} T_g\,x_g$ because $E_i^*E_i x_g=\delta x_g$.

## 3. Turning attainment into stationary boundary contact

This applies to any disjoint pattern satisfying (2)–(3). Write $\mathcal M_a=\operatorname{diag}_g(m_{ga})$, $\mathcal T_i=\operatorname{diag}_g((T_g)_{ii})$. Take $\alpha>0$ and an invertible complex $k\times k$ matrix $J$. At a distinguished sphere point impose the values
$$
\begin{aligned}
 W_*&=XJ, & L_*&=\lambda-\delta e,\\
 Y_{*a}&=-\alpha J^{-1}\mathcal M_a J^{-*},&
 D_{*i}&=\alpha J^{-1}(\mathcal T_i-\mathcal M_i)J^{-*},\\
 U_*&=-[E_1 W_*,E_2 W_*].
\end{aligned} \tag{5}
$$
Then $D_{*i}-Y_{*i}\succ0$, and $G_*\succ0$ by congruence to the blocks $\alpha(T_g-H(m_g))^T$. Furthermore $P_*=U_*G_*$, directly from $H(m_g)c_j=T_g(c_j-a_j)$ in the row convention. All steps of §1 are equalities at this point and radius $\sqrt\delta$.

**Stationarity lemma.** The value in (1) and all its first derivatives with respect to the entries of the trial matrices vanish at (5) for $r^2=\delta$.

For the actual attaining pair, $\langle Y,f\rangle$ vanishes by (3). Its $Y$ derivative vanishes for the same reason and its $L$ derivative vanishes by $\sum_g m_g=0$. Its $W$ derivative vanishes by (4), since the gradient is $2\sum_a(\widehat H_a-\lambda_a I)W_*Y_{*a}$. The subtracted diagonal terms have zero first derivative since $(\delta I-E_i^*E_i)W_*=0$. Completing the square discards a squared norm with zero argument. The inverse estimate also discards a quadratic expression in $J_0$ with zero argument. This proves the lemma, including variations of the multipliers.

The first-order cancellations in this lemma will be used in §7.

## 4. Certified ten-site solution

Run the Python standard-library program `contact.py`. In the ordering of the displayed groups the unknowns are the first two normals, six diagonal penalties, $\delta$, ten probabilities, three scores and the real and imaginary parts of the two components of the ten $c_j$. The last normal is minus the sum of the first two. The 68 equations are the penalty and probability normalizations, $(T_g-H(m_g))c_j=T_ga_j$ with real coordinates multiplied by two, the score equalities, and (3) with the first group's moments used as $\lambda$.

For reproducibility, the verifier constructs the cubic polynomial system $F$ over the integers. It uses decimal inversion only to generate a candidate integer matrix $B_0$ with implicit denominator $10^{28}$. For $B$ the resulting rational matrix, the rational center $z$ and $h=10^{-55}$, the integer tests prove
$$
 \|z\|_\infty<5,\quad\|B\|_\infty<10^8,\quad
 \|I-BF'(z)\|_\infty<1/4,\quad\|BF(z)\|_\infty<h/4 .
$$
These are induced row-sum norms for matrices. On the box of radius ten about zero the Jacobian has Lipschitz constant at most $60000$ in these norms. Indeed the absolute coefficient sum in each component is at most $1000$ and every degree-three monomial contributes at most $6\cdot10$ to the sum of its second partials. Hence $x\mapsto x-BF(x)$ contracts the closed $h$-box about $z$ into itself. The derivative test also implies invertibility of $B$. The fixed point is an exact zero. Positivity of the penalties, weights and $\delta$ follows with margins above $0.009$. For $T_g-H(m_g)$ the diagonal entries at the center exceed $1/40$ while the off-diagonal moduli are below $1/50$. These inequalities have ample margin for the box error. The two endpoint squares used to enclose $d=\sqrt\delta$ are compared by integer arithmetic.

## 5. The diagonal distance

Here the perturbations must be diagonal. We use the same support groups as in §2 and fresh contact data for this restriction. In this section $\delta=d_{\rm diag}^2$ at the certificate.

### A site-dependent dual

Write $T_j=\operatorname{diag}(s_j,t_j)$, using a separate penalty for each included site. Let $m_g$ be three normals whose sum is zero. Assume $T_j\succ0$ and $T_j-H(m_g)\succ0$ for $j\in I_g$. As in the earlier support calculation, define
$$
 (T_j-H(m_g))c_j=T_j a_j .
$$
Suppose both squared component displacements $|(c_j-a_j)_i|^2$ equal the same positive $\delta$ for every included site, and $m_g\cdot h(c_j)$ is constant within each group. Suppose also that positive weights $p_j$ sum to one in each group and yield a common moment vector $\lambda=\sum_{j\in I_g}p_j h(c_j)$. Then $d_{\rm diag}=\sqrt{\delta}$.

Indeed take diagonal entries $c_j$ at those sites and leave the omitted site unchanged. The vectors with entries $\sqrt{p_j}$ on their respective groups give a code. Conversely, each permitted diagonal label $z_j$ at radius $r$ satisfies
$$
 m_g\cdot h(z_j)\le m_g\cdot\lambda+
 (r^2-\delta)\operatorname{tr}T_j .
$$
The completed square has its maximum at $c_j$, and the assumed within-group equality identifies its score with $m_g\cdot\lambda$. If $r<\sqrt\delta$ the bound is strict below $m_g\cdot\lambda$ at every included site. Averaging with the actual squared entries of the putative correcting vectors and summing over groups contradicts $\sum_gm_g=0$. This argument permits zero components in the putative code.

### Certificate

Run `python -B diagonal.py` with NumPy and `contact.py`. The 79 coordinates are the two independent normals, $\delta$, ten weights, twenty diagonal penalty entries and the forty real coordinates of the ten complex labels. The verifier imposes the three probability normalizations and $\sum_jp_j\operatorname{tr}T_j=1$, the forty real linear-in-label equations, the twenty squared-displacement equations, seven score equalities within groups and eight common moment equalities. All these equations have degree at most three.

The same contraction argument as in §4 works with a box radius $10^{-55}$. A numerical inverse is used only to propose a rational preconditioner. Over integers the checker verifies the coefficient sum bound $1000$, center norm below five, preconditioner norm below $10^8$, Jacobian defect below $1/4$ and preconditioned residual below one quarter of the box radius. All norms are infinity norms and their induced matrix norms. Positivity and strict diagonal dominance of the site matrices are checked at the center with margins exceeding $.004$ before the small box error. Integer comparisons of squares yield the stated interval.

## 6. Local passage through the diagonal contact

Take the exact ten participating labels from §5 and let the entries at site 4 vary in the two closed disks of radius $d_{\rm diag}$ about their original entries. For every pair in a neighborhood of this compact family there exists a three-dimensional code. This includes general complex perturbations of the reference pairs.

Order the sites as in the three displayed groups, namely $1,6,8,3,7,10,11,2,5,9$, followed by the omitted site when needed. On a participating site let row $j$ of $X$ be $\sqrt{p_j}e_{g(j)}^T$, with groups numbered 1 to 3. Its omitted row is zero. Let $B_a$ be the four Hermitian products of §1 for the reference pair minus $\lambda_a I$. Let $\rho_j\in\mathbb R^4$ collect their four diagonal entries at site $j$, and let $m$ be the tuple of diagonal three-by-three matrices whose diagonals at $g$ give the normals $m_g$ of §5. Thus $\sum_g m_g=0$, $\sum_{j\in I_g}p_j\rho_j=0$ and $m_{g(j)}\cdot\rho_j=0$ on the participating sites.

### Differential

For $W=X+Y$ the residual is $F_a=W^*(B_a-s_a I)W$, with free real shifts $s$. At zero the differential $L$ has range $m^\perp$. Indeed write $Y_j=\sqrt{p_j}v_j$ on participating rows. The omitted row makes no linear contribution. The diagonal output at group $g$ is
$$
 2\sum_{j\in I_g}p_j \rho_j\,\Re v_{jg}-s .
$$
Write $J$ for this real matrix on ten real variables and $s$. Its columns are orthogonal to $m$. On each pair $g<k$ the complex output above the diagonal has the four-row matrix $V_{gk}$ of columns $p_j \rho_j$ from both groups acting on $v_{jk}$ in group $g$ and $\overline{v_{jg}}$ in group $k$. These blocks have disjoint inputs. The rational tests below give
$$
 JJ^T+1000mm^T\succ .49^2 I,\qquad V_{gk}V_{gk}^T\succ .129^2 I
$$
with diagonal tuples vectorized. This proves the range assertion.

### Two directions in the kernel

There are real $U_\pm$ with $L(U_\pm,0)=0$ and
$$
 \left\langle m,(U_+^* B_a U_+)_a\right\rangle>.0063,\qquad
 \left\langle m,(U_-^* B_a U_-)_a\right\rangle<-.1.
$$
For $U_+$ project the vector
$
 10^{-8}(7481294,-29567807,-12248802,-8880696,-15640047,1002347,92710622)^T
$
orthogonally onto $\ker V_{12}$. Use these real values as the off-diagonal variables for groups one and two. The curvature coefficient is $\sum p_j v_j^2 m_{3-g(j)}\cdot \rho_j$ over those seven sites. For $U_-$ put one unit entry at site 4 in column one. The coefficient is $m_1\cdot \rho_4$.

Run `saddle.py` with Python and NumPy. The integer diagonal checker supplies a center whose coordinates are then rounded down to multiples of $10^{-14}$, with error from the exact point below $2\cdot10^{-14}$. The script checks the matrix tests with $.50,.130$ at this approximation by exact Schur complements. The label coordinates have modulus below five and the weights are probabilities. Each moment error is below $10^{-12}$, each mean error below $10^{-11}$ by the three terms from group one, and each $p_j \rho_j$ error below $10^{-10}$. Thus the errors in $J,V$ are below $10^{-8}$ in Frobenius norm and that in $m$ below $10^{-12}$. Apply the triangle inequality to the transposes, adjoining the row $\sqrt{1000}m^T$ for the diagonal test.

The uncorrected seven-vector has squared norm below 1.001, residual below $10^{-7}$ at rounded data and curvature above .0064 there. Its orthogonal correction has norm below $10^{-6}$ by the singular value estimate. The coefficient errors are below $10^{-8}$ and each coefficient has absolute value below 2 since $\|m\|<.032$ and $\|\rho_j\|<40$. For the latter estimate each label component has modulus less than $4.36$ by its displacement. The certificate also gives $0<\lambda_1,\lambda_2<6$ and $|\lambda_3|,|\lambda_4|<.51$ allowing rounding, so every entry of $\rho_j$ has modulus below 20. Thus the curvature changes by less than $10^{-5}$. At site 4 the test at the original entries gives less than $-.19$ and $\|m_1\|<.026$. Changing both entries by at most $.117$ changes each moment by less than 1.1 by expanding the product difference and bounding entry moduli by 4.36. This gives the uniform negative bound.

### Passage through the saddle

Let the physical pair also vary as a parameter, using its four products in $F$ with the same fixed reference scalars. Project $F$ onto $m^\perp$. On any fixed complement of $\ker L$ the derivative of this projected system is invertible. By the real implicit function theorem it can be solved for the complement variables as smooth functions of the kernel variables and the physical pair. At the reference pair these functions vanish to second order in the kernel variables. Pairing with $m$ kills their linear contribution to the remaining equation. Along $(tU_\pm,0)$ this scalar equation therefore has values
$$
 t^2\left\langle m,(U_\pm^* B_a U_\pm)_a\right\rangle+O(t^3).
$$
Fix a sufficiently small positive $t$. The opposite signs persist for all nearby complex pairs, so the segment joining the two kernel coordinates contains a zero of the remaining equation. The resulting $W$ has full column rank and can be right normalized to an isometry. The opposite signs also show that the local level set at the contact carries an indefinite quadratic part after removing the regular equations.

Compactness gives a neighborhood of positive uniform thickness around this family. This is a local existence statement. It does not require a reduction of all possible failures to the family.

## 7. Local signature at the general contact

Return to the contact in §§2–4, with $\delta=d^2$. At $r=d$ and $b=L+\delta e\in\mathbb R^4$, consider the physical boundary test
$$
 \langle Y(u),\mathcal H(CW(u),DW(u))-b(u)W(u)^*W(u)\rangle>0
 \tag{6}
$$
for every physical pair in the closed $d$-ball at a given test parameter $u$. Here $b$ is a four-vector of real variables. The obstruction concerns the actual errors before any inequality is applied. A family chosen after seeing the errors has different quantifiers.

### The physical minimum near contact

At fixed $(W,b,Y)$ write $Q=W^*W$, $K=\mathcal H(AW,BW)$, $P=[AW,BW]\Xi(Y)$ and let $m(W,b,Y)$ be the minimum of the left side of (6) over the physical ball. Near contact $W$ has full rank. The possible outputs $S_i=E_iW$ are exactly those with $S_i^*S_i\preceq\delta Q$. Extend the map $Wv\mapsto S_i v$ by zero on the orthogonal complement.

For a pair of positive definite Hermitian multipliers $N_1,N_2$ define
$$
 G=\Xi(Y)+\operatorname{diag}(N_1,N_2),\qquad
 \Psi=\langle Y,K-bQ\rangle-\delta\operatorname{tr}(Q(N_1+N_2))
       -\langle PG^{-1},P\rangle .
$$
Require $G\succ0$. Subtracting the two constraint slacks and completing the square as in §1 gives $\Psi\le m$. The derivative in $N_i$ is $S_i^*S_i-\delta Q$ for $S=-PG^{-1}$. At an interior stationary multiplier, these outputs are feasible and attain equality. At contact such a multiplier is the pair $D_{*i}-Y_{*i}$ of §3.

We use the following symmetries to calculate the Hessian. A common right change $W\mapsto WJ$ with $J$ invertible, accompanied by $Y_a\mapsto J^{-1}Y_a J^{-*}$ and the same congruence on the multipliers, preserves $\Psi$ and $m$. A diagonal unitary on the rows of $W$ preserves both functions because it commutes with $A,B$ and merely conjugates the set of perturbations. Positive scaling of $Y$ and both multipliers scales both functions by the same factor. Use these operations to work at the real nonnegative frame $X$ with $\alpha=1$ and $J=I$. Thus $Y_a=-\mathcal M_a$, $N_i=\mathcal T_i$, $b=\lambda$.

### Removing the symmetries

For an included site $j$ in group $g$, write the corresponding row of $W$ as $\sqrt{p_j} w_j$ with $w_j=e_g^T$ at contact. The omitted site has no scale factor and has row zero at contact. The 98 real coordinates in `inertia.py` describe the following local slice.

* Fix the three rows $w_1,w_3,w_2$ to the three standard basis rows, respectively. The corresponding three-by-three matrix is near identity so right multiplication can impose this condition.
* On the seven other included rows make the entry of $w_j$ in column $g$ positive real by a row phase. The omitted row stays free. There are $66-18-7=41$ real frame coordinates.
* Keep $(Y_1)_{11}=-m_{11}>0$ at its contact value by positive scaling. There are 35 free real test coordinates, four coordinates of $b$ and 18 of $N_1,N_2$.

These normalizations are smooth on an open neighborhood. Any extra row symmetries fixing the contact require no further normalization.

### Inertia calculation

Here is the quadratic Taylor term of $\Psi$ in these coordinates. For increments $v_j,y,\beta,n$ of $w_j,Y,b,N$ set
$$
 U=\Xi(Y),\quad \dot U=\Xi(y),\quad
 M=\sum_a b_aY_a+\delta(N_1+N_2),\quad
 \dot M=\sum_a (b_a y_a+\beta_aY_a)+\delta(n_1+n_2).
$$
For an included row put $z=w_j$, $\ell=[(a_j)_1v_j,(a_j)_2v_j]$, $c=[(c_j)_1z,(c_j)_2z]$, $s=[(c_j-a_j)_1 z,(c_j-a_j)_2 z]$. For the omitted row use $z,c,s=0$ and the same rule for $\ell$. Define
$$
 L_j=\ell U+c\dot U+s\operatorname{diag}(n_1,n_2).
$$
The quadratic term is
$$
 -\sum_a\beta_a\operatorname{tr}(y_a)+
 \sum_j p_j\operatorname{Re}\left(
  \ell U\ell^*-v_j M v_j^*
  +2\ell\dot U c^*-2 v_j\dot M z^*
  -L_jG^{-1}L_j^*\right), \tag{7}
$$
where the omitted row has weight one. To obtain this formula hold the minimizing physical output fixed at contact in the completed-square expression. Varying the minimizer then subtracts the last term, since $L_j$ is the first variation of the stationary equation at the old output. The first term outside the sum uses $X^*X=I$. All first derivatives vanish by the contact identities of §§2–3, including the multiplier equation.

Run `python -B inertia.py` with NumPy and python-flint (tested with 0.9.0). The script encloses the coefficients of (7) at 210-bit ball precision using the full contact box of radius $10^{-55}$. Each Hermitian coordinate uses either an elementary diagonal or a pair of symmetric real or conjugate imaginary entries. The script constructs the real symmetric matrix of (7) and its restriction to the final 18 coordinates. Approximate eigenvectors merely propose a real change of basis. After rounding to a grid of $10^{-13}$, the interval congruence is tested for strict row diagonal dominance with signed diagonal entries. Each transformed matrix is nonsingular, so the proposed changes of basis are invertible. Scaling all off-diagonal entries continuously to zero preserves nonsingularity by the same inequalities. The signs therefore give the exact inertia.

| Variables | Positive | Negative |
|---|---:|---:|
| All 98 coordinates | 35 | 63 |
| 18 multiplier coordinates | 0 | 18 |

The implicit function theorem applied to stationarity in $N$ gives smooth multipliers on a neighborhood, still satisfying both strict positivity requirements. By the multiplier argument above the stationary value is the actual physical minimum. Its quadratic term is the Schur complement of the 18-coordinate restriction. By inertia additivity it has 35 positive and 45 negative directions, with no kernel on the 80-coordinate slice.

### A local obstruction with explicit hypotheses

Take the contact in the normalized coordinates above. Let $\pi$ project the 80-dimensional slice onto the 35-dimensional positive eigenspace of the quadratic term of the physical minimum $m$. On the complementary space this term is negative definite. Taylor's theorem implies $m\le0$ at all nearby slice points with $\pi=0$. The positive scaling used to normalize $Y$ preserves signs.

For example, take a small closed 35-dimensional disk in that positive eigenspace, centered at the origin. It defines test triples $(W,b,Y)$ through the slice. On the disk $m\ge c\|u\|^2$ for some $c>0$ by the same Taylor expansion. Its projection is the identity, so every sufficiently small continuous perturbation of this disk of triples still has a point with $\pi=0$ after normalization. Indeed the straight-line homotopy of the projections on the boundary avoids zero, preserving degree one. At that point the compact physical ball supplies a pair violating strict positivity in (6).

More generally take a $C^1$ family of triples through the contact on a 35-dimensional parameter manifold with local coordinates $u=0$ at the contact. Suppose its physical minimum is at least $c\|u\|^2$ near zero for some $c>0$. The bound persists up to a positive factor after normalization. The projection of the normalized family has an invertible derivative there. Otherwise a nonzero tangent vector in its kernel would give a nonpositive quadratic coefficient along that vector. A sufficiently small disk therefore has degree $1$ or $-1$, and the same obstruction persists for all sufficiently small uniform perturbations on the disk. This conclusion concerns one test family required to work for every physical pair. It leaves open selection among families according to the pair.

## 8. Sharp costs of continuous phase choices

A pointwise phase choice in a quadratic error bound might depend discontinuously on the testing parameter. We measure the worst possible increase incurred by requiring continuity. In this section the symbols $Q$, $m$ and $s$ have independent definitions.

### Two sharp factors

Let $m>k\ge1$ be the number of used sites and the frame size. Take positive budgets $q_j$, set $Q=\operatorname{diag}(q_j)$, and fix one or more displacements $\Delta_i$ on the used columns with
$$
 s^2=\sum_i\|\Delta_i Q^{1/2}\|_F^2>0.
$$
For a full-rank $m$ by $k$ matrix $W$ set
$$
 h(W)=\max_j\|W(j,:)\|^2/q_j,\qquad
 D(W,S)=\frac{\sum_i\|\Delta_i S W\|_F^2}{s^2 h(W)}
$$
for diagonal unitary $S$. Left unitary factors on the displacements do not affect this functional. At every single $W$ one can achieve $D\le1$ by averaging the squared norms over the $m$ Fourier phases. Indeed set $S_{\ell,jj}=\exp(2\pi i\ell j/m)$ for $0\le\ell<m$. Orthogonality cancels the off-diagonal terms and gives mean numerator $\sum_{i,j}\|\Delta_i(:,j)\|^2\|W(j,:)\|^2\le s^2 h(W)$. A displacement supported in one maximizing column shows sharpness.

Let the parameter space be the unit sphere of $\mathbb R^p$ with $p\ge\max(3,2(m-1))$. For each frame family and displacement tuple take the infimum over continuous choices $S(z)$ of the supremum on the sphere of $D(W(z),S(z))$. Then take the supremum over these data.

1. For **affine** families of full rank on the entire closed ball this value is $m$.
2. For **continuously normalized** families, $W^*Q^{-1}W=I_k$ on the entire closed ball, this value is $m/k$. The extremal example is the weighted normalization of an affine family.

Both lower bounds use just one nonzero rank-one displacement. Even a choice continuous only on the testing sphere incurs the stated loss. For ten sites and three columns in 36 real variables the factors are 10 and $10/3$. These are worst-case factors over the indicated frame classes. A particular family may have a smaller loss.

### Proof

Write $H=Q^{-1/2}W$. For every $S$ the numerator is at most $s^2\|H\|_{\rm op}^2$. The squared operator norm is at most $\|H\|_F^2\le m h(W)$, and in the normalized case it is one while $h(W)\ge k/m$. These upper bounds already hold for constant phases.

Here is the constraint on phases used in both examples. Use $d$ disjoint pairs of real coordinates on the ball to form complex variables $z_1,\ldots,z_d$, scaled by $\sqrt d$. On the sphere, setting the remaining coordinates to zero, we have a torus on which these variables run independently through the unit circle. For any continuous diagonal phases on the sphere, their ratios to a fixed anchor phase have continuous real arguments, since the sphere is simply connected. On this torus there is a point where all $d$ products of the variables with their respective phase ratios equal one. Indeed, for angles $\theta\in\mathbb R^d$ let $g(\theta)$ be the vector of those arguments evaluated on the torus. It is bounded and periodic. The map $-g$ takes a large closed cube to itself, so at a Brouwer fixed point $\theta+g(\theta)=0$.

For the affine example let $H$ have first column $(1,z_1,\ldots,z_{m-1})^T$, and remaining columns $\epsilon e_2,\ldots,\epsilon e_k$, where $\epsilon>0$. This has full rank throughout the ball by its first $k$ rows. Take $\Delta Q^{1/2}=s v{\bf 1}^*/\sqrt m$ for a unit output vector $v$, all other displacements zero. Use the first site as anchor. At the point just found the first column contributes $m s^2$ to the numerator, and $h(W)\le1+\epsilon^2$. Let $\epsilon$ decrease to zero.

For the normalized example start with the first $k$ columns $F$ of the unitary Fourier matrix of order $m$. The first $k$ rows are independent by the Vandermonde determinant. Choose a unit $a\in\mathbb C^k$ orthogonal to the conjugate transposes of the first $k-1$ rows. Then $u=Fa$ has unit norm and vanishes on those rows. Put
$$
 T=\operatorname{diag}(1,\ldots,1,z_1,\ldots,z_{m-k}),\quad
 H=TF(F^*T^*TF)^{-1/2},\quad W=Q^{1/2}H.
$$
The first $k$ diagonal entries are fixed at one, so the inverse square root exists continuously on the ball. On the torus $H=TF$, and $h(W)=k/m$. Take $\Delta Q^{1/2}=s v u^*$. Use site $k$ as anchor. At the simultaneous alignment point $STu$ is a phase times $u$. Hence $|u^*SHa|=1$. This gives the lower bound $m/k$ exactly.

The counterexamples survive an operator-norm restriction when the reference shifts are diagonal. Let $B$ be the diagonal matrix of nonzero reference shifts for one error, as a map into the matching output rows. In either example let $u$ be the unit vector on the right of the rank-one displacement, and take $b=Q^{-1/2}u/\|Q^{-1/2}u\|$. Set
$$
 \Delta=-tBbb^*,\qquad 0<t\le2 .
$$
Then $\Delta Q^{1/2}$ has the required form with $v=-Bb/\|Bb\|$, and $s=t\|Bb\|/\|Q^{-1/2}u\|$. Also $\|B+\Delta\|_{\rm op}\le\|B\|_{\rm op}$ by the contraction $I-tbb^*$. Other shifts may be left unchanged. The nonzero displacement can therefore be arbitrarily small. The sharp factors apply to this intermediate norm estimate alone. They impose no general obstruction to code existence.

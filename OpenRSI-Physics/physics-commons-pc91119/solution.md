# Triangular elimination of the alternating vacuum for the half-filled Coulomb chain

**Proposed full proof for [PC-91119, Issue 9874](https://github.com/OpenRSI-Foundation/physics-commons/issues/9874).** With the definitions in the question,
$$
 |\Delta-\Delta_{\rm dip}|\le C(g/\kappa)e^{-6\kappa^2}
$$
uniformly in even $L\ge12$ and large $\kappa$.

The key is to use nonunitary similarities. A canonical creation matrix will always increase the number of defective bonds. It suffices to eliminate the columns from the two alternating words. The other columns can then be estimated in the induced $\ell^1$ norm relative to the classical diagonal. The linear equation at each step includes all the previously accumulated terms requiring defects at the input. This gives quadratic convergence of the residual creation terms. The volume-dependent scalar will be removed exactly before estimating the compressed dipole band.

## 1. Inputs and symmetries

We use the dimensionless notation of [Zhang and Cui's note, Sections 3–9](https://github.com/DelicateNorman/dipole-gap/blob/e93c4ac478274581e89e40b2734f017c8857ff41/proof.md),
$$
 \mathcal H=(H-E_0)/(g\kappa)=D+T,\qquad
 w=e^{-2\kappa^2}/\kappa,\qquad r=e^{-3\kappa^2}/\kappa .
$$
A word $n$ has $B(n)$ equal-neighbor bonds. Let $P_0$ denote the two alternating words, $P_1$ the dipoles and $Q=1-P_0-P_1$. We use the following inputs from the note.

1. $D$ is the classical pair energy of the even periodic potential $W$ minus the alternating value. We have $DP_0=0$, $DP_1=dP_1$ with $d\asymp1$ and
$$
 D\ge c B,\qquad D|_Q\ge d+\gamma
$$
with absolute positive constants. This follows from the positive block costs, the $B=2$ distinction by length-four blocks, and the uniform margin $2b_2-d>0$ in Sections 4–6.
2. The hopping terms of Section 7 have signed displacement
$$
 \delta=\delta_i+\delta_{i+m+t}-\delta_{i+m}-\delta_{i+t}
$$
where the symbols on the right are unit masses, and the four sites are distinct modulo $L$. We keep **every** integer lift. For $p=|mt|\ge2$ there are at most $4p$ shapes per anchor. Their coefficients are $O(e^{-p\kappa^2})$, and $O(e^{-p\kappa^2}/\kappa)$ for $p=2,3$. Write $U=T_{p=2}$. The flip $0110\leftrightarrow1001$ kills both vacua and preserves $P_1$.
3. Charge $\sum j n_j\bmod L$ is conserved. The alternating words have charges differing by $N=L/2$, and the four dipole families have the respective offsets $\pm1$. Each family is a single orbit of the two-site translation, of length $N$. In particular $P_1$ has dimension at most one in each joint sector of charge and two-site translation. The translation acts as a signed cyclic permutation, which has simple spectrum on one orbit.

Here is a useful convention about symmetries in the ordered occupation basis. Besides physical translation $\mathcal T$, we have complement $\mathcal C|n\rangle=|1-n\rangle$. The diagonal is invariant by half filling. Complement of a hopping term gives its adjoint with the same real sign. Indeed particle-hole conjugation sends $c_j$ to $(-1)^j c_j^\dagger$ in this basis, the four indices have even sum, and reversing four distinct fermion factors has positive sign. The adjoint is present with the same coefficient by replacing $(i,m,t)$ by $(i+m,-m,t)$. Under translation a fixed displacement picks up just a constant sign, since the translation of an occupation vector contributes $(-1)^{(N-1)n_{L-1}}$. The source and destination signs multiply to a sign depending only on the displacement. In particular conjugating a local term preserves the sup norm of its coefficient. We keep translation and complement symmetry throughout. Conjugations commute on this sector since the two symmetry operators commute up to a constant sign.

## 2. Discrete differences and a centered Coulomb field

Let $\rho$ be cyclic distance and $\partial_2 W(j)=W(j+1)+W(j-1)-2W(j)$. Set $W(0)=W(1)$, allowed since self energy is constant in the sector. Put $K=\partial_2 W$ and use $\partial$ for a unit first difference. We require
$$
 \sum_j |K(j)|+\sum_j (1+\rho(0,j))
       (|\partial K(j)|+|\partial_2 K(j)|)\le C . \tag{1}
$$

For completeness the direct term is the cosine series in Section 5 of the note. At distances at least two its second difference is the periodized triangle average of $(y^{-2}+O(\kappa^{-2}|y|^{-4}))/\pi$. The first difference of the main term at distance at least three is $O((1+\rho)^{-3})$ by the mean value theorem on the lifts. The error already decays one power faster. This gives (1) away from the origin. For nonzero separation $j$, the remaining diagonal corrections from the coefficients $A_m(t)$ in Section 7 are
$$
 2\!\!\sum_{m\in L\mathbb Z\setminus\{0\},\ t\equiv j} A_m(t)
 -
 2\!\!\sum_{m\equiv j,\ t\in L\mathbb Z} A_m(t).
$$
Indeed, in the normal ordered four-site expression $m=0\bmod L$ is direct and $t=0\bmod L$ is exchange, and the two orderings of the pair account for two. At $m\ne0$ the integral formula also covers $t=0$. It gives $A_m(t)\le C\exp[-\kappa^2(m^2+|mt|)/8]$ for $\kappa\ge4$, by reserving half the exponent for integration and using $u\ge1/2$ and $m^2u+t^2/(4u)\ge|mt|$ on the rest. These series are absolutely summable with any fixed polynomial weight in cyclic separation. Finally $W(1)-W(2)$ is bounded by summing the bounded second differences inward from the antipode using reflection. Thus $K$ is bounded also at $0,\pm1$ with our diagonal convention, proving (1).

Let $e_i$ be the unit second-difference stencil with entries $1,-2,1$ about $i$. Every hopping displacement is a sum of $p$ signed such stencils by telescoping the two first differences of lengths $m,t$. They are contained in a cyclic interval of length $O(p)$, including all intermediate stencil centers. For any transition we keep a representation
$$
 \delta=\sum_i d_i e_i,\qquad \sum_i|d_i|\le n_* . \tag{2}
$$
The integer $n_*$ will also bound the cardinality of its support set of sites, defined below. In particular all displacements preserve number and charge.

For sites $i,a$ let $\Omega_a(n)$ be the alternating word having the same bit as $n$ at $a$. Define
$$
 \Pi_i(n)=\sum_j K(j-i)n_j,\qquad
 P_{i,a}(n)=\Pi_i(n)-\Pi_i(\Omega_a(n)).
$$
This scalar vanishes on both alternating words. Its sup norm is bounded by (1) and it satisfies
$$
 \sum_h |P_{i+h,a+h}(n)|\le C(1+\rho(i,a))B(n). \tag{3}
$$
In fact with $c_j=n_j-1/2$ we have $c_j=\tfrac12(n_j+n_{j+1}-1)+\tfrac12(c_j-c_{j+1})$. The first term is supported on bad bonds. In the second, move the difference onto $K$ and subtract the alternating reference. The number of translates where the bit at $j+h$ disagrees with the reference from $a+h$ is at most $\rho(j,a)B(n)$ by following a shortest arc. Equation (1) proves (3). The other required estimate is exact:
$$
 \Pi_i(\delta)=\sum_j d_j (\partial_2 K)(j-i). \tag{4}
$$
It has one summable distance moment per stencil. Retaining the full centered field in (3)–(4) avoids taking a divergent absolute first moment of $K$ itself.

## 3. Local terms, creation and marking

An ordinary term maps $|n\rangle$ to $f(n_A)|n+\delta\rangle$ with $A$ a nonempty set of sites. Require $f$ to vanish unless the move is legal. We include in $A$ the changed sites and their nearest neighbors, and every stencil center in (2). A field term additionally multiplies by **one** $P_{i,a}(n)$, with $i,a\in A$. All ordinary and field coefficients are bounded. Inactive sites may be kept in $A$. Under products we retain unions and add the size labels $n_*\ge\max(1,|A|,\sum|d_i|)$. The signed displacements must be legal in the sense that their entries are $0,\pm1$. Products with impossible net displacement are zero. At a single hop, choose the entire interval of the lift plus neighboring sites, or the whole ring if needed. The matrix sign is local there. This follows from the parity of the occupancies between the ordered toggles, using the fixed number $N$ to take the complementary string across a seam. One can take $n_*\le C p$.

We work with sums of such terms, retaining their labels. Define $F_A=n_*+\operatorname{diam}A$ using cyclic diameter and set
$$
 \|K_0\|_{\alpha,l}=\frac1L\sum_{\rm terms}
    n_*^l e^{\alpha n_*} F_A\|f\|_\infty,\qquad
 \|K_0\|_\alpha=\|K_0\|_{\alpha,0}. \tag{5}
$$
Here $K_0$ denotes the represented operator, distinct from the fixed kernel $K$. This is a bound on a chosen representation. We use $1\le\alpha\le2$, $l=0,1$. For translation-invariant sums, include all translates with weights averaged over the cyclic group. Thus in products of two sums the relative translation is averaged uniformly. Complement can be averaged too, with the change of sign of a centered field absorbed into $f$. These averages cost no increase in (5). For fixed $L$, the operator column norm is at most $CL\|K_0\|_\alpha$, so all absolutely converging sums have their usual matrix meaning. Countable sums follow from the same absolute estimates as finite ones.

A symmetric sum here and below means invariance under translation and complement. It need not be Hermitian. Every labeled term also preserves charge.

A term is marked if it is a field term or its ordinary coefficient vanishes on both alternating restrictions to $A$. The ordinary term may act whenever the whole set $A$ fails to match a single alternating orientation. By (3) and by following an arc of length at most $2\operatorname{diam}A$ containing $A$, a translation-invariant marked sum $R$ obeys
$$
 \|R|n\rangle\|_1\le C\|R\|_\alpha B(n). \tag{6}
$$
This holds for sums of absolute contributions. In particular it does not require any sign cancellation between transitions.

For nonzero $\delta$ which acts on an alternating word $\Omega$, that word is unique from the sign at any changed site. Define $C_\delta$ by requiring agreement with $\Omega$ on the changed sites and their nearest neighbors, then applying the displacement, with coefficient one. This choice depends on $\delta$ alone. It strictly increases $B$ on every legal input: each boundary bond of the changed set was alternating and becomes defective. All other bonds keep their status. The changed set cannot be the whole ring since complementing an alternating word changes the charge by $N$.

Every symmetric sum decomposes into a scalar, a marked sum and a sum of these canonical creations. For a nonzero displacement subtract its amplitude on the alternating input times $C_\delta$. The remainder is marked. For zero displacement, pairing an ordinary term with its complement makes its values on the two alternating restrictions equal, so subtract their common value as a scalar. Field terms already vanish on both. These operations cost a fixed constant in (5) for the nonscalar parts, with all previous labels retained. The scalar is exactly the vacuum diagonal entry, possibly extensive. If the vacuum columns are scalar, the entire creation sum vanishes as a matrix: for each $\delta$ the numerical coefficients sum to zero on its unique alternating input, and the canonical operator is the same for all the labels.

Initially,
$$
 \mathcal H=D+R+V,\qquad R=U+O(r),\qquad V=O(r)
$$
in the norm $\|\cdot\|_{2,1}$, with $R$ marked and $V$ a creation sum. This follows from the exponential tails of Section 1 and the fact that $U$ is marked. In particular $\|R\|_{2,1}=O(w)$.

## 4. Commutator estimates

Let $A_0$ be a symmetric sum of canonical creations, without field factors. For an arbitrary symmetric sum $K_0$ of ordinary and field terms,
$$
 \|[K_0,A_0]\|_\alpha\le C\|K_0\|_{\alpha,1}\|A_0\|_{\alpha,1},
 \qquad \|[D,A_0]\|_\alpha\le C\|A_0\|_{\alpha,1}. \tag{7}
$$
All resulting terms have at most one field factor.

For the first inequality take sets $A,S$ with sizes $n_*,m_*$. Ordinary coefficients commute for disjoint sets, and there are at most $|A||S|$ overlapping relative translations. At an overlap $F_{A\cup S}\le F_A+F_S$. In the field case the commutator of the ordinary part with the creation still carries the one field on the input. The additional change of its reference word is supported where the creation changes the anchor $a$, another overlap. Both estimates cost at most $C n_*m_* F_A F_S$ after summing the allowed relative translations, apart from the common exponential and coefficient bounds.

The remaining change of the field is $\Pi_i(\delta')$ where $\delta'$ is the creation displacement. This term is ordinary even if the supports are disjoint. For each stencil center $j\in S$ and translate $h$, use
$$
 F_{A\cup(S+h)}\le F_A+F_S+\rho(i,j+h).
$$
Summing by (1), (4) and the budget $m_*$ gives the required bound. To check normalization, in (5) for the commutator the prefactor $1/L$ and averaging over relative translation contribute $1/L^2$, matching the product of the two norms. This proves the first estimate.

For a creation on alternating background $\Omega$, the energy difference on a legal input is
$$
 D(n+\delta)-D(n)
 =D(\Omega+\delta)+\sum_i d_i P_{i,a}(n) , \tag{8}
$$
where $a$ is any changed site. Indeed $n_a=\Omega_a$ there and the contributing pair kernel is $W$. By (1) and (2), $|D(\Omega+\delta)|\le C n_*$, expanding the quadratic energy as $\delta^t W(\Omega+\delta/2)$. This proves the second estimate of (7).

## 5. A linear equation with no radius loss

Suppose $R$ is marked, $V$ a creation sum, and $\|R\|_{\alpha,1}$ is sufficiently small. Write $P^\perp=1-P_0$ in this section, including the dipoles. We construct a symmetric canonical creation sum $A_0$ satisfying
$$
 P^\perp\{V+[D+R,A_0]\}P_0=0,\qquad
 \|A_0\|_\alpha\le C\|V\|_\alpha. \tag{9}
$$
The choice on each vacuum column is the negative inverse of $P^\perp(D+R)P^\perp$ applied to the corresponding column of $V$. Indeed $RP_0=0$ and $A_0P_0$ has image in $P^\perp$. To justify the bound with all labels kept, expand this inverse as
$$
 D^{-1}\sum_{j\ge0}(-P^\perp R P^\perp D^{-1})^j
$$
on $P^\perp$. The following estimate is the reason for including $R$ in the linear equation.

A path starting at $\Omega$ retains its union of sets $S$, total size $m_*$ and current word $\Omega+\Delta$ with displacement budget $m_*$ as in (2). Weight its absolute amplitude by $e^{\alpha m_*}F_S$. In one step with a term of $R$, take its set $A$, size $n_*$ and translate $h$. Put $A_h=A+h$ and denote the absolute coefficient on the current word by $c_h$, including its field value if present. Then
$$
 \sum_h F_{S\cup A_h} c_h
 \le C n_* F_A \|f\|_\infty F_S B(\Omega+\Delta). \tag{10}
$$
Here the current word is not a vacuum. To see (10), the $F_S$ part of the union bound uses $\sum_h c_h\le C F_A\|f\|_\infty B$ by (3) and marking. For overlapping sets, the extra $F_A$ part is charged to at most $|A||S|\le n_* F_S$ translates, using the uniform field bound. For disjoint sets, the ordinary marked terms vanish since the current word still agrees with $\Omega$ on $A_h$. For a field term the reference word is then $\Omega$ and the field value is exactly $\Pi_{i+h}(\Delta)$. The extra weight is bounded, for each stencil center $j\in S$, by $F_A+\rho(j,i+h)$. By (1), (4) this extra contribution is at most $C F_A m_*\|f\|_\infty$. Since $m_*\le F_S$ and $B\ge1$, this proves (10). In particular no second moment of the diameter is required from either term.

Now divide (10) by $D(\Omega+\Delta)\ge cB(\Omega+\Delta)$, include the factor $e^{\alpha n_*}$ and average the translates in the representation of $R$. Thus each step in the weighted path sum costs at most $C\|R\|_{\alpha,1}$. Projections discard paths, and the final $D^{-1}$ is bounded by a constant. The initial paths from $V$ on both vacuum words have total weight at most $2L\|V\|_\alpha$. For each final path insert its amplitude, with the inverse sign in (9), times $C_\Delta$ into $A_0$, retaining all path labels. This is permitted because $\Delta$ is legal on $\Omega$ and all the changed sites and neighbors are already in the union. No such displacement can reach the opposite vacuum by charge conservation. The geometric sum divided by $L$ proves (9). Averaging over the two symmetries preserves (9), since the linear equation is equivariant. Thus the loss-free inversion is proved.

## 6. Quadratic iteration

Start from $D+cI+R+V$ in the above form and replace it by its similarity under $e^{A_0}$, that is, multiply on the left by $e^{-A_0}$ and on the right by $e^{A_0}$. Write the result as
$$
 D+cI+R+\{V+[D+R,A_0]\}+Z. \tag{11}
$$
The braces have scalar vacuum columns by (9) and the distinct charges. Both scalars agree by complement symmetry. Consequently their decomposition in Section 3 has no net creation term. Only $Z$ can generate new creation terms.

Here are detailed bounds for the convergence. Put $\delta=\|V\|_\alpha$ and decrease the radius from $\alpha$ to $\alpha-\sigma\ge1$ with $0<\sigma\le1$. The elementary inequality $\|K_0\|_{\beta-\eta,1}\le C\eta^{-1}\|K_0\|_\beta$ follows by maximizing $t e^{-\eta t}$. Thus
$$
 b=\|A_0\|_{\alpha-\sigma/4,1}\le C\delta/\sigma,\qquad
 \|[D,A_0]\|_{\alpha-\sigma/4}\le C b.
$$
On the next interval of radii of length $\sigma/2$, an iterated commutator of order $l\ge1$ on a sum $K_0$ costs at most
$$
 (C l b/\sigma)^l\|K_0\|_{\alpha-\sigma/4}
$$
at the lower radius, by dividing that interval equally among the $l$ applications of (7), always using the same bound $b$ for $A_0$. Dividing by $l!$ makes this a geometric majorant when $C\delta/\sigma^2$ is sufficiently small. For terms from $D$ start with $[D,A_0]$, whose bound already contains $b$.

In $Z$ the $V$ terms have at least one commutator, the $R$ terms at least two, and the $D$ terms at least one more after the initial commutator. The respective bounds are $C\delta b/\sigma$, $C\|R\|_{\alpha,1}(b/\sigma)^2$, $C b^2/\sigma$. Therefore at $\alpha-3\sigma/4$,
$$
 \|Z\|\le C\sigma^{-4}\delta^2,
 \qquad \|V+[D+R,A_0]\|\le C\sigma^{-2}\delta .
$$
Split off the scalar change, retain the marked change in $R_+$, and form the new pure creation $V_+$ from $Z$. Use the last quarter interval for the additional size factor on $R_+$. We get
$$
 \|V_+\|_{\alpha-\sigma}\le C\sigma^{-4}\delta^2,\quad
 \|R_+-R\|_{\alpha-\sigma,1}\le C\sigma^{-3}\delta,\quad
 |c_+-c|\le C L \sigma^{-2}\delta. \tag{12}
$$
The estimates are for representations in which the vanishing canonical sums in the braces of (11) are discarded after summation.

Take $\alpha_j=1+2^{-j}$, $\sigma_j=2^{-j-1}$. For sufficiently small $\delta_0$ the recursion gives $\delta_j\le 2^{-6j}\delta_0$ by induction. Indeed the right side in the first inequality of (12) is at most $16C2^{-8j}\delta_0^2$. This ensures all the geometric smallness requirements and $\sum_j \sigma_j^{-3}\delta_j=O(\delta_0)$. The accumulated marked changes are $O(r)$ in $\|\cdot\|_{1,1}$, so $\|R_j\|_{\alpha_j,1}=O(w)$ remains small, by induction from the initial bound. These estimates also give convergence of the scalar series for every fixed $L$. The matrices $A_j$ satisfy $\sum_j\|A_j\|_{\rm op,1}\le CL\sum_j\delta_j<\infty$, where $\|\cdot\|_{\rm op,1}$ is the induced column norm. Products of the exponentials and their inverses thus converge for fixed $L$ to mutually inverse matrices. No uniform estimate of their condition numbers is needed.

We have proved exact similarity, preserving charge, translation and complement, to
$$
 \mathcal H_\infty=D+c_\infty I+R_\infty,\qquad
 R_\infty P_0=0,\qquad R_\infty-U=O(r)
 \quad\text{in the marked norm }\|\cdot\|_{1,1}. \tag{13}
$$

## 7. Accuracy of the compressed band after centering

For any symmetric sum $K_0$ define
$$
 \mathcal B(K_0)=P_1K_0P_1-\langle\Omega,K_0\Omega\rangle P_1
$$
for either alternating word. This linear map has induced column estimate
$$
 \|\mathcal B(K_0)\|_{\rm op,1}\le C\|K_0\|_1. \tag{14}
$$
Indeed scalars cancel, canonical creations increase $B$ so their compression vanishes, and only the marked remainder acts, with $B=2$ on the input. This step removes bulk terms before taking absolute values.

For a single iteration the centered effect of $[D+U,A_j]$ is zero, since $D+U$ preserves both sectors and $A_j$ has zero compression to each. Consequently the only changes to the centered band come from $[R_j-U,A_j]$ and $Z_j$. The first is bounded at radius $\alpha_j-\sigma_j/4$ by $C r \delta_j/\sigma_j$ by (7) and the marked change bound. Equations (11)–(14) now give
$$
 \left\|P_1(D+R_\infty)P_1-P_1\mathcal H P_1\right\|_{\rm op,1}
 \le C\sum_j (r\delta_j/\sigma_j+\sigma_j^{-4}\delta_j^2)
 \le C r^2. \tag{15}
$$
Here the original vacuum expectation is zero. This bound includes all winding and long hopping terms.

## 8. Identifying the two spectral edges

After subtracting $c_\infty$, the two-dimensional vacuum subspace is in the kernel. The other eigenvalues are those of the quotient block $P^\perp(D+R_\infty)P^\perp$. By (6) its perturbation satisfies
$$
 \|P^\perp R_\infty P^\perp D^{-1}\|_{\rm op,1}\le Cw.
$$
Column Gershgorin disks are contained in the disks about the unperturbed entries $D(n)$ of radii $CwD(n)$. Thus the $d$ cluster is isolated, all the remaining disks lie in $\Re z>d+\gamma/2$, and no quotient eigenvalue is zero. These statements hold for the linear homotopy multiplying $R_\infty$ by any number between zero and one. The final eigenvalues are real by similarity to the original Hermitian matrix. In particular the lowest two are exactly $c_\infty$. By the homotopy and symmetry, in each joint sector of charge and two-site translation containing a dipole there is precisely one eigenvalue in a fixed small disk about $d$, and there are no others there. One may count by the rank of the contour projection in each fixed sector.

Within that disk, $(Q(D+R_\infty)Q-z)^{-1}$ exists and
$$
 \|D Q(Q(D+R_\infty)Q-z)^{-1}\|_{\rm op,1}\le C
$$
by factoring on the right by $Q(D-z)Q$ and using (6) and the fixed classical margin. Both off-diagonal blocks between $P_1$ and $Q$ come from $R_\infty-U$, since $U$ preserves $P_1$ and is Hermitian. Hence
$$
 \|Q R_\infty P_1\|_{\rm op,1}+
 \|P_1 R_\infty Q D^{-1}\|_{\rm op,1}\le Cr ,
$$
where the inverse is only on $Q$. The Schur correction on $P_1$ therefore has induced column norm at most $C r^2$. All these operators between invariant spaces respect the same sector decomposition. On the one-dimensional dipole component of any such sector the Schur equation is scalar, and any scalar action there has absolute value at most the ambient induced norm. Combining with (15), the eigenvalue of this sector in the centered $d$ cluster differs by at most $C r^2$ from the corresponding eigenvalue of $P_1\mathcal H P_1$. Taking the minimum over sectors proves
$$
 \left|\frac{\Delta}{g\kappa}-\frac{\Delta_{\rm dip}}{g\kappa}\right|\le C r^2.
$$
Restoring units gives the claimed bound. The use of a nonunitary similarity does not require a Hermitian variational principle for the transformed operator.

## Scope of the proof

The input is the complete periodic diagonal, its isolated classical band, and the full hopping representation in the pinned proposal. The argument does not use an infinite-volume spectral limit or assume uniform similarity bounds. All remainders that affect the gap are first centered on the alternating sector or bounded relative to the diagonal in the quotient. The absolute vacuum energy itself is allowed to scale with the volume.


# Covariance of path monomials in a finite O(n) rotor tree

Research note, 3 December 2026. Consider free boundary conditions on a finite tree (or a finite tree carrying the support of all nonzero interactions). For unit spins \(\sigma_v\in S^{n-1}\) and finite \(J_e\ge0\), the Gibbs measure relative to independent uniform spins has density proportional to \(\exp(\sum_{e=uv}J_e\sigma_u\cdot\sigma_v)\). The following gives a restricted form of the invariant second Griffiths inequality asked in PC-621. The proof works for \(n\ge2\), including every \(n\ge3\) in that problem.

Let \(Y_e=\sigma_u\cdot\sigma_v\) for tree edges. For a simple path \(P\) of positive length with endpoints \(a,b\), put \(X_P=\sigma_a\cdot\sigma_b\). Consider
\[
 F=\prod_eY_e^{a_e}\prod_{P\in\mathcal P}X_P,\qquad
 G=\prod_eY_e^{b_e}\prod_{Q\in\mathcal Q}X_Q
\]
for arbitrary nonnegative integer exponents. Each path family separately is edge-disjoint. Paths in different families may coincide or overlap without restriction, and any paths may meet at a vertex. Length-one factors may always be absorbed in the integer powers. Set
\(\alpha_e=a_e+\boldsymbol1_{\{e\in\cup\mathcal P\}}\) and \(\beta_e=b_e+\boldsymbol1_{\{e\in\cup\mathcal Q\}}\).

Let \(m_{e,k}=\int_{-1}^1 t^k e^{J_e t}(1-t^2)^{(n-3)/2}dt/\int_{-1}^1 e^{J_e t}(1-t^2)^{(n-3)/2}dt\), so \(m_{e,0}=1\). Then
\[
 \operatorname{Cov}(F,G)\ \ge\
 \prod_e m_{e,\alpha_e+\beta_e}
 -\left(\prod_e m_{e,\alpha_e}\right)\left(\prod_e m_{e,\beta_e}\right)\ \ge 0. \tag{1}
\]
Moreover the left covariance is strictly positive precisely when both of the following conditions hold:

1. Some edge satisfies \(\alpha_e\beta_e>0\).
2. Every edge with \(J_e=0\) has \(\alpha_e+\beta_e\) even.

The strictness criterion was proposed by the independent reviewer. The two observable families may be added with nonnegative coefficients whenever (1) applies to every cross-pair of monomials. Arbitrary products may reuse the same nonlocal path within one color; such products are beyond the theorem.

## Independent edge frames

Root the tree. Sample a Haar orthogonal root frame \(U_o\in O(n)\). For each edge directed away from the root take an independent \(R_e\in O(n)\) with density proportional to \(e^{J_e(R_e)_{00}}\) relative to Haar measure. With \(U_v=U_uR_e\) at the child, set \(\sigma_v=U_v e_0\). Conditioning on a parent frame produces exactly the kernel \(e^{J_e \sigma_u\cdot \sigma_v}\) against surface measure, normalized by a site-independent constant. Multiplying the tree transition kernels verifies the Gibbs law; the spins on adjacent branches are generated independently given their parent.

Thus \(Y_e=(R_e)_{00}\) are independent with the one-variable laws above. Along any path, \(X_P=e_0^T\prod_{e\in P}R_e^{\epsilon_e}e_0\), with \(R_e^{-1}=R_e^T\) for traversal against the root orientation. The telescoping formula follows from \(U_a^TU_b\), so it includes paths passing through a branching point. Indices in every matrix element below refer to the original \(R_e\); traversal in the reverse direction swaps the two indices.

## First and second entry moments

Condition on \(Y_e=t\). The distribution is invariant under independent left and right multiplication by \(\operatorname{diag}(1,V)\), \(V\in O(n-1)\). A reflection of one perpendicular row or column shows
\[
 \mathbb E[R_{ij}\mid t]=t\,\delta_{i0}\delta_{j0},\quad
 \mathbb E[R_{ij}R_{kl}\mid t]=\delta_{ik}\delta_{jl}W_{ij}(t).
\]
Here \(W_{ij}=\mathbb E[R_{ij}^2\mid t]\). Orthogonality and perpendicular permutation symmetry give
\[
 W_{00}=t^2,\quad W_{0b}=W_{a0}=(1-t^2)/(n-1),\quad
 W_{ab}=(n-2+t^2)/(n-1)^2\quad (a,b>0).
\]
In particular these are nonnegative and even. Using \(O(n)\), including reflections, merely supplies auxiliary frames; their spin marginal is the specified spherical model. For \(n=2\) the same formulas apply.

Expand every path matrix product by summing all its intermediate coordinate indices. In \(F\) alone each used path edge is traversed once and every contributing index is zero. Therefore \(\mathbb EF=\prod_e m_{e,\alpha_e}\); similarly \(\mathbb EG=\prod_e m_{e,\beta_e}\). In \(FG\) an edge is crossed zero, one, or two times by path factors. Its integrated entry, including the local power \(Y_e^{a_e+b_e}\), is either zero by reflection, a moment \(m_{e,k}\), or an integral of \(t^kW_{ij}(t)\) against the tilted law. Each is nonnegative. Indeed conditional on \(|t|=r\), the sign has expectation \(\tanh(J_e r)\ge0\). Independence makes every indexed global term nonnegative. The assignment having all coordinate indices zero contributes exactly \(\prod_e m_{e,\alpha_e+\beta_e}\), which proves the first inequality.

For one tilted cosine \(T\), condition on \(r=|T|\). The conditional means of its powers are \(r^k\) for even \(k\) and \(r^k\tanh(Jr)\) for odd \(k\). Both are nondecreasing and nonnegative in \(r\). The conditional covariance of any two powers vanishes unless both are odd, in which case it is \(r^{a+b}\operatorname{sech}^2(Jr)\). The total covariance formula, followed by the Chebyshev association inequality for the scalar radius, gives \(m_{a+b}\ge m_a m_b\). Since all moments are nonnegative, multiplication proves the second inequality in (1).

## Exact zero cases

If no edge is used by both sides, \(F\) and \(G\) depend on disjoint families of independent frame increments. If an edge at \(J_e=0\) has \(\alpha_e+\beta_e\) odd, every integral for \(FG\) vanishes on this edge: the parity of its integrand is exactly the sum of the local powers and the traversal count, since two-entry moments are even. At least one of \(\mathbb EF,\mathbb EG\) also vanishes. These are valid zero mechanisms.

Suppose both listed conditions hold. Then every \(m_{e,\alpha_e+\beta_e}>0\). If \((\mathbb EF)(\mathbb EG)=0\), (1) is already strict. Otherwise, on any shared edge at positive coupling, the conditional means for two positive powers are strictly increasing in \(r\), and the radius has a nondegenerate continuous law. At \(J_e=0\), positivity of both individual moments forces both exponents even; their conditional means are again strictly increasing. Thus one factor in the one-variable comparison is strict, and all remaining factors are positive. This proves the characterization.

## Exact binary transfer formula

Write \(d_e=a_e+b_e\) and \(\ell_e\in\{0,1,2\}\) for the total number of path traversals. After identifying the two occurrences of each doubly traversed half-edge, create a local graph at each vertex \(v\). The nodes are the incident used half-edges. Whenever a path passes through \(v\), join its entering and exiting half-edges, keeping the two separate joins when the two colors use the same turn. Pin a half-edge to coordinate zero if its path ends at \(v\) or if the edge is singly traversed. Path multiplication identifies indices along each join. The nonzero two-entry moment identifies the coordinate of the two traversals at each end of their common edge. Consequently every local connected component has one common coordinate. The components without any pin are cycles alternating between the two colors, allowing a two-edge cycle formed by the same turn in both colors.

For every unpinned component \(C\), sum a binary label \(s_C=0,1\). Label zero represents the longitudinal coordinate, and label one represents any of the \(n-1\) transverse coordinates; write \(s=0\) for components containing a pin. For a doubly used edge let \(C_v(e),C_w(e)\) be the components at its two ends. Define
\[
 U_e=\begin{pmatrix}
 m_{e,d_e+2}&(m_{e,d_e}-m_{e,d_e+2})/(n-1)\\
 (m_{e,d_e}-m_{e,d_e+2})/(n-1)&((n-2)m_{e,d_e}+m_{e,d_e+2})/(n-1)^2
 \end{pmatrix}.
\]
The exact joint moment is
\[
 \mathbb E FG=
 \prod_{\ell_e=0}m_{e,d_e}\prod_{\ell_e=1}m_{e,d_e+1}
 \sum_{s}(n-1)^{\sum_C s_C}
 \prod_{\ell_e=2}U_e\big(s_{C_v(e)},s_{C_w(e)}\big).
\]
Indeed the two-entry moments depend only on whether each end index is longitudinal or transverse; they do not require the index at one end to equal the index at the other. Each transverse local component therefore contributes exactly \(n-1\) choices. The graph whose nodes are local components and whose edges are the doubly traversed physical edges is a forest: any cycle would give a closed trail in the physical tree traversing each of its physical edges at most once. Products contributed by pinned components can be held fixed. Summing each free leaf's two labels inwards gives the exact joint moment in \(O(|V|)\) scalar operations once the local scalar moments and path incidences are given. Constructing path incidences from explicitly listed paths is linear in their total length (at most \(2|E|\) for the two colors).

At finite couplings and \(n\ge3\), every entry of \(U_e\) is strictly positive whenever the required parity condition holds at zero-coupling edges of multiplicity two. This follows immediately by integrating the displayed strictly positive even conditional functions on \(0<|t|<1\) with the conditional sign mean. Thus, if the parity condition holds globally, the first inequality in (1) is an equality exactly when there is no unpinned alternating cycle at any vertex. Otherwise at least one assignment with a transverse index contributes strictly above the all-zero lower bound. This equality question concerns the extra angular contribution; the criterion above characterizes the vanishing of the full covariance.

For example, on a four-leaf star take \(F=X_{12}X_{34}\) and \(G=X_{13}X_{24}\), numbering the leaves cyclically. The center has a single unpinned alternating four-cycle; the leaves are pinned. With optional edge powers as before, the angular increment over the longitudinal term is exactly
\[
  (n-1)^{-3}\prod_{i=1}^4(m_{i,d_i}-m_{i,d_i+2}).
\]
At \(n=3,\ J_i=0,\ d_i=0\), this gives \(2/81\). The all-zero term is \(1/81\), so the joint moment is \(1/27\), whereas each separate mean is zero. Direct integration against independent sphere spins gives the same number by one trace of four identity matrices divided by \(3^4\).

The finite-coupling crossing has a separate physical-spin verification. Condition on the central spin and let \(P_0\) project onto its span. With local degree \(d_i\), the conditional second-moment tensor at leaf \(i\) is
\[
 M_i=\mathbb E[Y_i^{d_i}\sigma_i\sigma_i^T\mid\sigma_0]
 =m_{i,d_i+2}P_0+
 \frac{m_{i,d_i}-m_{i,d_i+2}}{n-1}(I-P_0).
\]
The four observed dot products contract to one trace of the four matrices. Multiplying the commuting projectors gives the longitudinal product plus the displayed increment. The four observable edges on the leaves, together with the interaction star, form exactly the four-wheel \(W_4\); the four observable factors share no center. At \(n=3,\ d_i=0,\ (J_i)=(1/8,1/7,1/6,1/5)\), the covariance is \(0.037038306363279709\ldots\), and its scalar lower bound is \(0.012516934476451510\ldots\). Direct spherical integration with rational Taylor remainders independently encloses these quantities in \([0.0370382974477,0.0370383152782]\) and \([0.0125169344764,0.0125169344765]\), respectively.

## What breaks at three paths per edge

The second-moment argument cannot be applied without controlling congestion. In the same conditional frame law,
\[
 \mathbb E[R_{i0}R_{ij}R_{0j}\mid R_{00}=t]
   =-\frac{t(1-t^2)}{(n-1)^2},\qquad i,j>0 .
\]
To check it, sum the identity over \(i,j>0\); column orthogonality gives \(\sum_{i>0}R_{i0}R_{ij}=-tR_{0j}\). All \((n-1)^2\) summands have the same expectation by perpendicular permutation symmetry. Hence the third entry moment can be negative at a strictly ferromagnetically favored angle. This is an obstruction to the entrywise proof, not a negative Gibbs covariance.

## Sources and relation to prior results

The OpenPhysics-Bench task card for Frontier 64 credits a prior forest positivity result to GPT-6.2 Astra, together with three-site and rank-one-block results. The organizers classify them as unscored and unaudited. The published summary gives a statement of scope with no displayed bound, transfer matrix, or equality classification. The present forest inequality has an earlier public qualitative claim. The proposed refinements are (1), its strictness conditions, and an exact two-state formula for an explicitly specified set of observables. The benchmark's official scoring objective is a certified negative covariance. [OpenPhysics-Bench task card at the checked revision](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-on-rotor-griffiths2/blob/2d5e5cb5229a8ce46d588cfaaef114460d076615/README.md)

Herbst's Theorem 2.1 proves the invariant Griffiths inequalities for arbitrary monomials at zero couplings. Abdesselam investigates related non-Abelian inequalities and determinantal limits. Tomar proves comparisons between two scalar products on several graph classes, including marked graphs without a \(W_4\) minor for \(n=3\), and monomials with a common observation vertex for \(n=3,4\) (Theorem 3.2). The present quantitative theorem concerns tree interactions, arbitrary finite local bond powers, and possibly crossing nonlocal observables without a common observation vertex for all \(n\ge3\). The pair, common-center, and noninteracting subcases intersect these earlier results. The earlier general-looking claim by Lees was withdrawn by its author over an invalid bijection. The tree bond independence and generic sum-product recursion are established tools. [Herbst](https://arxiv.org/abs/2209.11850) · [Abdesselam](https://arxiv.org/abs/2207.07603) · [Tomar, Theorems 1.1–1.3 and 3.2](https://hexagonmath.org/pdf/2611.01234v1) · [Lees, withdrawal](https://arxiv.org/abs/2205.12928)

The companion program checks the binary formula by direct Cartesian spherical integration on 56 rationally soluble tree examples with edge kernels \(1+c_eY_e\), including independent spins. The exact transfer formula applies to these kernels by the same independent-frame calculation; the conditional sign mean is \(c_e|Y_e|\). A 1500-edge path with identical endpoint observations gives the exact joint moment \(1/3\) at \(n=3,\ J=0\). Further finite-temperature stress checks use exponential Gibbs weights, 2200 trees, and the published four-star reference case. [Verification output](verification.json) · [Independent Cartesian checks](check_tree_moments.py) · [Binary transfer implementation](tree_moments.py)

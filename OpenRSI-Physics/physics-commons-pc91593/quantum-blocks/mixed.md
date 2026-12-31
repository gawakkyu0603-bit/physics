# A quantum reference split within each flag

Use the notation of the companion proofs of the allocation and lifting lemmas. The factorization below concerns **marginals**, so the physical coordinates of $A$ and the factorization of Bob's output as $B C$ need not exhibit the decomposition.

**Theorem.** In [PC-91593](https://github.com/OpenRSI-Foundation/physics-commons/issues/15778) suppose the target reduction on $RY$, $Y=BC$, is $\bigoplus_g p_g\theta_g$ with orthogonal reference subspaces $R_g$ and orthogonal output subspaces $Y_g$. Discard unused zero-weight labels. In isometric local coordinates within each pair of subspaces suppose
$$
 \begin{aligned}
 R_g&=R_{gL}\otimes R_{gS},\qquad Y_g=Y_{gL}\otimes Y_{gS},\\
 \theta_g&=|\phi_g\rangle\langle\phi_g|_{R_{gL}Y_{gL}}\otimes
                           \omega_{g,R_{gS}Y_{gS}},\\
 \operatorname{Tr}_C\theta_g&=\eta_{g,R_{gL}B}\otimes \tau_{g,R_{gS}},
 \qquad \tau_g=\operatorname{Tr}_{Y_{gS}}\omega_g.
 \end{aligned}
 \tag{1}
$$
The last trace over $C$ uses the physical embedding into $BC$. The density matrices $\eta_g,\omega_g$ may both be mixed and entangled. In particular a product input on $R_gB$ is unnecessary. With at most $m$ forward bits and free feedback,
$$
 f_{\rm EA}(m)\ \ge\
 \frac{f_{\rm NS}(m)}{4\cdot27^2 (m+1)^2[1+(1+\sqrt2)m]^2}.
 \tag{2}
$$
Hence the exponents agree at every rate. Pure conditional targets correspond to trivial $R_{gS},Y_{gS}$, and conditional product inputs to trivial $R_{gL},Y_{gL}$. The same statement covers combinations of these two cases in different blocks and arbitrary tensor products of such combinations.

**Proof.** A local change of purification on Alice represents each conditional input by
$$
 |u_g\rangle_{R_{gL}D_g B}\otimes |s_g\rangle_{R_{gS}E_g}
$$
purifying $\eta_g$ and $\tau_g$. The target conditional purification can be taken as
$|\phi_g\rangle_{R_{gL}Y_{gL}}\otimes|v_g\rangle_{R_{gS}A'_gY_{gS}}$
where $v_g$ purifies $\omega_g$. Alice has orthogonal flags on the input and on the target. These follow from the block-diagonal reductions with orthogonal reference supports. Coordinates can be chosen in enlarged spaces, with inverse isometries on occupied supports completed to channels. For upper bounds one may extract the required flags from a physical target by projecting onto the support of its purifying system and applying an isometry. Such a contraction cannot increase the two norm bounds used for the residual map.

In the lifting lemma the filtered input on label $g$ at scale $K$ is thus
$$
 ((I\otimes S_{g,K})|u_g\rangle)\ \otimes |s_g\rangle ,
$$
where the positive filter acts on $B$ alone. There is no normalization. The projected Bob output is in $Y_g$, which may be identified isometrically with the displayed tensor factors. The residual map $U$ from $D_g E_g B$ to $A'_g Y_{gL} Y_{gS}$ has operator norm at most one and Bob-to-Alice causal norm at most $\sqrt{J}$, $J=2^m/K$. These are exactly the constraints for $H_{\log_2 J}$ in allocation.md. The amplitude to which the lifting lemma applies is the product **test** evaluated on $U$, with no assumption that $U$ factors. The first test is from the filtered $u_g$ to $\phi_g$ with trivial Alice output. The second is from $s_g$ to $v_g$ with trivial Bob input. Equation (B) of allocation.md gives the requisite squared-overlap fraction
$$
 \gamma=\big[27^2(1+(1+\sqrt2)m)^2\big]^{-1}.
$$
A lower bound for overlap with this purification also bounds squared fidelity after discarding Alice from below. The maximizing bit allocation can depend on $g$ and $K$. Both rounded protocols are forward-only and their entire padded classical strings fit into one register of $\log_2 J$ bits. They can be controlled by the true and decoded labels at the respective parties. All finite entangled resources for every possible branch can be supplied in advance. Apply the lifting lemma with this common schedule. Its decoder success fraction $1/4$ and its $m+1$-term amplitude decomposition give (2).

For $n$ copies, use all strings of flags and regroup all $L$ systems and all $S$ systems. The filters can couple the $n$ Bob inputs arbitrarily. They still act entirely on the merging side of the conditional input. Only **one** allocation bound is needed for each whole string, so the loss in (2) is polynomial for $m=\lfloor nr\rfloor$. Taking normalized logarithms proves equality. At $m=0$ Bob can implement the comparator and return its environment to Alice, giving exact equality by Uhlmann's theorem.

**Example.** Let $R=G R_L R_S$, $C=G' C_L C_S$ and $Y=B C$, with all factors qubits except $\dim C_L=4$. Use two equally likely labels in $G,G'$. Put
$$
 |\chi\rangle=\sqrt{2/3}|00\rangle+\sqrt{1/3}|11\rangle,\qquad
 \eta_0=\tfrac34|\chi\rangle\langle\chi|+\tfrac1{16}I_4,\qquad
 \eta_1=(I\otimes H)\eta_0(I\otimes H)^*
$$
on $R_L B$, where $H$ is Hadamard. Set $\omega_0=\omega_1=\eta_0$ in the coordinates $R_S C_S$. For each flag choose any purification $\phi_g$ of $\eta_g$ on $R_L B C_L$, and let $Y_{gL}=B C_L$, $Y_{gS}=C_S$ within $G'=g$. Condition (1) holds. Both two-qubit states have a negative partial-transpose eigenvalue $1/16-\sqrt2/4$ and rank four. The Bob reductions have eigenvalues $5/8,3/8$ and do not commute. Each conditional target is mixed, and the reference is quantum even at input. Consequently neither the classical-reference examples in [#16266](https://github.com/OpenRSI-Foundation/physics-commons/issues/16266) nor a requirement of conditional product inputs applies in these blocks.

This example also rules out changing the flag basis to recover either single case. A decomposition with only product inputs would make the full reference and Bob's input separable, contrary to the negative partial transpose after a local flag projection. For a decomposition with only pure targets one needs exactly as many blocks as the rank of the target reduction, since the supports are orthogonal. Here that rank is eight, equal to the dimension of the reference. Each reference subspace would therefore have dimension one, making the target reduction separable across the reference and Bob's output. Tracing out the transferred system already contradicts that conclusion. The same rank count and the same entanglement obstruction persist under all tensor powers.

The argument needs the conditional product structure of the two tests. It leaves the general problem open.

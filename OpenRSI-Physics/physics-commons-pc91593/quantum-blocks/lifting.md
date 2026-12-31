# Coherent decoding followed by redistribution within orthogonal blocks

For [PC-91593](https://github.com/OpenRSI-Foundation/physics-commons/issues/15778) let $Y=BC$ and let $f_j(m)$ denote optimal squared fidelity with the full pure target, for $m$ forward classical bits, free backward classical communication, and assistance $j$. We use [George, Berta and Tomamichel (GBT)](https://arxiv.org/abs/2612.34883), especially Lemma 6.2, the proof of Theorem 6.4 and Appendix A. All systems are finite dimensional.

Assume there are mutually orthogonal subspaces $R_g$ of $R$ and mutually orthogonal subspaces $Y_g$ of $Y$ such that
$$
 \rho_{RY}=\bigoplus_g p_g \rho^g,\qquad
 \operatorname{supp}\rho^g\subseteq R_g\otimes Y_g .
 \tag{1}
$$
The $p_g$ are positive probabilities and the $\rho^g$ are normalized. No commutation or product assumption is made on the input marginals $\operatorname{Tr}_C\rho^g$.

**Pure-block theorem.** If every $\rho^g$ is pure, then
$$
 f_{\rm EA}(m)\ \ge\ \frac{f_{\rm NS}(m)}{108(m+1)^2}.
 \tag{2}
$$
In particular the EA and NS exponents coincide at every rate. We give a lifting criterion for mixed blocks as well.

## 1. Divide the communication budget

Use purifications $|\xi_g\rangle_{R_g X_g B}$ of the input marginals and $|\psi_g\rangle_{R_g A_g Y_g}$ of $\rho^g$. Alice's input and output spaces are $X=\bigoplus_g X_g$ and $A=\bigoplus_g A_g$. The input and target vectors are the corresponding coherent sums with coefficients $\sqrt{p_g}$. For pure blocks take $\dim A_g=1$. On input Alice can pass between presentations by the corresponding local isometry on the occupied support, completed to a channel elsewhere. On output, for the converse, first project Alice's original output onto its occupied target support and then identify that support isometrically with the new target support. This single contraction preserves the exact target overlap, since its adjoint takes the new target back to the original one. The resulting CP map may lose trace, and its Bob marginal remains CP-dominated by the original Bob marginal. In the constructive direction Alice can use the original target purification in the final Uhlmann step.

Fix an NS protocol of squared fidelity $f$ and write $M=2^m$. There is a contraction $W:XB\to AY$ with
$$
 |\langle\psi|W|\xi\rangle|^2=f,\qquad
 \operatorname{Tr}_A\circ\operatorname{Ad}_W
 \ \le_{\rm CP}\ M\,\Omega\circ\operatorname{Tr}_X
 \tag{3}
$$
for a channel $\Omega:B\to Y$. Identity actions on the reference are understood and $\operatorname{Ad}_W(H)=WHW^*$. Indeed, use the adaptive converse in GBT Lemma 6.2 and take a unit-norm combination of the protocol's Kraus operators aligning their target amplitudes. This retains the squared overlap and is CP-dominated by the protocol, as in GBT Theorem 6.4. If $f=0$ the desired comparison is trivial.

Compress $W$ at input $X_g$ and output $A_gY_g$ to obtain $W_g$. Write $\Pi_g$ for the output projection on $Y_g$, $\Omega_g=\operatorname{Ad}_{\Pi_g}\circ\Omega$, and $T_g=\Omega^*(\Pi_g)$. Thus $\sum_g T_g\le I$, and
$$
 \operatorname{Tr}_{A_g}\circ\operatorname{Ad}_{W_g}
 \le_{\rm CP} M\,\Omega_g\circ\operatorname{Tr}_{X_g},\qquad
 W_g^*W_g\le I,\quad W_g^*W_g\le M I_{X_g}\otimes T_g .
 \tag{4}
$$
Restricting Alice's output before tracing it can only decrease the CP map. The last bound follows by taking traces.

For $K=1,2,4,\ldots,M$, let $P_{g,K}$ be the spectral projection of $T_g$ on $(1/(2K),1/K]$ if $K<M$ and on $(0,1/M]$ if $K=M$. Set
$$
 S_{g,K}=
 \begin{cases}
 P_{g,K}&K<M,\\
 (MT_g)^{1/2}P_{g,K}&K=M .
 \end{cases}
$$
For fixed $K$ abbreviate $S=S_{g,K}$ and $J=M/K$. Define $U_{g,K}=W_g(I\otimes S^+)$, with the Moore–Penrose inverse. Then
$$
 \sum_g S_{g,K}^2\le 2KI,\qquad
 \|U_{g,K}\|\le1,\qquad \|U_{g,K}\|_{B\to X_g}\le\sqrt J .
 \tag{5}
$$
Indeed $S^2\le 2KT_g$ and $0\le S\le I$. The ordinary contraction bound uses $S^+=P_{g,K}$ on the main bands and the last inequality of (4) on the tail. For the causal norm, precompose (4) by the inverse filter. The resulting comparator on Bob is $M\,\Omega_g\circ\operatorname{Ad}_{S^+}$ with adjoint at the identity equal to $M S^+ T_g S^+\le JI$. This is a feasible witness for the squared causal norm in GBT (87)–(89).

Define $|\xi_{g,K}\rangle=(I\otimes S_{g,K})|\xi_g\rangle$ and $a_{g,K}=\langle\psi_g|U_{g,K}|\xi_{g,K}\rangle$. Since $W_g$ annihilates the kernel of $T_g$ on Bob's input by (4), the sum over bands restores $W_g$, including when $M=1$. Orthogonality on $R$ gives $\sqrt f=|\sum_{g,K}p_g a_{g,K}|$. Hence one common $K$ satisfies
$$
 \sum_g p_g |a_{g,K}|\ge \sqrt f/(m+1).
 \tag{6}
$$

## 2. A decoder retaining the quantum input

Suppose $0\le S_g\le I$ and $\sum_g S_g^2\le 2KI$. With $K$ forward message values and shared randomness, Alice knowing $g$ can have Bob produce a guess and a residual quantum register such that the subchannel for a correct guess, averaged over the randomness, dominates $\frac14\operatorname{Ad}_{S_g}$ in CP order. No simultaneous diagonalization is required.

Set $G_g=S_g^2/2$. Append at least $K$ dummy labels, with total label count $N\ge2K+1$, and divide $KI-\sum_g G_g$ equally among them. Thus all $G_i$ are positive contractions with sum $KI$. Let $F_i=I-G_i$ be failure Kraus operators. Put
$$
 r=1-\frac{K}{N-1},\qquad
 A_g=rI+\frac{G_g}{N-1},\qquad h=1-(1-1/N)^K .
$$
Share an array of $L$ rows and $K$ columns of independent uniform labels. Alice sends the column of the first occurrence of $g$ in row-major order, using column one if absent. Bob tests that column from the top. At row $k+1$, $0\le k<L$, for a real label $i$ use, in addition to failure $F_i$, the success Kraus operator
$$
 B_{i,k}=\frac{\sqrt3}{2} r^k S_i A_i^{-k}.
$$
This is legitimate since $A_i\ge rI>0$ commutes with $S_i$ and
$B_{i,k}^*B_{i,k}\le 3S_i^2/4\le I-F_i^2$.
Complete the instrument with a terminating abort outcome. For a dummy use failure and abort only. On success report the label and keep the post-test register. On abort or exhaustion use any default guess and state.

The event that the first occurrence lies in row $k+1$ has probability $h(1-h)^k$. Conditional on this event and the selected column, its earlier entries $i_1,\ldots,i_k$ are independent uniform labels excluding $g$. Hence the ordered product $P=F_{i_k}\cdots F_{i_1}$ has mean $A_g^k$. We count the joint branch of all $k$ failures and success at that occurrence. Its averaged subchannel dominates
$$
 \mathbb E\operatorname{Ad}_{B_{g,k}P}
 \ \ge_{\rm CP}\ \operatorname{Ad}_{B_{g,k}\mathbb EP}
 =\tfrac34 r^{2k}\operatorname{Ad}_{S_g}.
$$
The CP inequality follows by expanding the mean square of the centered Kraus operator. The factor $A_g^{-k}$ ensures an exact amplitude identity even on entangled inputs. We have not conditioned the distribution of $P$ on measurement outcomes.

Finally $h/(1-h)\ge K/(N-1)>(1-r^2)/2$. Thus $h\sum_{k=0}^{L-1}((1-h)r^2)^k$ exceeds $1/3$ for some finite $L$, proving the claim.

## 3. Lifting a local comparison

Write $\mathcal F(\rho,\tau)=\|\sqrt\rho\sqrt\tau\|_1$ also for subnormalized positive operators. Suppose for the chosen band and each $g$ there is an EA protocol $\Gamma_g$ on $X_g B$ with Bob output in $Y_g$, with a common finite communication schedule costing at most $\log_2 J$ forward classical bits, such that
$$
 \mathcal F\left(\rho^g,(\operatorname{id}_{R_g}\otimes\Gamma_g)
 (|\xi_{g,K}\rangle\langle\xi_{g,K}|)\right)
 \ge\sqrt\eta\, |a_{g,K}|.
 \tag{7}
$$
Here $\Gamma_g$ denotes the Bob marginal, tracing out Alice's remaining systems. A sufficient condition is CP domination of $\eta\operatorname{Tr}_{A_g}\circ\operatorname{Ad}_{U_{g,K}}$ by this marginal. This follows by monotonicity of the square root in positive order and taking the indicated purifications. If factors vary by block, one can retain their individual square roots inside the sum below.

Use Section 2 with $S_g=S_{g,K}$ followed by the local protocols. Alice controls her part by the true label and Bob controls his by the guess. Pre-share the product of all the required resource states, using the matching factors on a correct branch. Pad the local spaces and define each side's controlled operations on every local input, so even disagreement produces a valid protocol. The joint correct branch implements the desired local protocol on the residual state, since it uses fresh resources. No success indicator has to be sent to Alice.

Implement the whole protocol coherently. Alice keeps an extra copy of $g$. Use entangled copies of random seeds, and isometric dilations with retained histories for the instruments and local operations. Copy each forward message $j$ coherently by adding it modulo its alphabet size $D$ to Alice's half of a fresh maximally entangled pair and sending the measured sum $l$. Bob maps his label $k$ to $l-k$. Each corrected transcript implements $|j\rangle\mapsto D^{-1/2}|j\rangle|j\rangle$, so it reveals no data. Use power-of-two alphabets with the stated bit costs. Backward messages can be teleported coherently. Bob returns all registers except $Y$ to Alice by backward teleportation, including history and unused resource systems. After removing the independent corrected transcripts the state is pure.

Tracing out Alice produces a block diagonal marginal in $R_g$ because her copy of $g$ remains distinct. Within block $g$ the retained histories give precisely the ordinary averaged protocol law. Its Bob-reference state dominates one quarter of the state on the left of (7) by CP order and Section 2, since other branches add positive terms. Thus the total root fidelity of the $RY$ marginal with (1) is at least $\frac12\sum_g p_g\sqrt\eta\,|a_{g,K}|$. Alice holds the full purification and can attain at least this overlap with the pure target by Uhlmann's theorem, adding and discarding an auxiliary register if needed. The forward cost is $\log_2 K+\log_2 J=m$. Equation (6) proves
$$
 f_{\rm EA}(m)\ge\frac{\eta f}{4(m+1)^2}.
 \tag{8}
$$

## 4. Consequences

For pure blocks the Alice output of $U_{g,K}$ is trivial. By (5), [GBT Proposition A.2](https://arxiv.org/pdf/2612.34883v1#page=72) supplies the sufficient CP bound in (7) with $\eta=1/27$ and one forward message padded to $J$ values. Taking the supremum over NS protocols proves (2). The hypotheses persist under tensor products, with the block label a string. The logarithm of the loss at $m=\lfloor nr\rfloor$ is $o(n)$ and GBT Theorem 1.2 gives existence of the NS exponent. Both fidelities are positive by independent maximally mixed replacement.

More generally, if $\|U_{g,K}\|_{X_g\to B}\le D$ for every required residual, with $D\ge1$, take $q=\lfloor\sqrt J\rfloor$ and apply GBT Lemma A.1 to $q U_{g,K}/(D\sqrt J)$. Its two causal norms are at most $q$ and $1$, respectively. Teleportation uses $q^2\le J$ forward values. Since $J\le3q^2$, (7) holds with $\eta=1/(27D^2)$. A uniform subexponential bound on $D$ thus suffices in tensor powers. The argument does not assert such a bound for arbitrary mixed blocks.

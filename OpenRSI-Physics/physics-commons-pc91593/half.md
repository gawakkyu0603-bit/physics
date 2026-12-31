# A one-shot factor of at least one half for redistribution with classical marginals

For [PC-91593, proposal #15778](https://github.com/OpenRSI-Foundation/physics-commons/issues/15778), write $Y=BC$ for Bob's final system and let $f_j(m)$ denote the optimal **squared** fidelity with the pure target in the one-shot problem with at most $m$ forward classical bits and free backward classical communication. All systems are finite dimensional.

**Theorem.** Suppose the input and target marginals of the pure source admit expressions
$$
 \rho_{RB}=\sum_{x,b}p_x p(b|x)|x,b\rangle\langle x,b|,\qquad
 \rho_{RY}=\sum_{x,y}p_x q(y|x)|x,y\rangle\langle x,y|.
 \tag{1}
$$
These are product orthonormal bases, using the same basis of $R$. The basis of $Y$ may be entangled across $B,C$ and need not be related to that of Bob's input. Put $M=2^m$. Then
$$
 \boxed{\quad \frac{M}{2M-1}\, f_{\rm NS}(m)
               \ \le\ f_{\rm EA}(m)\ \le\ f_{\rm NS}(m).\quad}       \tag{2}
$$
Consequently $E_{\rm EA}(r)=E_{\rm NS}(r)$ at every rate for these sources, including every classical distribution on $RBC$ with arbitrary purification. The hypothesis concerns the two marginals. Coherence of the pure target must be preserved.

[George, Berta and Tomamichel (GBT)](https://arxiv.org/abs/2612.34883) provide the adaptive converse in Theorem 6.1 and evaluate their NS information quantity for classical distributions in Theorems B.6 and B.7. The proposal-list method is related to [Oufkir, Fawzi and Berta, Proposition 2.1](https://arxiv.org/pdf/2410.08140v1#page=6) for classical channel simulation. The coherent copying primitive is standard, see [Harrow](https://doi.org/10.1103/PhysRevLett.92.097902). Here a bound on a compressed quantum effect permits a single flow directly from lists to output labels. The construction uses no separate rejection step.

## 1. A bound for every subset of output labels

By a local isometry with ancillas on Alice's side the input has the form
$$
 \sum_{x,b}\sqrt{p_x p(b|x)}\,|x\rangle_R |x,b\rangle_{\rm Alice}|b\rangle_B.
$$
This is a purification of the first state in (1). A protocol on the original input extends to this presentation by a local inverse on the occupied support, completed arbitrarily to a channel elsewhere. Fix an NS protocol with channel $\Lambda$ in this presentation and squared fidelity $f$. The adaptive converse in [GBT, pp. 51–54](https://arxiv.org/pdf/2612.34883#page=51) gives a channel $\Omega$ with no signalling from Alice to Bob and $\Lambda\le_{\rm CP} M\Omega$. Thus $\Omega$ on Bob's output alone is a channel of his input alone. Let $T(y|b)$ be the resulting stochastic matrix upon preparing $|b\rangle$ and measuring in the $Y$ basis. It does not depend on $x$.

Measure $R,Y$ after $\Lambda$ in the displayed bases and denote the joint distribution by $p_x Q(y|x)$. Only $p_x>0$ need be considered. By monotonicity of fidelity under partial trace and measurement,
$$
 f\le \left(\sum_{x,y}p_x\sqrt{q(y|x)Q(y|x)}\right)^2.             \tag{3}
$$
These measurements are for the bound only.

Fix $x$ and a subset $S$ of the output labels. Put $\Pi_S=\sum_{y\in S}|y\rangle\langle y|$. Compress the Heisenberg effect $\Lambda^*(I\otimes\Pi_S)$ by the isometry $|b\rangle\mapsto|x,b\rangle|b\rangle$, obtaining $L$. One can restrict to $b$ with $p(b|x)>0$. Then
$$
 0\le L\le I,\quad L\le D,\qquad D=\operatorname{diag}_b\big(M T(S|b)\big).
$$
Indeed the corresponding effect of $\Omega$ is identity on Alice's input tensored with a Bob effect. Its compression is diagonal by orthogonality of the Alice vectors. The probability $Q(S|x)$ is the quadratic form of $L$ on the vector with entries $\sqrt{p(b|x)}$, with all off-diagonal contributions included.

For $c=M/(2M-1)$, the two bounds imply
$$
 L\le [(1-c)I+cD^{-1}]^{-1}
    =c^{-1}D\big(I+(1-1/M)D\big)^{-1}.                           \tag{4}
$$
For the first expression work on the support of $D$, since positivity and $L\le D$ force $L$ to vanish on its kernel. If $L$ is invertible there, $L^{-1}$ dominates both $I$ and $D^{-1}$, hence their indicated convex combination. In general add $\epsilon I$ to $L,I,D$ before inverting, take the same convex combination of inverse upper bounds, invert again and let $\epsilon\downarrow0$. The last expression in (4) extends by zero on the kernel.

For $0\le u\le1$ one has
$$
 1-(1-u)^M \ge \frac{Mu}{1+(M-1)u},
$$
because $(1-u)^{M-1}(1+(M-1)u)\le1$ by arithmetic-geometric mean. At $M=1$ this is equality. Applying the scalar inequality to (4) yields
$$
 c\,Q(S|x)\ \le\ \sum_b p(b|x)\big[1-(1-T(S|b))^M\big].          \tag{5}
$$

## 2. Selection from a list

Given $b$, Bob draws an ordered list $\ell=(y_1,\ldots,y_M)$ of $M$ independent proposals from $T(\cdot|b)$. Conditional on $x$, the law of the list is
$$
 \mu_x(\ell)=\sum_b p(b|x)\prod_{i=1}^M T(y_i|b).
$$
The right side of (5) is exactly the probability that the list meets $S$.

There is a rule, depending only on $x,\ell$, that selects an index and produces a law $\widetilde Q(y|x)\ge cQ(y|x)$ for every $y$. To see this, build a finite network for each $x$. Connect the source to each list with capacity $\mu_x(\ell)$. From each list connect to each distinct label it contains with capacity two. Connect each label to the sink with capacity $cQ(y|x)$. A cut crossing any capacity-two edge costs at least $c$. Otherwise, if $S$ is the set of labels on the sink side, all lists meeting $S$ are there too. Its cost is at least
$$
 \Pr_{\mu_x}[\ell\text{ meets }S]+c Q(S^c|x)\ge c .
$$
By max-flow/min-cut all label demands can be filled. Divide the outgoing flows of each list of positive mass by its mass, and put the unused probability on its first entry. For repeated labels choose the first occurrence whenever that label is assigned by the flow. This proves the claim, with arbitrary choices on null lists. The flow argument works for real capacities.

## 3. Maintaining the purification

Run the selection coherently. Bob creates a superposition of lists with square-root amplitudes conditional on his label $b$, retaining $b$. He sends a coherent copy of the list to Alice by teleportation using free backward bits and preshared entanglement. Alice has the labels $x,b$ in her input. Controlled on $x,\ell$, she creates the selected index in superposition with the square roots of the selection probabilities.

To copy the index $j$ coherently to Bob, label the indices modulo $M$ and use a fresh maximally entangled pair with common label $k$. Alice adds $j$ to her half, measures that half and sends the result $l$ using $m$ classical bits. Bob maps $k$ to $l-k$ modulo $M$. For each fixed transcript $l$, the corrected map takes $|j\rangle$ to $M^{-1/2}|j\rangle|j\rangle$ on every basis vector. The transcript is therefore independent of the data, including superpositions entangled with other registers. This works also for $M=1$.

Bob writes the selected output into $Y$, retaining a copy of the selected label. He teleports all remaining registers to Alice using free backward communication. Corrected teleportation is an identity channel with independent transcript. After discarding those independent transcripts the joint state is pure. Alice's history registers distinguish $x,b,\ell,j$ and the copied output label. Tracing out Alice therefore gives precisely the diagonal state with probabilities $p_x\widetilde Q(y|x)$ on $RY$.

Alice holds the entire purifying system, so Uhlmann's theorem gives a local isometry with auxiliary output attaining the squared fidelity of this marginal with $\rho_{RY}$. Discarding the auxiliary output preserves at least that overlap with the pure target. By (3) and the selection bound, the achieved fidelity is at least
$$
 \left(\sum_{x,y}p_x\sqrt{q(y|x)\widetilde Q(y|x)}\right)^2
 \ge c f .
$$
All lists and auxiliary dimensions are finite for each invocation. Only the index costs forward communication, exactly $m$ bits in the worst case. Taking the supremum and using inclusion of the protocol classes gives (2). Condition (1) tensorizes. At $m=\lfloor nr\rfloor$ the normalized negative logarithms differ by at most $1/n$, proving the exponent claim.

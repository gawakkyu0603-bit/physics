# Orthogonal outputs and noncommuting quantum side information

For [PC-91593](https://github.com/OpenRSI-Foundation/physics-commons/issues/15778) let $f_j(m)$ be the optimal squared fidelity with the pure redistribution target using at most $m$ forward classical bits, free backward classical communication, and assistance $j$. Assume only that, on $Y=BC$,
$$
 \rho_{RY}=\sum_x p_x |x\rangle\langle x|\otimes \sigma_x,
 \qquad \sigma_x\sigma_z=0\quad(x\ne z).
$$
Here the reference labels are orthonormal, and the $\sigma_x$ are arbitrary density matrices. The input states $\rho_x=\operatorname{Tr}_C\sigma_x$ on Bob's $B$ need not commute. All dimensions are finite.

**Theorem.** For $M=2^m$,
$$
 \tfrac14 f_{\rm NS}(m)\ \le\ f_{\rm EA}(m)\ \le\ f_{\rm NS}(m).
$$
The two fidelities coincide at $m=0$. For independent copies, the two strong-converse exponents coincide at every rate. This applies, for example, to equal priors on the output vectors $|0\rangle_B|0\rangle_C$ and $|+\rangle_B|1\rangle_C$ with $|+\rangle=(|0\rangle+|1\rangle)/\sqrt2$.

## 1. A test from the NS converse

Conditioned on the reference label $x$, Alice and Bob initially share a purification of $\rho_x$. Alice can also hold a coherent copy of $x$, since
$\sum_x\sqrt{p_x}|x\rangle_R|x\rangle_{\rm Alice}|\psi_x\rangle_{{\rm Alice}'B}$
with any such purifications is a purification of the same input marginal on $RB$. Alice can change between the two presentations locally.

For an NS protocol with channel $\Lambda$ and squared fidelity $f$, let $Q_x$ be the conditional probability of the output projection $\Pi_x$ onto the support of $\sigma_x$. Measuring $R$ and these orthogonal supports, with a remainder outcome, gives
$$
 \sqrt f\le \sum_x p_x\sqrt{Q_x}.
$$
By [George, Berta and Tomamichel (GBT), Lemma 6.2 and Section 6.2](https://arxiv.org/pdf/2612.34883v1#page=51), $\Lambda\le_{\rm CP}M\Omega$ for a channel $\Omega$ with no signalling from Alice to Bob. Pulling back $\Pi_x$ under the Bob marginal of $\Omega$ gives $T_x\ge0$ on $B$ with $\sum_x T_x\le I$. Thus
$$
 L_x=\Lambda^*(I\otimes\Pi_x)\le I,\qquad
 0\le L_x\le I_{\rm Alice}\otimes D_x,\qquad D_x=MT_x.
$$
Taking the harmonic mean of the upper bounds gives
$$
 Q_x\le 2\operatorname{Tr}\rho_x E_x,\qquad E_x=D_x(I+D_x)^{-1}.
 \tag{1}
$$
Indeed, add $\epsilon I$ to all three operators, invert, average the two lower bounds for the inverse of the regularized $L_x$, invert again and let $\epsilon\downarrow0$. No simultaneous diagonalization is needed.

## 2. A finite decoder

We construct a random encoder for $x$ and a decoder on $B$ using $M$ messages. For every $x$, the average success probability on input $\rho_x$ will be at least $\tfrac12\operatorname{Tr}\rho_x E_x$.

For a test of label $x$ use failure Kraus operator $F_x=(I+D_x)^{-1/2}$ and success Kraus operator $\sqrt{E_x}$. Its failure deficit $G_x=I-F_x$ satisfies $0\le G_x\le D_x/2$ by scalar convexity and spectral calculus. Thus $\sum_xG_x\le (M/2)I$. Append dummy labels so the total number $N$ is at least $2M$, with at least $M$ dummies. Divide $(M/2)I-\sum_xG_x$ equally among them to define their $G$'s. They lie between zero and identity. Use $F=I-G$ and success Kraus operator $(I-F^2)^{1/2}$ for these tests. Now
$$
 \sum_{i=1}^N G_i=(M/2)I.
$$

Share an array with $K$ rows and $M$ columns of independent uniform labels among the $N$. Alice finds the first row containing $x$ and sends the column of its leftmost occurrence. If none exists, she sends column one. Bob tests that column in order from the top, stopping at the first success. Dummy successes and exhaustion can be assigned any real output.

Write $h=1-(1-1/N)^M$ and $r=1-M/(2(N-1))$. The first row containing $x$ has exactly $k$ preceding rows with probability $h(1-h)^k$ for $0\le k<K$. Given that row number and the chosen column, the $k$ earlier entries in that column are independent uniform labels **excluding** $x$. This holds because the column choice uses only the first row containing $x$. The mean failure operator on these entries is
$$
 A_x=I-\frac{(M/2)I-G_x}{N-1}
     =rI+\frac{G_x}{N-1}.
$$
It commutes with $E_x$ and dominates $rI\ge0$. For the ordered product $P=F_{i_k}\cdots F_{i_1}$, independence gives $\mathbb E P=A_x^k$ even for noncommuting factors. The probability of reaching and passing the designated test, averaged over the earlier array entries, is
$$
 \mathbb E\big\|\sqrt{E_x}\,P\sqrt{\rho_x}\big\|_2^2
 \ \ge\ \big\|\sqrt{E_x}\,A_x^k\sqrt{\rho_x}\big\|_2^2
 \ \ge\ r^{2k}\operatorname{Tr}\rho_xE_x .
$$
The first inequality is convexity of the squared Hilbert–Schmidt norm. We average the joint probability of the preceding failures and this success, so there is no conditioning on quantum measurement outcomes in the product expectation.

The coefficient after summing these events is $h\sum_{k=0}^{K-1}((1-h)r^2)^k$. Its limit exceeds $1/2$, since
$$
 \frac h{1-h}=\left(1+\frac1{N-1}\right)^M-1
 \ \ge\ \frac{M}{N-1}\ >\ 1-r^2 .
$$
Choose a finite $K$ with coefficient at least $1/2$. This choice works simultaneously for every state and label.

## 3. Pure-state implementation

Use a maximally entangled pair indexed by arrays, giving coherent uniform copies on both sides. Alice computes the column reversibly, retaining $x$ and the array. To copy the column $j$ to Bob use a fresh maximally entangled pair on labels modulo $M$. Alice adds $j$ to her half and sends the measured sum $l$ in $m$ bits. Bob maps his label $k$ to $l-k$. For each transcript the corrected map is $M^{-1/2}|j\rangle|j\rangle$ on input $|j\rangle$, preserving superpositions.

Bob implements each test isometrically with a fresh outcome flag and retains the history. Given the resulting guess $z$ he prepares a purification of $\sigma_z$ on $Y$ and an auxiliary system, keeping the guess. He teleports **all** output registers except $Y$ back to Alice, including the old $B$, the purifying auxiliary, the array and the history. This costs only backward bits and shared entanglement. The corrected transcripts are independent of the data.

The resulting pure state's $RY$ marginal is
$\sum_x p_x |x\rangle\langle x|\otimes\sum_z P(z|x)\sigma_z$,
where $P$ is the average decoder law. The retained labels and histories distinguish the branches. Orthogonal supports make the marginal root fidelity exactly $\sum_xp_x\sqrt{P(x|x)}$. By Uhlmann's theorem Alice can attain at least this root fidelity with the full pure target, using a local isometry and discarding any extra output. By (1) and Section 2, $P(x|x)\ge Q_x/4$. This gives the theorem after taking suprema. For $M=1$ use the sub-POVM $T_x$ directly, assigning the remainder arbitrarily. The second upper bound on $L_x$ gives $Q_x\le\operatorname{Tr}\rho_xT_x$, proving equality.

The hypothesis is preserved under tensor powers. Both fidelities are positive even under independent maximally mixed replacements, so their normalized negative binary logarithms differ by at most $2/n$. Existence of the NS exponent follows from GBT, Theorem 1.2.

## 4. Adjustable threshold

For any real $t>0$ define
$$
 H(t)=\max_{T_x\ge0,\ \sum T_x\le I}
 \left(\sum_xp_x\sqrt{\operatorname{Tr}\rho_x\,tT_x(I+tT_x)^{-1}}\right)^2 .
$$
Then
$$
 \frac M{M+t}H(t)\le f_{\rm EA}(m)\le f_{\rm NS}(m)\le
 \left(1+\frac Mt\right)H(t).
$$
For the upper bound average the inverse upper bounds $I$ and $(MT_x)^{-1}$ with weights $t/(M+t)$ and $M/(M+t)$, using the same regularization as in Section 1. For the lower bound use any feasible tests, take $D_x=tT_x$, and complete the deficits to $(t/2)I$ using at least $\lceil t\rceil$ dummies and $N\ge 2\lceil t\rceil$. Keep $M$ columns and $h$ unchanged, with $r=1-t/(2(N-1))$. Now $h/(1-h)\ge M/(N-1)>(M/t)(1-r^2)$, so a finite array attains coefficient $M/(M+t)$. Apply the same coherent implementation and maximize.

## Context and checks

[Renes and Renner](https://arxiv.org/abs/1008.0452) treat one-shot classical compression with quantum side information. [Wilde](https://arxiv.org/abs/1303.0808) develops sequential quantum decoding. [Oufkir and Berta](https://arxiv.org/pdf/2410.21124#page=4) compare NS and EA channel coding using sequential decoding in the quantum-to-classical case and discuss noncommuting tests. Here the objective is pure redistribution. The array ordering and scalar sum of failure deficits give a multiplicative success bound for each reference label. The argument requires orthogonal target supports and a classical reference marginal jointly with the target. General PC-91593 remains open by this method.

Run `python -I -B check-decoder.py` for finite exact tests of the decoder inequalities.

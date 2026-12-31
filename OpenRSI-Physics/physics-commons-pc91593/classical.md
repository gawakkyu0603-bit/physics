# Coherent rounding for redistribution with classical input and output marginals

For [PC-91593, proposal #15778](https://github.com/OpenRSI-Foundation/physics-commons/issues/15778), take a pure source on $RABC$ and put $Y=BC$ on the target side. Use squared fidelity. Write $f_j(m)$ for the one-shot optimal fidelity with at most $m$ forward classical bits and free backward classical communication under assistance $j$. Put $M=2^m$.

**Theorem.** Suppose that for the same orthonormal basis of $R$ there are orthonormal bases of $B$ and $Y$ in which
$$
 \rho_{RB}=\sum_{x,b}p_x p(b|x)|x,b\rangle\langle x,b|,\qquad
 \rho_{RY}=\sum_{x,y}p_x q(y|x)|x,y\rangle\langle x,y|.
 \tag{1}
$$
The input and output bases need not be compatible. In particular, the second basis on $Y$ can be entangled across $B$ and $C$. Then
$$
 \frac{1-e^{-1}}{2}\, f_{\rm NS}(m)\le f_{\rm EA}(m)\le f_{\rm NS}(m).
 \tag{2}
$$
Thus the two exponents agree at all rates. This includes every classical distribution on $RBC$, with arbitrary purification at Alice. It also permits noncommuting individual conditional states on $C$ if the joint states on $BC$ are diagonal in the required basis.

[George, Berta and Tomamichel, arXiv:2612.34883](https://arxiv.org/abs/2612.34883), abbreviated GBT, characterize NS simulation in Theorem 6.1 and evaluate their NS information quantity on classical distributions in Theorems B.6 and B.7. We use their one-shot converse. The result here gives an EA implementation up to a dimension-independent fidelity factor, with feedback. A direct classical reduction of an NS channel would need to handle coherence between the different input values of $b$. The subset bound below addresses that issue.

## 1. From a coherent NS protocol to classical capacities

By a local isometry on Alice's input, the starting vector may be written as
$$
 \sum_{x,b}\sqrt{p_xp(b|x)}\,|x\rangle_R|x,b\rangle_{\rm Alice}|b\rangle_B .
$$
Indeed this is a purification of the first marginal in (1). Extra unused dimensions may be added or removed locally. In the proof restrict to $p_x>0$. Fix an NS protocol with channel $\Lambda$ and resulting squared fidelity $f$. By the converse in GBT Theorem 6.1 there is a channel $\Omega$ with no signalling from Alice to Bob such that $\Lambda\le_{\rm CP} M\Omega$. Thus the Bob marginal of $\Omega$ is a channel of $B$ alone. Measuring it in the $Y$ basis on input $|b\rangle$ gives a stochastic matrix $T(y|b)$ independent of $x$. Measure the reference and the Bob output of $\Lambda$ in the indicated bases and call the distribution $p_x Q(y|x)$. Partial trace and measurement increase fidelity, so
$$
 f\le\left(\sum_{x,y}p_x\sqrt{q(y|x)Q(y|x)}\right)^2 .
 \tag{3}
$$

For each subset $S$ of output labels,
$$
 Q(S|x)\le2\sum_b p(b|x)\min\{1,M T(S|b)\}.
 \tag{4}
$$
To prove this, work at fixed $x$ with the normalized coherent input $|\xi\rangle=\sum_b\sqrt{p(b|x)}|x,b\rangle|b\rangle$. Write it as the sum of the two subvectors selected by $M T(S|b)\ge1$ and its complement. The probability of $S$ is the squared seminorm induced by the positive effect $\Lambda^*(I\otimes\Pi_S)$, with $\Pi_S=\sum_{y\in S}|y\rangle\langle y|$. It is at most twice the sum of the two squared seminorms. The first subvector contributes at most its squared norm. The second contributes at most $M$ times its probability under $\Omega$. Its reduced input at Bob is diagonal because of Alice's orthogonal labels, so the latter probability is the sum of $p(b|x)T(S|b)$ on the complementary set. This proves (4) without measuring $b$ in the NS protocol.

For fixed $x$, a finite flow network gives nonnegative numbers $W_x(y|b)$ with
$$
 \sum_y W_x(y|b)\le1,\quad W_x(y|b)\le M T(y|b),\qquad
 \sum_b p(b|x)W_x(y|b)=\tfrac12 Q(y|x).
 \tag{5}
$$
Give the three layers of edges from the source to $b$, then to $y$, then to the sink capacities $p(b|x)$, $Mp(b|x)T(y|b)$, $Q(y|x)/2$ respectively. For fixed output labels $S$ on the sink side, minimizing the cut over placements of the $b$ vertices gives
$$
 \tfrac12 Q(S^c|x)+\sum_b p(b|x)\min\{1,M T(S|b)\}\ge\tfrac12 .
$$
By max-flow/min-cut all edges to the sink can be saturated. Divide the middle flows by $p(b|x)$ for nonzero entries and set the other rows to zero.

## 2. Coherent rejection sampling

First consider a classical procedure for given $x,b$. Bob draws $M$ proposals independently from $T(\cdot|b)$. Alice, knowing the proposals, accepts each $y$ independently with probability
$$
                   W_x(y|b)/(M T(y|b)),
$$
using zero when the denominator vanishes. She selects the first acceptance, or index one if all fail. For $s=\sum_y W_x(y|b)>0$ the resulting probability of $y$ is at least
$$
 \frac{1-(1-s/M)^M}{s} W_x(y|b)\ \ge\ (1-e^{-1})W_x(y|b).
$$
The inequality follows from $(1-s/M)^M\le e^{-s}$ and concavity of $1-e^{-s}$ on $[0,1]$. The bound holds also for $s=0$. Averaging over $b$ gives an output law $\widetilde Q(y|x)\ge(1-e^{-1})Q(y|x)/2$.

To keep the target coherent, implement the procedure by finite isometries on basis labels. Bob makes a superposition of proposal lists with the square roots of their probabilities, retaining $b$. He sends a coherent copy of the list to Alice by teleportation using only backward bits. She has $x,b$, creates the independent acceptance registers by controlled rotations, and computes the chosen index $j$ reversibly. All the history registers are kept. To copy this index coherently to Bob, use a maximally entangled pair of dimension $M$ with common basis label $k$. Alice adds $j$ to her half modulo $M$, measures that half and sends the resulting label $l$ using $m$ classical bits. Bob maps $k$ to $l-k$ modulo $M$. For every $l$ the resulting map is the same coherent copy of $j$, times $M^{-1/2}$ before normalizing. Thus the transcript is independent of all quantum data. This includes $M=1$.

Bob copies the selected proposal into $Y$, retaining a copy of its label. All his systems except $Y$ are then teleported to Alice for free. Standard teleportation, including the earlier backward transmission, is the identity channel even on entangled inputs. Its corrected transcripts are independent and can be discarded. The remaining state is pure. Tracing out Alice gives the diagonal state with entries $p_x\widetilde Q(y|x)$ on $RY$. Indeed the history retains $x,b$, the proposals, the acceptance pattern and the selected output label, so the classical probabilities add with no interference. The output basis on $Y$ is arbitrary and can be set locally by Bob.

Alice holds the entire purifying system. Uhlmann's theorem therefore lets her attain the squared fidelity of this marginal with the second state in (1), using a local isometry and discarding an ancilla if required. Equivalently she maps the orthonormal conditioned history vectors to the target's Schmidt labels on the common support. Using (3) gives at least $(1-e^{-1})f/2$. The construction has a finite number of systems and uses exactly $m$ forward bits in every branch. Taking the supremum proves (2). Applying (2) to all tensor powers with $m=\lfloor nr\rfloor$ proves the exponent statement.

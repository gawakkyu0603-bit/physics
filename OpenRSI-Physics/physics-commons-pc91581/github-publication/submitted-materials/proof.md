# A collision bound for arbitrary locally commuting Pauli checks

**Theorem.** Suppose that at each site every stabilizer element acts either trivially or by the same Pauli up to phase. Then the inequality in [PC-91581, #15752](https://github.com/OpenRSI-Foundation/physics-commons/issues/15752) holds. The Pauli law may even vary by site, provided the errors are independent across sites and each local sum of squared probabilities is at most $1/2$.

At the threshold at every site, suppose also that none of the three nontrivial local Pauli attenuations vanishes at any site. Equality holds precisely for a code obtained by fixing some individual physical qubits and leaving the others free, up to local basis changes.

The hypothesis permits arbitrary overlapping checks and arbitrary binary dependencies among columns. It excludes, for example, the pair $XX,ZZ$ on the same two qubits. Global commutation alone does not imply local commutation.

## 1. Reduction to a signed bit experiment

Change basis separately at each site to make every check of $Z$ type. Let $H$ contain the $m-k$ independent binary rows of checks and put $C=\ker H$, of cardinality $M=2^k$. Write the physical error as $X^E Z^F$ with binary vectors $E,F$. The syndrome is $HE$, and the class is specified by $E$ together with $F$ modulo the row space $C^\perp$. Phases of the Pauli operators play no role.

It suffices to consider threshold laws. Indeed the conditional collision functional in the question is convex in the joint error probabilities, by convexity of the perspective $\|v\|_2^2/t$ with $v=0$ assigned value zero at $t=0$. It is therefore separately convex in each local law. A point of the probability simplex with squared norm strictly below $1/2$ cannot be an extreme point of the intersection with the closed ball. It has at least two positive entries, permitting small opposite perturbations. Compact convexity in finite dimension gives the reduction at every site.

Take $A$ uniform on $C$ independently of all errors, and observe $Y=A+E$ with addition modulo two. For $w\in C$ set
$$
 T_w=\mathbb E\left\|
 \mathbb E\big[{\bf e}_A(-1)^{w\cdot F}\mid Y\big]\right\|_2^2,
$$
where ${\bf e}_a$ is a distinct unit coordinate vector for every codeword. Then the quantity to bound by one is
$$
 M\sum_{s:q_s>0}\sum_\ell P(s,\ell)^2/q_s=\sum_{w\in C}T_w.       \tag{1}
$$
Indeed $\Pr(Y=y)=q_{Hy}/M$. Given $Y=y$, the law of $(E,F)$ is the original one conditioned on $HE=Hy$, with $A=y+E$. For each fixed $E$ the characters of $F\bmod C^\perp$ are indexed by $w\in C$. Unnormalized Parseval multiplies the sum of squares by $M$, proving (1). No choice of conditional laws on null syndromes is required.

At site $i$ suppress the subscript and write
$$
 x=\mathbb E(-1)^E,\quad b=\mathbb E(-1)^F,\quad c=\mathbb E(-1)^{E+F}.
$$
Translate the errors deterministically to make $x\ge0$. This relabels outcomes and cannot change (1). Threshold and nonnegativity give
$$
 x^2+b^2+c^2=1,\qquad |b-c|\le1-x,\qquad bc\ge x(1-x).
 \tag{2}
$$
The last bound follows by squaring the second. Put $p(e)=\Pr(E=e)$ and $h(e)=\mathbb E[{\bf1}_{E=e}(-1)^F]$. Thus
$$
 p(e)=\frac{1+(-1)^e x}{2},\qquad
 h(e)=\frac{b+(-1)^e c}{2}.
$$
When $x<1$ the two nonnegative weights $h(e)^2$ have total $v=(1-x^2)/2$. After normalization their bias is
$$
 \nu=\frac{2bc}{1-x^2}\in[x,1],
$$
by (2) and $2bc\le b^2+c^2$. In particular $\nu>x$ for $0<x<1$. This extra bias after squaring will control the sites where the sign is observed indirectly.

## 2. The comparison for one character

Fix $w$ and let $T$ be its support. On each site outside $T$, replace the bit output by an independent erasure experiment that reveals $A_i$ with probability $x_i^2$ and otherwise reveals nothing. This can only increase $T_w$.

Here we use the bit comparison in the [independent-error analysis of trureturing](https://the-omega-institute.github.io/trureturing-mdbook/Library/Divergence/chen2026noisyquantummemory.html). For clarity, condition on all the other observations. If $t=\Pr(A_i=1)$, $s=(1-x_i)/2+x_it$, and $u_0,u_1$ are the two conditional means of the target vector given $A_i$, the increment of its squared posterior mean in expectation is
$$
 \frac{x_i^2 t^2(1-t)^2}{s(1-s)}\|u_1-u_0\|^2
 \ \le\ x_i^2 t(1-t)\|u_1-u_0\|^2 .
$$
The formula follows by binary regression, with zero increment for deterministic input or output. The inequality uses $s(1-s)\ge t(1-t)$ and the right side is the erasure increment. The target sign does not use $F_i$ here, so the channel is conditionally independent of the target given $A_i$ and the other observations. Iteration is valid.

For a realized reveal set $J\subseteq T^c$ and fixed revealed values, $A$ is uniform on an affine fiber $B$ of size
$$
 L_J=|\{a\in C:a_J=0\}|.
$$
Only $Y_T$ remains to be observed. Write $P(y)=L_J^{-1}\sum_{a\in B}\prod_{i\in T}p_i(y_i+a_i)$ for its law. If any $x_i=1$ in $T$, both signed weights there vanish, so the target has zero posterior mean. Otherwise $P$ is strictly positive. Form $P'$ by replacing $p_i$ by $h_i^2/v_i$ in this same mixture. Directly squaring the signed conditional means gives the conditional contribution
$$
 \frac{1}{L_J^2}\sum_{y\in\mathbb F_2^T}
 \frac{\sum_{a\in B}\prod_{i\in T}h_i(y_i+a_i)^2}{P(y)}
 =\frac{\prod_{i\in T}v_i}{L_J}\sum_y\frac{P'(y)}{P(y)}.       \tag{3}
$$

The original law is a further randomization of $P'$. In fact $P=Q^2P'$, where $Q$ independently flips bits with attenuations $\sqrt{x_i/\nu_i}$, taken as zero when $\nu_i=0$. This follows from multiplication of biases and holds for any distribution of $A_T$. The matrix $Q$ is symmetric and stochastic. For strictly positive $P'$ Jensen's inequality and symmetry give
$$
 \sum_y\frac{P'(y)}{(Q^2P')(y)}
 \le \langle P',Q(1/(QP'))\rangle
 =\langle QP',1/(QP')\rangle=2^{|T|}.
$$
Reciprocals are coordinatewise. Mixing $P'$ with a positive uniform law and taking the limit proves the same assertion in the presence of zeros, since $P>0$. Thus (3) is at most $\prod_{i\in T}(1-x_i^2)/L_J$. Empty products include the case $w=0$.

## 3. Summation and equality

Draw a single set $R$ including every site independently with probability $x_i^2$. The bound just obtained, averaged over $J$, is exactly
$$
 T_w\le \mathbb E\left[\frac{{\bf1}_{w_R=0}}{L_R}\right].
$$
For each $R$ there are exactly $L_R$ surviving characters. Summing proves (1) is at most one.

For the stated equality result, all $0<x_i<1$. If the nonconstant coordinates of a uniform codeword are not jointly independent, there is an index $i$ that varies but is determined by all the other coordinates, by a minimal linear dependence among the nonzero coordinate functionals. In the comparison for $w=0$ replace that channel first. Given the other noisy bits its conditional input probability is strictly between zero and one by full support. It cannot be identically $1/2$, since the product of the other binary channels is invertible on signed measures and the other clean bits determine $A_i$. The two posterior vectors have disjoint supports. Hence the binary comparison is strict with positive probability. Otherwise $C$ is a coordinate subspace. The fixed qubits then contribute only syndrome and each free qubit contributes collision probability $1/2$ independently. This proves the characterization.

## Scope

[Chen et al.](https://arxiv.org/abs/2611.34474) pose a more general memory conjecture. The [prior analysis](https://the-omega-institute.github.io/trureturing-mdbook/Library/Divergence/chen2026noisyquantummemory.html) also treats arbitrary stabilizers for certain correlated spectra and treats arbitrary spectra for a single generator. For example, probabilities $(2/3,1/6,0,1/6)$ in order $I,X,Y,Z$ have attenuations $(2/3,2/3,1/3)$ up to order, violating the spectral condition $1/3\ge(2/3)^2$. The theorem covers this example with arbitrarily many overlapping locally commuting checks. The general stabilizer question is left open.

# Coherent redistribution with a commuting comparator and arbitrary conditional targets

## Scope

Consider the pure source and free-feedback communication model of [PC-91593](https://github.com/OpenRSI-Foundation/physics-commons/issues/15778). Write $Y=BC$ for Bob's output, $m$ for the allowed forward bits and $M=2^m$. Assume
$$
 \rho_{RB}=\sum_{x,b}p_x p(b|x)|x,b\rangle\langle x,b|,\qquad
 \rho_{RY}=\sum_x p_x |x\rangle\langle x|\otimes \sigma_x .           \tag{1}
$$
The basis of $R$ is the same in both expressions. The $\sigma_x$ may be arbitrary mixed states, with no commutation requirement. As usual $\operatorname{Tr}_C \sigma_x$ must agree with the first marginal. We compare squared fidelities with the complete pure target.

The adaptive converse of [George, Berta and Tomamichel](https://arxiv.org/pdf/2612.34883), Theorem 6.1 and Lemma 6.2, associates to each NS protocol channel $\Lambda$ a channel $\Omega$ with no signalling from Alice to Bob and $\Lambda\le_{\rm CP} M\Omega$. The **extra hypothesis** in this note is that a comparator can be chosen for which the output states $T_b$ of Bob's marginal channel on inputs $|b\rangle\langle b|$ commute. Call the supremum over protocols satisfying this restriction $f_{\rm com}(m)$. This is a restriction of NS. The notation does not require the actual outputs to commute. No common basis between $T_b$ and $\sigma_x$ is assumed.

**Theorem.** Put $L=m+1$, $s=1+\lceil\log_2 |B|\rceil$, $C=4Ls^2$, where $|B|$ is Bob's input dimension. Put $a=1-e^{-1}$ and
$$
        P=\frac{2}{a}\left[(e-1)C+\ln(2|X||Y|)\right] ,
$$
with $|X|$ the number of positive-probability labels of $R$ and $|Y|$ the output dimension. Then
$$
                       f_{\rm EA}(m)\ \ge\ \frac{f_{\rm com}(m)}{P L^2}.
                                                                  \tag{2}
$$
For tensor powers at any fixed rate this loss is polynomial in block length. In particular the desired exponent equality follows if unrestricted NS fidelity can be approximated by such protocols within a subexponential factor. This last condition is **not automatic**. A separate example shows an exponential gap between $f_{\rm com}$ and unrestricted NS even at zero rate.

The proof combines the proposal list and coherent copying of the classical-marginal construction with a decomposition of quantum amplitudes by dyadic ranges and a random phase step. The proposal-list idea is related to [Oufkir, Fawzi and Berta, Proposition 2.1](https://arxiv.org/pdf/2410.08140v1#page=6), and coherent copying is the primitive of [Harrow](https://doi.org/10.1103/PhysRevLett.92.097902).

## 1. Amplitude model

Use an Alice isometry on a purification of $\rho_{RB}$ to take the input to be
$$
       \sum_{x,b}\sqrt{p_xp(b|x)}|x\rangle_R|x,b\rangle_{\rm Alice}|b\rangle_B .
$$
The inverse on its occupied support can be extended to a local channel, so the domination hypothesis remains valid in these coordinates. At each $x$ restrict to occupied $b$. Feed the Bob-output marginal of $\Lambda$ through the input isometry $|b\rangle\mapsto|x,b\rangle_{\rm Alice}|b\rangle_B$. Its Choi matrix $J^x$ satisfies
$$
        0\le J^x\le M\bigoplus_b T_b,\qquad
                       \operatorname{Tr}_Y J^x=I .
$$
Indeed, the compressed comparator has zero off-diagonal blocks by orthogonality of Alice's labels. In the simultaneous eigenbasis $y$ write $T_b=\operatorname{diag}(T_b(y))$. Factor $J^x_{bc}=V_b V_c^*$ with $V_b$ matrices from a common finite auxiliary space to $Y$, suppressing $x$. Then $\operatorname{Tr} V_b V_c^*=\delta_{bc}$. In particular
$$
             \mathcal V:\ z\longmapsto\sum_b z_b V_b
$$
is an isometry into the Hilbert space of matrices with the Hilbert–Schmidt norm. Write $p_b=p(b|x)$ and $W_x=\sum_b\sqrt{p_b}V_b$. The conditional Bob output after reading $x$ is $W_xW_x^*$. By tracing out Alice and dephasing only $R$, squared fidelity $f$ of the given protocol satisfies
$$
                   \sqrt f\ \le\ \sum_x p_x\|\sqrt{\sigma_x}W_x\|_1 ,
                                                                  \tag{3}
$$
where $\|\cdot\|_1$ is trace norm. This uses the root fidelity formula $\operatorname{Tr}\sqrt{\sqrt{\sigma_x}W_xW_x^*\sqrt{\sigma_x}}$.

## 2. A decomposition at each $x$

For $K=1,2,4,\ldots,M$ we construct matrices $W_{x,K}$ and subprobability rows $r_{b,K}(y)$, all allowed to depend on $x$, with
$$
 \begin{aligned}
 &\sum_K W_{x,K}=W_x,\quad 0\le r_{b,K}(y)\le K T_b(y),\quad
                                     \sum_y r_{b,K}(y)\le1,\\
 &R_K(y)=\sum_b p_b r_{b,K}(y),\qquad
 W_{x,K}W_{x,K}^*\le (2M/K)\operatorname{diag} R_K,\qquad
                \|W_{x,K}(y)\|_2^2\le 2 C R_K(y).
 \end{aligned}                                                    \tag{4}
$$
Here $W_{x,K}(y)$ denotes the row at $y$ with its Euclidean norm. The distinction between the operator and diagonal bounds is essential.

An assignment chooses one $K$ for each pair $(b,y)$, subject to
$$
        \sum_{y:\,(b,y)\text{ assigned }K} T_b(y)\le 1/K.
$$
For such an assignment $u$ let
$$
   W^u_K(y)=\sum_{b:\,(b,y)\text{ assigned }K}\sqrt{p_b}\,V_b(y),
   \qquad s^u_{b,K}(y)=K T_b(y)\,1_{\{(b,y)\text{ assigned }K\}} .
$$
The rows $s^u_{b,K}$ are feasible subprobabilities. Compress the Choi domination by the map which sums the selected $b$ entries at each $y$ with coefficients $\sqrt{p_b}$. Because the comparator is diagonal in both indices,
$$
                 W^u_K(W^u_K)^*\le (M/K)
                         \operatorname{diag}\left(\sum_b p_b s^u_{b,K}\right).
                                                                  \tag{5}
$$

We prove that some probability law on assignments and some feasible subprobabilities $r'_{b,K}\le K T_b$ obey
$$
                 \mathbb E\|W^u_K(y)\|_2^2
                           \le C\sum_b p_b r'_{b,K}(y)
                       \qquad\text{for all }K,y .                 \tag{6}
$$
By finite-dimensional convex separation it suffices, for each nonnegative weight array $c_{Ky}$, to exhibit an assignment satisfying
$$
  \sum_{K,y} c_{Ky}\|W^u_K(y)\|_2^2 \le C\sum_b p_b d_b,\qquad
  d_b=\sum_K\max_{\substack{0\le r\le KT_b\\ \sum_y r(y)\le1}}
                               \sum_y c_{Ky}r(y).                \tag{7}
$$
Indeed separate the compact convex hull of the row-norm arrays from $C$ times the compact convex set of attainable averaged subprobability arrays if disjoint. In a strict separation with the row norms on the high side, negative weight coordinates can be replaced by zero since all row norms are nonnegative and the other set is closed under decreasing nonnegative entries. This would contradict (7).

Choose the **smallest** $K$ with $c_{Ky}\le2d_b$, using $M$ if there is no such $K$. For $K>1$, every assigned $y$ satisfies $c_{K/2,y}>2d_b$. This set of labels has $T_b$-mass at most $1/K$. Otherwise a row bounded by $(K/2)T_b$ on that set could have mass greater than $1/2$ and at most one, yielding a value greater than $d_b$. The capacity at $K=1$ holds automatically. Thus the assignment is feasible. For $K=M$ use (5) to get
$$
                     \sum_y c_{My}\|W^u_M(y)\|_2^2\le\sum_b p_b d_b.
$$

For each fixed $K<M$, order the columns $b$ by increasing $d_b$. The columns selected at $y$ are an interval in this order, since their condition is
$$
        c_{Ky}/2\ \le\ d_b\ <\min_{K'<K} c_{K'y}/2
$$
with the minimum of the empty set infinite. Pad the index set to a power of two with unused indices. An interval is a disjoint union of aligned dyadic blocks of at most $s$ sizes, at most two blocks per size, by retaining maximal contained blocks in the binary tree. At one size write $E_I$ for the output rows whose decomposition uses the block $I$. A row belongs to at most two such $E_I$. Write $z_b=\sqrt{p_b}$. The total weighted squared norm of this size's contribution is at most
$$
 2\sum_I\sum_{y\in E_I} c_{Ky}\|(\mathcal V(1_I z))(y)\|_2^2
       \le 4\sum_I \min_{b\in I}d_b\,\|1_I z\|_2^2
       \le 4\sum_b p_b d_b .
$$
The middle step uses that $\mathcal V$ is an isometry and $c_{Ky}\le 2d_b$ throughout each selected block. Unused blocks contribute zero. Summing amplitudes over sizes before squaring costs at most the factor $s^2$ relative to this uniform bound. Summing over $K$ gives (7) with $C=4Ls^2$.

Finally take $W_{x,K}=\mathbb E W^u_K$ and $r_{b,K}=(r'_{b,K}+\mathbb E s^u_{b,K})/2$. Convexity of $W\mapsto WW^*$ in positive semidefinite order, (5), and (6) give (4). The averages merely define fixed matrices and probabilities. No one has to communicate the assignment.

## 3. Preparing a diagonal state at cost $\log_2 K$

By (3), (4) and the triangle inequality, fix one common $K$ such that
$$
            \sum_x p_x\|\sqrt{\sigma_x}W_{x,K}\|_1\ge\sqrt f/L.
                                                                  \tag{8}
$$
This choice is made in designing the protocol, independently of the actual input. Put $J=M/K$.

Bob draws a list of $K$ independent proposals from $T_b(y)$ given his label $b$. Knowing $x,b$ and the list, Alice accepts each proposal $y$ independently with probability $r_{b,K}(y)/(K T_b(y))$, interpreted as zero for a zero denominator. She uses the first accepted index or index one if all fail. If $v=\sum_y r_{b,K}(y)>0$, the contribution from successful proposals to the law of the chosen label equals
$$
         \frac{1-(1-v/K)^K}{v}r_{b,K}(y)\ge a r_{b,K}(y).
$$
This follows from $(1-v/K)^K\le e^{-v}$ and concavity on $[0,1]$. The bound is trivial for $v=0$. Averaging over $b$ gives a distribution $r_x(y)\ge a R_K(y)$.

Use a coherent implementation. Bob retains $b$, prepares the list with square-root amplitudes, copies its basis labels and teleports one copy backward. Alice has $x,b$ in the input purification, so all controlled rotations and the index computation are local to Alice. Keep the history. To send a coherent copy of an index $j$ in a set of size $D$ use a maximally entangled pair of dimension $D$. Alice adds $j$ modulo $D$ to her half and sends its measurement result $l$ with $\log_2 D$ bits. Bob changes the common entanglement label $k$ to $l-k$ modulo $D$. For every $l$ the corrected map sends $|j\rangle$ to $D^{-1/2}|j\rangle|j\rangle$, independently of $l$. The transcript reveals no data. This applies to $D=K$ here and to $D=J$ below, including a singleton.

Bob writes the chosen basis label to an output register, retains a copy, and teleports every register other than that output to Alice. Corrected backward teleportation is an identity channel with independent transcripts. After their removal the state is pure. Alice's orthogonal histories distinguish $x,b$, the lists, the choices and the output label, so the remaining marginal is exactly
$$
                  \sum_x p_x |x\rangle\langle x|\otimes D_x,\qquad
                  D_x=\operatorname{diag} r_x .
$$
Alice can identify its purification with the standard one having labels $|x,y\rangle$ on her side. This is one fixed local isometry on the occupied support. No measurement of $x$ or $b$ is needed.

## 4. Coherent phase choice at cost $\log_2 J$

Write $Q_x=W_{x,K}W_{x,K}^*$ and $H_x=D_x^{-1/2}Q_x D_x^{-1/2}$ on the support, extended by zero. From (4),
$$
       H_x\le (2/a)J I,\qquad \operatorname{diag}(H_x)\le (2/a)C I .
$$
For the second inequality we use the diagonal part of the matrix. The first implies $Q_x$ is supported on $D_x$ before taking the inverse.

There are $J$ diagonal sign matrices $S_j$ independent of $x$ such that
$$
                     \frac1J\sum_{j=1}^J S_j Q_x S_j
                                    \le P D_x\qquad\text{for all }x.       \tag{9}
$$
Indeed draw each sign independently and uniformly. For fixed $x$ the independent matrices $Z_j=a S_j H_x S_j/(2J)$ lie between zero and identity and $\mathbb E Z_j\le C I/J$. Hence $\mathbb E e^{Z_j}\le (1+(e-1)C/J)I$ by scalar convexity and functional calculus. By the Golden–Thompson trace inequality and conditioning on the first $j-1$ draws,
$$
 \mathbb E\operatorname{Tr}\exp\Big(\sum_j Z_j\Big)
                      \le |Y| \exp((e-1)C).
$$
Thus the probability of a largest eigenvalue exceeding $(e-1)C+\ln(2|X||Y|)$ is at most $1/(2|X|)$ by Markov's inequality. The union bound and conjugation by $D_x^{1/2}$ prove (9).

Fix the signs. Set $\tau_{x,j}=S_j Q_x S_j/(JP)$ and add the positive remainder $D_x-\sum_j\tau_{x,j}$ to $\tau_{x,1}$. Alice can steer this ensemble while retaining its purification. For each occupied $|x,y\rangle$ on Alice use the map
$$
 |x,y\rangle\longmapsto
        |x\rangle\sum_{j,z}
           \frac{(\tau_{x,j}^{1/2})_{yz}}{\sqrt{r_x(y)}}
                             |j\rangle|z\rangle .
$$
The images are orthonormal because $\sum_j\tau_{x,j}=D_x$, and different $x$ remain orthogonal. Any extension off this support is immaterial. Alice sends a coherent copy of $j$ using the preceding primitive, Bob applies $S_j$ and teleports the index register back to Alice. The conditional output density operator at $x$ is $\sum_j S_j\tau_{x,j}S_j\ge Q_x/P$. No dephasing of the output $Y$ is performed at this stage.

The final state is a purification held with Alice of the desired form of marginal on $RY$. Alice may add a finite ancilla, apply Uhlmann's isometry and discard the ancilla, attaining at least the squared fidelity of that marginal with $\rho_{RY}$. By the operator monotonicity of square root after conjugation with $\sqrt{\sigma_x}$ and (8), this squared fidelity is at least
$$
       \frac1P\left(\sum_x p_x\|\sqrt{\sigma_x}W_{x,K}\|_1\right)^2
                     \ge f/(P L^2).
$$
The total forward cost is exactly $\log_2 K+\log_2 J=m$, and all registers are finite. Taking the supremum gives (2). In the $n$-copy problem $L=O(n+1)$, $s=O(n+1)$ and $\ln(|X||Y|)=O(n)$ at fixed rate, giving a polynomial loss.

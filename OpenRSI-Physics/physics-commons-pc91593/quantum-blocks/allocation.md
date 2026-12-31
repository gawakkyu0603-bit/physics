# A finite allocation bound for products of two conversion tests

For the state redistribution problem in [#15778](https://github.com/OpenRSI-Foundation/physics-commons/issues/15778), write GBT for George, Berta and Tomamichel, [Rényi quantum conditional mutual information](https://arxiv.org/pdf/2612.34883v1). The following argument uses their causal norms, including tensor multiplicativity in Proposition 3.8. The time parameter here counts forward classical bits.

On maps $T:AB\to A'Y$ write $a(T)=\|T\|_\infty$ and $b(T)=\|T\|_{B\to A}$. Thus $a\le b$. For a linear functional $F$ define
$$
 H_i(F)=\max\{|F(T)|:a(T)\le1,\ b(T)\le t_i\},\qquad t_i=2^{i/2}.
$$
All spaces are finite. Tensor products group the two Alice systems, and likewise Bob's. For every integer $m\ge0$,
$$
 \max_{0\le i\le m} H_i(F) H_{m-i}(G)
 \ \le H_m(F\otimes G)
 \ \le [1+(1+\sqrt2)m]\max_{0\le i\le m} H_i(F) H_{m-i}(G).
 \tag{A}
$$
Importantly, this works for different input and target reference marginals, including after a filter on Bob's input. It gives a polynomial bound on the cost in fidelity of allocating the available bits separately. It does not assert multiplicativity at a fixed parameter for the real interpolation norm in GBT Remark 7.4.

**Proof.** Use the two primal tensor product identities for the first inequality (GBT (107) and the operator norm identity). Write $a^*,b^*$ for the dual norms. The former is the trace norm. By finite-dimensional duality, equivalently the argument of GBT Lemma 7.3 at a single parameter,
$$
 H_i(F)=\min_{F=A_i+B_i} a^*(A_i)+t_i b^*(B_i).
$$
Indeed the dual unit ball of the norm on the right is given by the two restrictions in $H_i$. Choose minimizing decompositions. We have $H_0(F)=b^*(F)$, so choose $A_0=0$. For $1\le i\le m$ set $D_i=A_i-A_{i-1}=B_{i-1}-B_i$. Monotonicity of $H_i$ gives
$$
 a^*(D_i)\le 2H_i(F),\qquad
 b^*(D_i)\le(1+\sqrt2)H_i(F)/t_i .
$$
Take a minimizing decomposition $G=C+E$ for $H_{m-i}(G)$. The trace norm and $b^*$ are multiplicative on simple tensors, the latter by GBT (108). Consequently
$$
 H_m(D_i\otimes G)\le a^*(D_i)a^*(C)+t_m b^*(D_i)b^*(E)
 \le(1+\sqrt2) H_i(F) H_{m-i}(G).
$$
The remaining term obeys $H_m(B_m\otimes G)\le t_m b^*(B_m)b^*(G)\le H_m(F)H_0(G)$. Sum using $F=B_m+\sum_{i=1}^m D_i$. This includes the case $m=0$.

**Application to a merging test times a splitting test.** A test is $F(T)=\langle v|(I_R\otimes T)|u\rangle$, allowing subnormalized vectors. Suppose $A'$ is trivial in the first test and $B$ trivial in the second. Then for any $T$ feasible for $H_m$ of the joint test, an EA protocol with $m$ forward bits attains overlap with the product target at least
$$
 \frac{|(F\otimes G)(T)|^2}{27^2[1+(1+\sqrt2)m]^2} .
 \tag{B}
$$
Here overlap means the expectation of the target rank-one projector in the output. Indeed, choose the maximizing split in (A). Independently round the maximizing maps with GBT Propositions A.2 and A.3. These propositions concern maps and CP order, so no consistency assumption on the two reference marginals is needed. Tensoring the CP-order bounds and testing against the product vectors gives (B). Each rounded channel may use a fixed-length bit string by padding. GBT uses a single forward quantum register per factor and teleportation. Its classical description can be purified using shared randomness in coherent form, coherent copies of outcomes via entanglement and forward classical bits, and free backward teleportation of any Bob environment.

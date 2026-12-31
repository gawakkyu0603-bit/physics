# The fidelity window with quantum side information

Use the source and notation of [the one-shot theorem](decoder.md). The output states $\sigma_x$ have mutually orthogonal supports. The input states $\rho_x$ on Bob's system can be noncommuting. Let $\omega=\sum_xp_x\rho_x$. Restrict to its support and omit labels of probability zero. Write $\lambda_{i|x},u_{i|x}$ and $\mu_j,v_j$ for eigenvalues and orthonormal eigenvectors of $\rho_x$ and $\omega$. Use only outcomes of positive weight. In bits define the classical random variable
$$
 J=-\log_2(p_x\lambda_{i|x}/\mu_j)
 \quad\text{with probability}\quad
 p_x\lambda_{i|x}|\langle u_{i|x},v_j\rangle|^2 .
$$
The label $X$ in this law is $x$. The law is basis-independent within eigenspaces. This is the relative spectral distribution for the classical-quantum state and $I_X\otimes\omega$, with a minus sign. Put
$$
 h=\mathbb E J=H(X|B),\qquad
 u=\mathrm{Var}\big(\mathbb E[J|X]\big),\qquad
 v=\mathbb E\,\mathrm{Var}(J|X).
$$
The entropy identity follows by evaluating the three logarithms in the two eigenbases.

**Theorem.** If $u+v>0$, on $n$ independent copies with integer forward budgets $m_n=nh+s\sqrt n+o(\sqrt n)$, both EA and NS squared fidelities converge to
$$
 \left(\mathbb E_{Z\sim N(0,u)}
     \sqrt{\Phi((s-Z)/\sqrt v)}\right)^2 .                        \tag{Q1}
$$
Here $\Phi$ is the standard normal distribution function. If $u=0$ take $Z=0$. If $v=0$ use the indicator of $Z\le s$ in place of the inner distribution function.

The classical case was treated in [PC-91593, #16266](https://github.com/OpenRSI-Foundation/physics-commons/issues/16266). For classical data compression with quantum side information, [Tomamichel and Hayashi](https://arxiv.org/abs/1208.1478) analyze the usual error criterion and use spectral comparisons. Here the coherent target requires an average of conditional square roots. The NS converse used below is from [George, Berta and Tomamichel](https://arxiv.org/abs/2612.34883), Lemma 6.2. The related [#2868](https://github.com/OpenRSI-Foundation/physics-commons/issues/2868), [#3202](https://github.com/OpenRSI-Foundation/physics-commons/issues/3202) and [#13368](https://github.com/OpenRSI-Foundation/physics-commons/issues/13368) concern a single quantum message with no free feedback, respectively the question, a decoupled reference and a family with coherent flags. Our achievability uses free feedback essentially.

## 1. Finite comparison after pinching

For this section a label $x$ may stand for a whole block. Pinch $\rho_x$ by the spectral projections of $\omega$, giving $\widehat\rho_x$. Let $d$ count the distinct eigenvalues of $\omega$ on its support. Then $\rho_x\le d\widehat\rho_x$ by Cauchy–Schwarz on the $d$ components. Put
$$
 P_x(t)=\mathbf 1\{p_x\widehat\rho_x\ge 2^{-t}\omega\},\qquad
 W(t)=\sum_xp_x\sqrt{\mathrm{Tr}\rho_xP_x(t)}.
$$
Each comparison is in a simultaneous eigenbasis for that pair. Thus $P_x(t)$ commutes with $\omega$ and $\sum_xP_x(t)\le 2^t I$, by summing $2^{-t}P_x(t)\omega\le p_x\widehat\rho_x$. For any $\gamma>0$,
$$
 \frac{W(m-\gamma)}{\sqrt{1+2^{-\gamma}}}
 \le\sqrt{f_{\rm EA}(m)}
 \le\sqrt{f_{\rm NS}(m)}
 \le W(m+\gamma)+\sqrt{d\,2^{-\gamma}} .                         \tag{Q2}
$$

For the upper bound take $t=m+\gamma$. Apply $P_x(t)$ and its complement $Q_x$ on **Bob's input** to split the conditional purification. Use the triangle inequality on applying $\sqrt{L_x}$ from Section 1 of the one-shot theorem. The first norm is at most $\sqrt{\mathrm{Tr}\rho_xP_x(t)}$. The second norm squared is bounded by $2^m\mathrm{Tr}(T_x Q_x\rho_xQ_x)$, where $\sum T_x\le I$. But
$$
 p_x Q_x\rho_xQ_x\le d p_x Q_x\widehat\rho_x Q_x\le d\,2^{-t}\omega .
$$
Averaging and applying Jensen to the second norm proves the claim.

For the lower bound use $P_x=P_x(m-\gamma)$. Assign each label independently and uniformly to one of $M=2^m$ bins by a random function $g$. Alice sends the bin coherently. For each bin let $S$ be the sum of the projections assigned there. Bob uses effects $D_x=S^{-1/2}P_xS^{-1/2}$ for the labels in that bin, taking the inverse on the support and allowing a residual outcome. Every effect commutes with $\omega$, so its probability is unchanged by pinching the input.

Fix $x$ and a unit vector $a$ in the range of $P_x$. For the bin containing $x$,
$$
 \langle a,D_xa\rangle\ge|\langle a,S^{-1/2}a\rangle|^2
                         \ge 1/\langle a,Sa\rangle .
$$
The last inequality is scalar Jensen in the spectral resolution on the support. Averaging over the hash function and using $\mathbb E S=P_x+M^{-1}\sum_{z\ne x}P_z$ gives at least $1/(1+2^{-\gamma})$. Since $\widehat\rho_x$ and $P_x$ commute, sum over their joint eigenvectors, dropping the nonnegative contributions outside the range. The conditional success probability averaged over $g$ is at least $\mathrm{Tr}\rho_xP_x/(1+2^{-\gamma})$. Implement the random function with a shared coherent register and the decoding measurement with an isometry. Send every auxiliary register back, as in Section 3 of the one-shot theorem. The averaging of success probabilities is **before** taking each square root. This yields the lower bound of (Q2).

## 2. Comparing the spectra uniformly in the label

Write $\lambda_i$ for the original conditional eigenvalues at a fixed label, including at block length $n$. Choose the eigenbasis $v_j$ of the average state to diagonalize $\widehat\rho_x$ as well, with corresponding eigenvalues $\widehat\lambda_j$. Under the conditional spectral law, $j$ has probability $\widehat\lambda_j$. Set $L=\log_2(\lambda_i/\widehat\lambda_j)$. Then
$$
 \mathbb E[L|x]=D(\rho_x\Vert\widehat\rho_x)\le\log_2 d,
 \qquad \mathbb E[2^{-L}|x]\le1 .
$$
The first identity uses the pinching under the trace. The bound follows from operator monotonicity of the logarithm and the pinching inequality, by regularization on the support. For the second inequality, cancel the positive $\lambda_i$ in the sum and use completeness, with zero-weight terms omitted. Consequently $\mathbb E[|L||x]\le\log_2 d+2/\ln 2$ by integrating the negative tail.

For products the number $d_n$ is at most $(n+1)^{\dim B}$. The original conditional log ratio, even using the adapted eigenbasis inside each degenerate block, has the law of a sum of independent single-use variables given the label sequence. Indeed summing squared overlaps over each pair of eigenspaces gives the trace of the product of the corresponding projections. This equals the same sum in tensor product bases. The pinched log ratio equals the original $J_n$ plus $L$. Thus with $\gamma=n^{1/4}$ each conditional probability in $W(t)$ lies between the probabilities for $J_n\le t\pm\gamma$, up to an additive error at most $(\log_2 d_n+2/\ln 2)/\gamma$. After square roots this still gives a uniform vanishing error. The remainder in (Q2) vanishes as well.

## 3. Two sources of fluctuations

At all these thresholds the normalized displacement tends to $s$. Conditional on the labels, the mean of $J_n$ is the sum of the single-label means and its variance divided by $n$ tends in probability to $v$. When $v>0$, on the event that this ratio exceeds $v/2$, the Berry–Esseen estimate for independent summands gives a uniform conditional error of order $n^{-1/2}$ since supported single-use values are bounded. Taking square roots and discarding the exceptional event costs $o(1)$. The conditional mean centered at $nh$ and divided by $\sqrt n$ converges in distribution to $Z$. Bounded continuous convergence gives the root of (Q1). If $v=0$, conditional probabilities are indicators and the ordinary central limit theorem for the means applies since $u>0$. This proves (Q1). No constant-window conclusion for $u=v=0$ is needed here.

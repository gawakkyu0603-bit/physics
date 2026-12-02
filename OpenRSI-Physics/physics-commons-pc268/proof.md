# The minimum relative entropy of entanglement at fixed two-qubit negativity

**Yohtaro Soga** · Independent researcher  
Contribution to [Physics Commons PC-268](https://openrsi.foundation/openrsi-physics/#commons/p/PC-268)

## Result and relation to earlier work

Two entangled states can have the same negativity and different relative entropies of entanglement. Given only the negativity, what is the least relative entropy consistent with it? We prove the lower inequality conjectured by Miranowicz, Ishizaka, Horst and Grudka in Eq. (35), and characterize every state attaining it. For an individual state, the Schmidt coefficients of one eigenvector of its partial transpose give a stronger explicit lower bound. The computation requires a four-dimensional eigendecomposition and a two-dimensional singular-value decomposition.

The Bell-diagonal candidate and its attainable value were known. Miranowicz and Grudka gave the curve in Eq. (14) and Fig. 1(b) in 2004. The 2008 comparison paper gave analytical stationarity conditions and numerical evidence for a two-sided conjecture. Both papers normalize the negativity of a Bell pair to one, so their $N$ equals $2\nu$ below. Our theorem settles the lower inequality. The proposed upper inequality and the general state-by-state formula sought by PC-268 remain open in this work. [2004 paper](https://arxiv.org/pdf/quant-ph/0409153) · [2008 paper, Eqs. (16) and (35)](https://arxiv.org/pdf/quant-ph/0409009) · [Vienna Open Quantum Problems, Problem 8](https://oqp.iqoqi.oeaw.ac.at/qubit-formula-for-relative-entropy-of-entanglement/)

### Theorem

Let $\rho$ be any two-qubit density operator, $\Gamma$ partial transposition on the second qubit, and $\nu=(\|\rho^\Gamma\|_1-1)/2$. Let $E_R(\rho)=\min_{\sigma\in{\rm Sep}}D_2(\rho\|\sigma)$ be the single-copy relative entropy of entanglement in bits, with $D_2=+\infty$ unless $\operatorname{supp}\rho\subseteq\operatorname{supp}\sigma$. With $h_2$ the binary entropy in bits,

$$
\min_{\rho:\,\nu(\rho)=\nu} E_R(\rho)=1-h_2(1/2+\nu), \qquad 0\leq \nu\leq 1/2 .
$$

At positive negativity the minimizers are exactly the states with both single-qubit marginals equal to $I_2/2$, equivalently the states locally unitarily equivalent to Bell-diagonal states. At $\nu=0$ every separable state attains zero.

For $0<\nu<1/2$, take a unit negative eigenvector $v$ of $\rho^\Gamma$. Denote its squared Schmidt coefficients by $p,q$ with $p+q=1$, and put $k=\sqrt{pq}$. Choose any $t>0$, and define

$$
A=e^{-tp},\quad B=e^{-tq},\quad R=e^{tk},\quad C_0=\cosh(tk),\qquad
M(t)=\max\left\{C_0,\frac{R^2-AB}{2R-A-B}\right\}.
$$

Then $E_R(\rho)\geq [t\nu-\ln M(t)]/\ln 2$. Choosing $t=\ln[(1+2\nu)/(1-2\nu)]$ gives a strictly stronger bound than the universal curve whenever $p\ne q$.

## 1. From a negative eigenvector to a scalar inequality

A two-dimensional subspace of two qubits contains a product vector. In a matrix representation of two independent spanning vectors, the determinant of their linear combination is a homogeneous quadratic on the complex projective line and has a zero (including the identically zero case). The expectation of $\rho^\Gamma$ on a product vector is nonnegative. Hence $\rho^\Gamma$ has at most one negative eigenvalue, which, when it exists, equals $-\nu$.

Set $W=(|v\rangle\langle v|)^\Gamma$. Its expectation in $\rho$ is $-\nu$. In local Schmidt bases, accounting for conjugation on the transposed factor, $W$ has diagonal $(p,0,0,q)$ and off-diagonal entries $k$ between $|01\rangle$ and $|10\rangle$. Its spectrum is $p,q,k,-k$, so $0<\nu\leq k\leq 1/2$. In particular $p,q>0$.

For any separable $\sigma$, measure the spectral projections of $W$ on $\rho$ and $\sigma$ and call the resulting distributions $P$ and $Q$. Monotonicity of relative entropy bounds $(\ln 2)D_2(\rho\|\sigma)$ below by the classical relative entropy in nats. Comparing $P$ with the normalized tilted law $Q(w)e^{-tw}/\sum_w Q(w)e^{-tw}$ gives

$$
(\ln 2)D_2(\rho\|\sigma)\ \geq\ t\nu-\ln\operatorname{Tr}(\sigma e^{-t W}).
$$

Maximizing this trace over separable states reduces by linearity to pure product states. Quantitative bounds obtained from entanglement witnesses have a general literature. The next two steps evaluate this specific maximum and compare it uniformly across the Schmidt weights. [Eisert, Brandão and Audenaert](https://arxiv.org/pdf/quant-ph/0607167)

## 2. Exact maximum on products

Write $S=\sinh(tk)$. The matrix $e^{-tW}$ has diagonal $(A,C_0,C_0,B)$ and middle off-diagonal entries $-S$. A number $c$ that bounds all its product expectations must satisfy $c\geq C_0$ by testing $|01\rangle$. For $c\geq C_0$ the remaining condition is exactly

$$
S\leq c-C_0+\sqrt{(c-A)(c-B)}. \tag{1}
$$

Indeed for product factors $a,b$, write $X=|a_0b_0|$, $Y=|a_1b_1|$, $U=|a_0b_1|$, $V=|a_1b_0|$. Then $UV=XY$. The least expectation over phases of $cI-e^{-tW}$ is

$$
(c-A)X^2+(c-B)Y^2+(c-C_0)(U^2+V^2)-2SXY .
$$

Two arithmetic-geometric mean inequalities prove sufficiency of (1). They can be saturated together by choosing the same population ratio on both qubits, giving $U=V$ and choosing $X/Y=\sqrt{(c-B)/(c-A)}$. Relative phases realize the negative sign. This proves necessity.

Since $S+C_0=R$, the inequality reads $R-c\leq\sqrt{(c-A)(c-B)}$. For $c<R$, squaring gives $(2R-A-B)c\geq R^2-AB$. Its coefficient is positive, and the threshold is less than $R$ by $(R-A)(R-B)>0$. The least admissible $c$ is precisely $M(t)$, proving the stated input-dependent bound.

## 3. Uniform comparison and sharpness

Let $s=t/2$, $h=2k$, $z=|p-q|$ and $C=\cosh s$. Then $h^2+z^2=1$ and $C\geq C_0$. Expanding gives

$$
(C-A)(C-B)-(R-C)^2
=2e^{sh}\,[\cosh s-\cosh(sh)]-(1+e^{-2s})[\cosh(sz)-1].
$$

For each integer $m\geq1$, $1-h^{2m}\geq z^{2m}$ since $(h^2+z^2)^m\geq h^{2m}+z^{2m}$. Comparing the power series gives $\cosh s-\cosh(sh)\geq\cosh(sz)-1$. Also $2e^{sh}>1+e^{-2s}$. Thus $c=C$ satisfies (1). If $z>0$, both the squared inequality and $C>C_0$ are strict, giving $M(t)<C$. If $z=0$, $M(t)=C=C_0$.

It follows that $(\ln 2)E_R\geq\sup_{t\geq0}[t\nu-\ln\cosh(t/2)]$. Differentiation gives $\tanh(t/2)=2\nu$ and the value $(\ln 2)[1-h_2(1/2+\nu)]$. The endpoint values follow by limits. Sharpness at every $\nu$ already follows from mixing $|\Phi^+\rangle$ and $|\Phi^-\rangle$ with weights $F=1/2+\nu$ and $1-F$. The separable trial state $(|00\rangle\langle00|+|11\rangle\langle11|)/2$ gives $D_2=1-h_2(F)$.

## 4. Which states attain the minimum?

Assume first $0<\nu<1/2$ and equality. Strictness in Section 3 forces $p=q$. Local unitaries now give $W=I/2-P_s$ for the singlet projector $P_s=|s\rangle\langle s|$, and $F=\operatorname{Tr}P_s\rho=1/2+\nu$. A minimizing separable $\sigma$ exists by compactness and lower semicontinuity. Its divergence is finite because $I/4$ is an admissible trial state. Write $G=\operatorname{Tr}P_s\sigma\leq1/2$ by the product overlap bound. The binary measurement $\{P_s,I-P_s\}$ bounds $D_2(\rho\|\sigma)$ below by $d_2(F\|G)$, which strictly decreases for $0<G\leq1/2<F$. Thus equality forces $G=1/2$ and equality under this measurement.

The equality condition for quantum relative entropy gives exact recovery by the Petz map. Here its two reference outcome probabilities are both $1/2$. With $\alpha=2F$ and $\beta=2(1-F)$ the recovered state is

$$
\rho=\beta\sigma+(\alpha-\beta)\sqrt{\sigma}P_s\sqrt{\sigma}.
$$

The formula applies to singular $\sigma$ because the divergence is finite and inverses on the classical output use its support. Taking the singlet expectation gives $\langle s|\sqrt{\sigma}|s\rangle^2=1/2=\langle s|\sigma|s\rangle$. Vanishing variance implies $\sigma |s\rangle=|s\rangle/2$, hence $\rho=2(1-F)\sigma+(2F-1)P_s$. [Petz](https://arxiv.org/pdf/quant-ph/0209053) · [Junge et al., Eq. (5) and support convention](https://arxiv.org/pdf/1509.07127)

Since the swap equals $I-2P_s$, $\sigma$ is invariant under swapping the qubits and its marginals are identical. Every term $|a,b\rangle$ of a pure-product decomposition must attain singlet overlap $1/2$. This overlap is $(1-|\langle a|b\rangle|^2)/2$, so its two local pure projectors sum to $I_2$. Thus $\sigma_A+\sigma_B=I_2$, and both marginals of $\sigma$, hence of $\rho$, equal $I_2/2$. At $\nu=1/2$, the inequalities $\nu\leq k\leq1/2$ give $p=q$, and $F=1$ gives $\rho=P_s$ in local bases.

Conversely, the real $3\times3$ Pauli correlation matrix of a state with both marginals maximally mixed admits a signed singular-value decomposition by proper rotations. Implementing these by local qubit unitaries makes the state Bell diagonal. If its Bell probabilities are $\lambda_i$, the partial-transpose eigenvalues form the multiset $\{1/2-\lambda_i\}$ as transposing each Bell projector gives $I/2$ minus a permuted Bell projector. For $1/2<F=\max_i\lambda_i<1$, a Bell-diagonal trial $\sigma$ assigns probability $1/2$ to the dominant state and $\lambda_i/[2(1-F)]$ to each other state. Its largest weight is $1/2$ so it is PPT and separable. Evaluation gives $D_2=1-h_2(F)$ including if some weights vanish. Section 3 covers a pure Bell state. At zero negativity PPT is equivalent to separability for two qubits. [Horodecki, Horodecki and Horodecki](https://arxiv.org/abs/quant-ph/9605038)

## A numerical example

For $\rho=(2/3)|\Psi^+\rangle\langle\Psi^+|+(1/3)|00\rangle\langle00|$, the negativity is $0.2060113296$. The universal bound is $0.1261819116$ bits and the eigenvector-dependent bound gives $0.1513230750$ bits. The known exact value for this family is $0.2516291674$ bits. The gap shows how much entanglement information the two bounds can still miss on one input. [Miranowicz and Grudka, Eq. (11)](https://arxiv.org/pdf/quant-ph/0409153)

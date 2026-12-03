# Which two-qubit states attain the one-copy measured bound?

Let $D_M$ be the supremum over single-copy POVMs of classical relative entropy. Set $R_M(\rho)=\inf_{\tau\in\mathcal R}D_M(\rho\|\tau)$ for the Rains set $\mathcal R=\{\tau\geq0:\|\tau^\Gamma\|_1\leq1\}$. Use base two for all entropies and natural logs in variational calculations. Let $\nu=(\|\rho^\Gamma\|_1-1)/2$, $F=1/2+\nu$ and $g(\nu)=1-h_2(F)$.

**Theorem.** For any two-qubit state with $0<\nu<1/2$,
$$
R_M(\rho)=g(\nu)\quad\Longleftrightarrow\quad
\text{the negative eigenvector of }\rho^\Gamma\text{ is maximally entangled}.
$$
The same equivalence holds for $\inf_{\tau\in\mathrm{PPT}}D_M$ and $\inf_{\tau\in\mathrm{SEP}}D_M$. Equivalently, normalized negativity $2\nu$ equals the concurrence. The latter equivalence is the two-qubit theorem of Verstraete, Audenaert, Dehaene and De Moor. This statement evaluates a measured, one-copy quantity. The regularized Rains equality has the additional requirement that the local Bloch vectors vanish. Combined with the two-copy strictness theorem, every state meeting the first condition but failing the second attains the optimal one-copy measured bound and has a strictly stronger achievable two-copy measured bound. [Concurrence–negativity classification](https://doi.org/10.1088/0305-4470/34/47/329)

**Necessity.** The accepted one-pair projective witness supplies a strict gap over $g(\nu)$ when the Schmidt coefficients of the negative eigenvector differ. This witness also holds for the Rains set by domination by a separable reference at equal trace budget, or, for the universal strict conclusion, by the partial-transpose operator-norm estimate. Thus equality is possible only for a maximally entangled negative eigenvector. [Single-copy strict witness](https://github.com/gawakkyu0603-bit/physics/blob/main/OpenRSI-Physics/physics-commons-pc268/proof.md) · [Qubit domination from the teleportation SDP](https://arxiv.org/pdf/quant-ph/0303007#page=3)

**Sufficiency and an optimizer.** Choose local bases so the negative eigenvector is $v=(|00\rangle+|11\rangle)/\sqrt2$. Let $S$ be the swap, $P=(I-S)/2$ the singlet projector, and $Q=I-P$. We have $F=\mathrm{Tr}\rho P$. Put
$$
r=\frac F{1-F},\qquad Z=\frac{1+r}{2},\qquad X=\frac{Q+rP}{Z},\qquad
\chi=\frac{\ln r}{r-1}.
$$
Take the Fréchet derivative of the matrix natural logarithm at $X$, applied to $\rho$,
$$
\tau=D\log_X[\rho]
=Z\left(Q\rho Q+\frac F r P+\chi(P\rho Q+Q\rho P)\right).
$$
The derivative is a positive, self-adjoint map on Hermitian matrices by its resolvent integral $\int_0^\infty (X+sI)^{-1}\rho(X+sI)^{-1}\,ds$. Hence $\tau\geq0$. Its trace is $Z[1-F+F/r]=1$.

For any $Y$, direct contraction of indices gives $Y^\Gamma v=\mathrm{vec}(\mathrm{Tr}_B(YS))/\sqrt2$, where the coefficients of $\mathrm{vec}(H)$ in the computational basis are $H_{ij}$. With $Y=\rho$, this gives $\mathrm{Tr}_B(\rho S)=-\nu I$. In $\rho S=Q\rho Q-FP+P\rho Q-Q\rho P$ the last two terms are anti-Hermitian. Taking Hermitian and anti-Hermitian parts and using $\mathrm{Tr}_B P=I/2$ yields
$$
\mathrm{Tr}_B(Q\rho Q)=\frac{1-F}{2}I,\qquad
\mathrm{Tr}_B(P\rho Q-Q\rho P)=0.
$$
It follows that $\mathrm{Tr}_B(\tau S)=0$, since $F/r=1-F$. Thus $\tau^\Gamma v=0$.

If $\tau^\Gamma$ had a negative eigenvector $w$, the two-dimensional complex span of $w$ and $v$ would contain a product vector. Indeed the determinant of the associated $2\times2$ coefficient matrix is a homogeneous quadratic in two coordinates and has a root in the complex projective line. Every product vector in this span has a nonzero component on $w$ because $v$ is maximally entangled, and so would have negative $\tau^\Gamma$ expectation. Positivity of $\tau$ excludes that possibility. Hence $\tau$ is PPT and separable. This argument permits singular $\rho$ and $\tau$.

For a fixed $\tau$, the variational formula in nats is
$$
D_M^{\rm nat}(\rho\|\tau)=\sup_{Y>0}
\{\mathrm{Tr}\rho\ln Y+1-\mathrm{Tr}\tau Y\}.
$$
The objective is concave, and its derivative at the positive definite $X$ is zero in every Hermitian direction by the construction of $\tau$. Thus $X$ is a global maximizer. The identity $D\log_X[X]=I$ and self-adjointness give $\mathrm{Tr}\tau X=1$. The optimum equals
$$
F\ln(2F)+(1-F)\ln(2(1-F))=(\ln2)\,g(\nu).
$$
The separable feasible $\tau$ gives the upper bound even for SEP; the uniform lower bound already holds for the larger Rains set. This proves the equivalence and provides a closed-form measured optimizer on the whole class. [Berta–Fawzi–Tomamichel, Eq. 4 and Theorem 2](https://arxiv.org/pdf/1512.02615#page=3)

**Full-rank example.** In the computational basis take $\rho$ with diagonal $(1/8,13/32,11/32,1/8)$ and sole off-diagonal pair $\rho_{01,10}=\rho_{10,01}=-1/4$. Its negative eigenvalue is $-1/8$, its local Bloch vectors are opposite and nonzero, and it is positive definite. Here $r=5/3$, and in the ordered basis $(s,t_0,00,11)$ of singlet, symmetric zero triplet and the two corner states,
$$
\tau=\begin{pmatrix}
1/2 & \ln(5/3)/16 & 0 & 0\\
\ln(5/3)/16 & 1/6 & 0 & 0\\
0&0&1/6&0\\0&0&0&1/6
\end{pmatrix}.
$$
Consequently the globally optimized one-copy measured Rains bound is exactly $1-h_2(5/8)$. The two-copy test can strictly improve the per-copy certificate on this same state; changing only the one-copy choice of measurement or optimizing the one-copy test operator cannot produce that improvement.

At $\nu=0$ the input is separable, and at $\nu=1/2$ the input is locally equivalent to a Bell state. Both endpoint values coincide with the corresponding binary curve.

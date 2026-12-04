# A two-copy equality test for regularized Rains entanglement of correlated pairs

Yohtaro Soga · Independent researcher

The [preceding PC-268 supplement](https://github.com/OpenRSI-Foundation/physics-commons/issues/4#issuecomment-7383574966) proved a sharp finite marginal-negativity bound and classified regularized equality for a single pair. For an arbitrary correlated block of pairs it proved a necessary condition on the reductions. Here equality for that whole block is determined by a two-copy test. The example at the end shows why testing only one copy of the block can miss a strict gap.

Let $\Omega$ be an arbitrary state of $m$ disjoint qubit pairs. Entanglement is across the two laboratories $A_1\cdots A_m:B_1\cdots B_m$. Write $\Gamma$ for partial transposition on Bob's laboratory and $\nu_i=(\|\Omega_i^\Gamma\|_1-1)/2$ for the negativity of marginal $\Omega_i$. Assume $0<\nu_i<1/2$ on every pair. Define $f_{\rm nat}(\nu)=\log 2+F\log F+(1-F)\log(1-F)$, $F=1/2+\nu$, and $b=\sum_i f_{\rm nat}(\nu_i)$. Rains relative entropy minimizes the ordinary trace relative entropy over $\tau\ge0$ with $\|\tau^\Gamma\|_1\le1$. PPT relative entropy restricts the comparison to normalized positive states with positive partial transpose. Regularization takes the limit of the value on $k$ independent blocks divided by $k$. All measures below are in nats.

**Theorem.** The following are equivalent.

1. Regularized Rains relative entropy equals $b$.
2. Regularized PPT relative entropy equals $b$.
3. Finite Rains relative entropy equals $b$.
4. Finite PPT relative entropy equals $b$.
5. The globally measured two-copy Rains relative entropy, divided by two, equals $b$.
6. All marginal negative partial-transpose eigenvectors are maximally entangled, and in the corresponding canonical frames the following finite equality representation holds. There is a PPT density $\tau$ with $\tau^\Gamma$ supported on $E=\bigotimes_i v_i^\perp$ and with $[\tau,P_i]=0$ at each site such that $\Omega=\tau T/Z$. Here $P_i$ is the singlet, $v_i=\Phi^+$, $T=\bigotimes_i(I+(r_i-1)P_i)$, $r_i=F_i/(1-F_i)>1$, and $Z=\prod_i(1+r_i)/2$.

Here the two-copy measured Rains value is the infimum, over positive two-copy Rains references, of the supremum of classical relative entropy over all POVMs on the two complete joint blocks. The measurement may act jointly on the two laboratories. The theorem gives a strict improvement in a two-copy test whenever the finite Rains value is strictly above $b$. It need not supply a numerical size for this improvement. For regularized separable relative entropy, condition 6 is necessary. A separable $\tau$ is sufficient. These arguments do not decide necessity of finite separability of $\tau$ for equality of the regularized separable measure.

## Repeated witnesses and norm stationarity

If a marginal negative eigenvector has unequal Schmidt coefficients, the strict single-site bound in the [preceding marginal proof](https://github.com/gawakkyu0603-bit/physics/blob/32f5ca5f4a5c26c9dc13baac4b2d6fcfa0d919f5/OpenRSI-Physics/physics-commons-pc268/regularized-negativity/proof.md), applied on all repeated copies, gives strictness also for the measured two-copy quantity. We can henceforth work in the indicated canonical frames.

For $k=1,2$ and any positive definite $Y$, put
$$
J_k(Y)=\operatorname{Tr}(\Omega^{\otimes k}\log Y)-\log\|Y^\Gamma\|_\infty.
$$
Measuring the spectral projections of $Y$ lower bounds the fixed-reference measured relative entropy by $J_k(Y)$, uniformly over the $k$-copy Rains set. Repeating $Y$ on arbitrarily many disjoint $k$-copy blocks lower bounds regularized Rains relative entropy by $J_k(Y)/k$. At $H=T^{\otimes k}$, $J_k(H)=kb$. Also $J_2(Y\otimes Y)=2J_1(Y)$. Thus either statement 1 or statement 5 forces $H$ to be a global maximizer of $J_k$ for both $k=1,2$. This argument needs neither a minimax exchange nor attainment of a measured relative-entropy infimum.

Write $A_k=D\log_H[\Omega^{\otimes k}]$, a positive semidefinite Hermitian matrix. The largest absolute eigenvalue of $H^\Gamma$ is positive, equals $Z^k$, and has exact eigenspace $E^{\otimes k}$; the rest of its spectrum is strictly smaller in modulus. Let $\Pi$ project onto that eigenspace. For every Hermitian perturbation $K$, stationarity gives
$$
\operatorname{Tr} A_k^\Gamma K
 \ \le\ Z^{-k}\lambda_{\max}((\Pi K\Pi)|_{\operatorname{ran}\Pi}).
\tag{1}
$$
Indeed perturb $H$ by $\epsilon K^\Gamma$ for small positive $\epsilon$, apply the one-sided derivative of the largest eigenvalue, and use trace self-adjointness of the log derivative and partial transpose. Formula (1) also follows directly from first-order Rayleigh–Ritz optimization over the top eigenspace.

Using both signs on perturbations with $\Pi K\Pi=0$ proves $A_k^\Gamma=\Pi A_k^\Gamma\Pi$. Testing $-K$ on positive $K$ supported there proves $A_k^\Gamma\ge0$. Testing $K=\pm I$ gives $\operatorname{Tr}A_k^\Gamma=Z^{-k}$. In particular $Z A_1$ is already a normalized PPT state. At two copies the support says $A_2\in\mathcal U\otimes\mathcal U$, where
$$
\mathcal U=\bigotimes_i\mathcal U_i,\quad
\mathcal U_i=\{B:B^\Gamma=(I-v_iv_i^\dagger)B^\Gamma(I-v_iv_i^\dagger)\}.
$$
This equality of complex matrix spaces follows by expanding the full matrix algebra on $E^{\otimes2}$ in elementary tensors and undoing local partial transposition.

## The two-copy derivative as a positive average of tensor squares

The integral representation of the logarithmic derivative below is known. Equation (46) of Beigi, Rubboli and Tomamichel gives it after a change of integration variable, using the scalar identity of Sutter, Berta and Tomamichel. Xu and Fang previously extracted a modular-orbit condition from a positive two-copy tensor-square identity for a channel Bregman remainder. Here the integral is applied to the face of a transposed product witness in a state comparison. [Sutter–Berta–Tomamichel](https://arxiv.org/abs/1604.03023) · [Beigi–Rubboli–Tomamichel](https://arxiv.org/pdf/2507.05696) · [Xu–Fang, Lemma 4.5](https://arxiv.org/pdf/2611.02425)


Define $B=T^{-1/2}\Omega T^{-1/2}$, $B_t=T^{it}B T^{-it}$, and
$$
w(t)=\frac{\pi}{2}\operatorname{sech}^2(\pi t), \qquad
\int_{\mathbb R}w(t)e^{itx}dt=\frac{x/2}{\sinh(x/2)} .
\tag{2}
$$
For completeness, $y=e^{2\pi t}$ transforms the integral to
$\int_0^\infty y^{ix/(2\pi)}(1+y)^{-2}dy
=\Gamma(1+ix/(2\pi))\Gamma(1-ix/(2\pi))$.
The reflection formula gives (2), with its continuous value 1 at zero.
In an eigenbasis of $T$ with eigenvalues $\lambda,\mu$, the logarithm has divided difference
$$
\frac{\log\lambda-\log\mu}{\lambda-\mu}
=\frac{1}{\sqrt{\lambda\mu}}\,
\frac{(\log\lambda-\log\mu)/2}{\sinh((\log\lambda-\log\mu)/2)} .
$$
This formula and (2) give the exact tensor-square identity
$$
A_2=\int_{\mathbb R} w(t)\,B_t\otimes B_t\,dt .
\tag{3}
$$
For any Hermitian $L$ perpendicular under the real trace inner product to the Hermitian part of $\mathcal U$, the relation $A_2\in\mathcal U\otimes\mathcal U$ implies
$$
0=\operatorname{Tr}((L\otimes L)A_2)
 =\int_{\mathbb R}w(t)\big(\operatorname{Tr} LB_t\big)^2dt .
\tag{4}
$$
The integrand is real and nonnegative, $w(t)>0$, and $B_t$ is continuous. Thus $\operatorname{Tr}LB_t=0$ at every $t$. Since $\mathcal U$ is closed under taking adjoints, the Hermitian sum/difference decomposition implies $B_t\in\mathcal U$ for every real $t$.

## Rigidity of the modular orbit on the partial-transpose face

Write $S_i=I-2P_i$ for the swap and $Q_i=I-P_i$. Each $\mathcal U_i$ is invariant under conjugation by $S_i$, since
$(S_iXS_i)^\Gamma=S_i(X^\Gamma)^tS_i$ and $v_i=\Phi^+$ is real and symmetric. Split this space into even and odd swap parts. The even part commutes with $P_i$. On the odd part, each of $X\mapsto P_iXQ_i$ and $X\mapsto Q_iXP_i$ is injective.

For the first map a kernel element must have form $|u\rangle\langle s|$ with $s$ the singlet and $u$ a triplet. Since $X^\Gamma v_i=0$, the identity $X^\Gamma v_i=\mathrm{vec}(\operatorname{Tr}_{B_i}(XS_i))/\sqrt2$ implies $M_u M_s^\dagger=0$ for the two coefficient matrices. $M_s$ is invertible, hence $u=0$. The second assertion follows by taking adjoints.

Project $B_t$ onto a fixed set $J$ of odd sites using the commuting local parity superoperators. The projection commutes with conjugation by $T^{it}$, so the result is $T^{it}C_JT^{-it}$ with $C_J$ the corresponding projection of $B$. Each projected orbit lies in its finite-dimensional tensor parity sector $\mathcal U_J$. Suppose $J\ne\varnothing$ and set $\delta=\sum_{i\in J}\log r_i>0$. On this sector the map which sandwiches every odd site between $P_i$ on the left and $Q_i$ on the right is injective by the tensor product of the one-site injections. Call it $\mathcal P_+$. Exchanging all left and right projectors gives a second injection $\mathcal P_-$. At the remaining sites even matrices already commute with the local factors of $T$.

Consequently
$$
\mathcal P_\pm(T^{it}C_JT^{-it})=e^{\pm it\delta}\mathcal P_\pm(C_J).
$$
By injectivity of $\mathcal P_+$ on the sector, $T^{it}C_JT^{-it}=e^{it\delta}C_J$. The second injection equally gives $T^{it}C_JT^{-it}=e^{-it\delta}C_J$. Since $\delta>0$, $C_J=0$. This excludes every nonempty parity sector independently of degeneracies between subset products. Hence $B$ commutes with every $P_i$; so does $\Omega=T^{1/2}BT^{1/2}$.

## Finite recovery and the converse

Commutation now gives $A_1=T^{-1}\Omega$. Its normalized version $\tau=ZT^{-1}\Omega$ is PPT with support of its partial transpose on $E$ by (1). It commutes with every $P_i$ and yields $\Omega=\tau T/Z$. As an ordinary trace relative entropy on the possibly proper common support,
$$
D(\Omega\|\tau)=\operatorname{Tr}\Omega\log T-\log Z=b .
$$
This proves both implications $1\Rightarrow6$ and $5\Rightarrow6$. Under condition 6, the normalized PPT reference $\tau^{\otimes n}$ gives divergence $nb$ for all powers, and measured relative entropy is at most the same Umegaki divergence. The marginal witness gives the opposite inequalities for both measured and Umegaki quantities, including $k=2$. The remaining implications follow from inclusion of the reference sets, subadditivity on tensor powers, and the uniform lower bound.

If condition 6 fails on the maximally entangled negative-vector branch, the contrapositive of the stationarity argument gives some positive definite two-copy $Y$ with $J_2(Y)>2b$. Its spectral measurement is therefore a strictly better common test against every two-copy Rains reference. This conclusion also holds on the nonmaximal negative-vector branch by tensoring the strict one-site witness. No claim about optimizing higher-copy separable references is needed.

## An explicit pair of correlated pairs undetectable by any better one-copy test

For the two designated sites set $r=3$, $F=3/4$, $t=Q+rP$, $T=t\otimes t$ and $Z=4$. Each marginal below is Bell-diagonal and has negativity $1/4$. The correlated state admits a strict two-copy improvement despite exact saturation by a common separable reference for the optimization over all one-copy POVMs.

Write $s=(|01\rangle-|10\rangle)/\sqrt2$, $u=(|01\rangle+|10\rangle)/\sqrt2$, $K=|s\rangle\langle u|$, $H=K+K^\dagger=|01\rangle\langle01|-|10\rangle\langle10|$. Put
$$
\sigma=P/2+Q/6,\quad \delta=1/16,\quad e=\delta^2,\quad
\tau=\sigma\otimes\sigma+e H\otimes H.
$$
Each $\sigma\pm\delta H$ is a separable density. Positivity follows from $\lambda_{\min}\sigma=1/6$, while $\sigma^\Gamma=(I-vv^\dagger)/3$, $H^\Gamma=H$ and $Hv=0$ imply positivity of the partial transposes. Hence $\tau$ too is separable, as the equal mixture of the tensor squares of these two states.

Use the Hermitian combinations
$$
U=K\otimes K+K^\dagger\otimes K^\dagger,\qquad
V=K\otimes K^\dagger+K^\dagger\otimes K,\qquad R=U-V.
$$
Here $U,V$ act on orthogonal two-dimensional spaces and have norm one. Define
$$
\omega=3P/4+Q/12,\quad
\Omega=\omega\otimes\omega+
\frac eZ\left(\frac{r^2-1}{2\log r}U+rV\right).
\tag{5}
$$
Both perturbations are traceless on either subsystem, so the marginals are $\omega$. The perturbation has norm at most $e(4/\log3)/4<1/144=\lambda_{\min}(\omega\otimes\omega)$, proving positivity with room to spare. Direct divided differences give $D\log_{T/Z}[\Omega]=\tau$. Thus $T/Z$ maximizes the concave one-copy variational formula for $D_M(\Omega\|\tau)$ with value $b=2[\log2+(3/4)\log(3/4)+(1/4)\log(1/4)]$. This provides a separable upper certificate against all joint one-copy POVMs. The universal lower witness fixes the optimum for the Rains, PPT and separable reference sets alike.

An explicit improving direction for the two-copy objective is $Y(\eta)=T\otimes T+\eta R\otimes R$. Indeed $R=(K-K^\dagger)^{\otimes2}$ and $(K-K^\dagger)^\Gamma=|00\rangle\langle11|-|11\rangle\langle00|$ has zero compression to $v^\perp$. Thus the first derivative of $\log\|Y(\eta)^\Gamma\|_\infty$ vanishes from either side. Put $\ell=\log r$ and $a=\sinh(\ell)/\ell$. Substituting (5) in the modular orbit above gives
$$
\operatorname{Tr}(R B_t)=\frac{2e}{Z}\,[a\cos(2\ell t)-1].
$$
The derivative of the trace-log term is therefore
$$
\operatorname{Tr} A_2(R\otimes R)
=\frac{4e^2}{Z^2}
\left[\frac{a^2}{2}\left(1+\frac{2\ell}{\sinh(2\ell)}\right)-1\right]>0.
\tag{6}
$$
The integral is strictly positive because $\operatorname{Tr}(RB_t)$ is a nonconstant real function and the density is everywhere positive. Hence all sufficiently small positive $\eta$ produce a strict two-copy improvement. The example separates global one-copy measured saturation from regularized saturation even with two Bell-diagonal reductions.

As a numerical cross-check of the example, direct diagonalization gives $\lambda_{\min}(\Omega)=0.00692168897072$. The maximal entrywise residual in $D\log_{T/Z}[\Omega]-\tau$ was below $2\times10^{-16}$. The full 256-dimensional derivative and scalar quadrature both gave $3.83650383\times10^{-7}$ to nine significant figures, in agreement with (6).

[Reproduction code](verify.py) · [Recorded checks](verification.json) · [Prior work and precise scope](related-work.md) · [Independent review](independent-review.md). The calculations use nats and natural logarithms throughout. Divide by $\ln 2$ for bits. Text and output data are CC BY 4.0. Original code is Apache-2.0.

# Uniform mixing-time comparison for systematic and random scans on Ising star forests

Yohtaro Soga · Independent researcher · 3 December 2026

In zero external field, consider a finite graph of \(n\ge1\) vertices that is a disjoint union of stars. The number of stars, sizes, finite ferromagnetic couplings and fixed scan permutation are arbitrary. Isolated vertices count as stars. Let \(P=n^{-1}\sum_v K_v\) choose a uniformly random site and redraw its spin from equilibrium conditional on the other spins. Let \(Q\) apply each of the \(n\) conditional kernels once in the fixed order. Use worst-initial-state total-variation mixing times \(t_P,t_Q\) at threshold \(1/4\). We prove
\[
                         n\,t_Q\le8t_P. \tag{1}
\]
Both sides count individual site updates. The proof permits different relaxation scales on the different stars. The constant is an upper bound; optimality is open. The conditioning and moment arguments below also allow finite signed couplings within stars.

Mike N's [Issue #36, Theorem 2(a)](https://github.com/mnewlin/physics-commons-pc652/blob/efb6de561cb7311dadeb426004c4d09d79f56662/PROOFS.md) obtains \(2+6/\log2\) for a single weighted star. The same submission reports a counterexample to the unrestricted comparison on odd complete bipartite graphs. We use its binary center kernel and center Dirichlet test. The additional estimate controls all components simultaneously at a fixed, discrete number of random updates. [Prior Issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/36) · [Literature comparison](literature.md)

## 1. The systematic chain

Choose a center on each star. In equilibrium its sign \(h_i\) is fair; conditional on that sign, its leaves \(Z_i\) are independent. Write
\[
 \theta_i=\mathbb E_\pi[\mathbb E_\pi(h_i\mid Z_i)^2]\in[0,1).
\]
Finite couplings keep both conditional sign probabilities positive. Between two successive center updates, every leaf is redrawn exactly once conditional on the retained sign. Therefore the center evolves at its update times by the binary chain \(h\to Z\mid h\to h'\mid Z\). Its nontrivial eigenvalue is \(\theta_i\): given \(Z\), its equilibrium signs \(h,h'\) are conditionally independent and have the same conditional mean. Symmetry under spin reversal then gives \(\mathbb E[h'\mid h]=\theta_i h\). This reduction, the arbitrary-order decomposition before and after the center, and the one-star total-variation estimate in Eq. (10) are due to Theorem 2(a) of #36. The alternating-block gap \(1-\theta_i\) also appears in Mike N’s [PC-651 Issue #34, Corollary 1.3](https://github.com/mnewlin/physics-commons-pc651/blob/c7273826c8d430420bfa74aa0960ad791a6cef6f/PROOFS.md). [Issue #34](https://github.com/OpenRSI-Foundation/physics-commons/issues/34)

For \(t\ge2\), map the sign just after the center update in sweep \(t-1\) to the final state in sweep \(t\). The intervening updates comprise all leaves, the center and the remaining suffix of leaves. They define a stochastic kernel that takes a fair input to the Gibbs law. The input sign has bias of magnitude at most \(\theta_i^{t-2}\), because the sign after the first center update has bias at most one. Its chi-squared divergence from a fair sign is the bias squared. Data processing therefore bounds the final divergence on one component by \(\theta_i^{2(t-2)}\).

Updates on distinct components commute. From a deterministic start the systematic outputs on different stars are independent, even for an interleaved global permutation. Multiplying \(1+\chi^2\), using \(1+x\le e^x\), and applying Cauchy–Schwarz gives for \(t\ge3\)
\[
 d_Q(t)\le \tfrac12\sqrt{\exp\!\left(\sum_i \theta_i^{2(t-2)}\right)-1}. \tag{2}
\]
Here \(d_K(t)=\max_x\|K^t(x,\cdot)-\pi\|_{\rm TV}\), and total variation is half the \(\ell^1\) distance.

## 2. A fixed random-update budget

On a component of size \(s_i\) set \(H_i=\sum_{v\in i}(I-K_v)\), so \(P=I-\sum_i H_i/n\) on the full product. Each heat-bath kernel is an orthogonal projection in \(L^2(\pi)\), hence \(0\le H_i\le s_i I\). Let \(\nu_i\) be the normalized spectral measure of \(h_i\) for \(H_i\). Only the center update contributes to its energy. Thus \(\int\lambda\,d\nu_i(\lambda)=1-\theta_i\), the same center-energy calculation used in #36.

Start from \(\pi\) conditioned on all center signs being positive, with density \(\prod_i(1+h_i)\). After \(m\ge1\) discrete random updates let the law be \(\mu\), and let \(b_i=\mathbb E_\mu h_i\). A tensor product with a mean-zero factor on an unused component contributes zero to the one- or two-center expectation. Spectral calculus on the remaining factors gives
\[
\begin{split}
b_i&=\int(1-\lambda/n)^m\,d\nu_i(\lambda),\\
\mathbb E_\mu h_i h_j
&=\iint(1-(\lambda+\eta)/n)^m\,d\nu_i(\lambda)d\nu_j(\eta),\quad i\ne j .
\end{split} \tag{3}
\]
All bases of the powers are nonnegative since \(\lambda+\eta\le s_i+s_j\le n\). The inequality \(1-(\lambda+\eta)/n\le(1-\lambda/n)(1-\eta/n)\) proves that distinct centers have nonpositive covariance under \(\mu\). Fixed-step updates of different components do share a random update budget. Equation (3) keeps that dependence.

Convexity of \((1-\lambda/n)^m\) and the weighted arithmetic-geometric mean inequality give
\[
 b_i\ge\left(1-\frac{1-\theta_i}{n}\right)^m
     \ge \theta_i^{m/n}.
\]
Set \(B=\sum_i b_i^2\), \(S=\sum_i b_i h_i\). Under \(\mu\) its mean is \(B\) and its variance is at most \(B\), by nonpositive covariance and \(b_i\ge0\). In equilibrium it has mean zero and variance \(B\). With \(\delta=\|\mu-\pi\|_{\rm TV}\), the variation measure \(|\mu-\pi|\) has mass \(2\delta\) and is dominated by \(\mu+\pi\). Center at \(B/2\) and apply Cauchy–Schwarz:
\[
 B^2 \le 2\delta\int (S-B/2)^2\,d(\mu+\pi)\le2\delta(2B+B^2/2).
\]
Consequently, for \(\delta<1\),
\[
       \sum_i\theta_i^{2m/n}\le B\le\frac{4\delta}{1-\delta}. \tag{4}
\]
The factor on the right is independent of the number of components.

## 3. Converting the two clocks

Put \(T=t_P\). A zero-field spin is fair, so \(d_P(0)\ge1/2\) and \(T\ge1\). Let \(\bar d_P(t)=\max_{x,y}\|P^t(x,\cdot)-P^t(y,\cdot)\|_{\rm TV}\). The positive and negative parts of a mass-zero signed measure have equal mass. This yields \(d_P(t+u)\le d_P(t)\bar d_P(u)\), while \(\bar d_P(T)\le 2d_P(T)\le1/2\) by the triangle inequality. At \(m=4T\) the mixed starting law in section 2 has \(\delta\le d_P(4T)\le1/32\). Equations (2) and (4), using \(4/31<\log(5/4)\), show that
\[
                 t_Q\le 2+\lceil4T/n\rceil. \tag{5}
\]

For any spin \(h\), not necessarily a center, \(\langle h,(I-P)h\rangle\le1/n\). Its norm is one and \(P\) is positive semidefinite. Jensen's inequality gives \(\langle h,P^T h\rangle\ge(1-1/n)^T\). Starting from equilibrium conditioned on \(h=+1\) makes this correlation the new mean of \(h\), bounded by \(2d_P(T)\le1/2\). Bernoulli's inequality now gives \(T\ge n/2\). At once (5) implies the weaker \(nt_Q\le 4T+3n\le10T\).

The same lower bound before Bernoulli saves two units of the comparison constant. Set \(x=T/n\). For \(n>1\),
\[
 T\ge\left\lceil\frac{\log2}{-\log(1-1/n)}\right\rceil .
\]
For \(n\ge11\), \(-\log(1-1/n)\le1/(n-1)\) gives \(x\ge(10/11)\log2>5/8\). For \(3\le n\le10\) the displayed integer lower bounds are respectively \(2,3,4,4,5,6,6,7\), each at least \(5n/8\). These entries may be checked by comparing powers of the integers \(n-1\) and \(n\). For \(5/8\le x\le3/4\), \(2+\lceil4x\rceil\le5\le8x\); for \(x\ge3/4\), \(2+\lceil4x\rceil\le3+4x\le8x\). When \(n=2\), either \(T=1\) and (5) gives \(t_Q\le4\), or \(T\ge2\) and the same rounding bound applies. When \(n=1\), both kernels redraw the unique spin and both mixing times equal one. These cases prove (1).

## 4. Identical components

Fix a star of size \(s\), with \(0<\theta<1\), and let \(\gamma\) be the least positive eigenvalue of \(H=\sum_v(I-K_v)\) on that star. For \(k\) copies in any interleaving of one fixed local order, \(n=ks\), we obtain
\[
 t_Q=\frac{\log k}{-2\log\theta}+O(1),\qquad
 t_P=\frac{n\log k}{2\gamma}+O(n),\qquad
 \lim_{k\to\infty}\frac{nt_Q}{t_P}=
 \frac{\gamma}{-\log\theta}\le\frac{1-\theta}{-\log\theta}<1. \tag{6}
\]
The constants in the error terms may depend on the fixed star. The continuous-time identical-product cutoff with bounded window is given in Lubetzky and Sly, [Corollary 3.1](https://arxiv.org/pdf/1202.4246#page=17). We record the discrete update clock explicitly. For the first lower bound, condition all initial centers to be positive. The initial pre-center leaves already have the correct conditional law, so the independent center signs after \(t\) sweeps have means \(\theta^t\). A sign of bias \(b\) has affinity \((\sqrt{1+b}+\sqrt{1-b})/2\le e^{-b^2/8}\) with a fair sign. Since affinity multiplies and total variation is at least one minus affinity, \(d_Q(t)\ge1-e^{-k\theta^{2t}/8}\). The upper bound is (2).

For the random upper bound use a product orthonormal eigenbasis. An eigenfunction indexed by local eigenvalues \(\lambda_{j_i}\) has eigenvalue \(1-\sum_i\lambda_{j_i}/n\) for \(P\). Its \(2t\)-th power is at most \(\prod_i e^{-2\lambda_{j_i}t/n}\). At each state the sum of squared nonconstant local eigenfunction evaluations is at most \(M=1/\min_x\pi_*(x)-1\), where \(\pi_*\) is the one-star Gibbs law. Thus the worst-case chi-squared distance is at most \((1+M e^{-2\gamma t/n})^k-1\).

For the lower bound select a real, centered, unit-norm gap eigenfunction \(f\), and start all copies at a state where it takes its positive maximum \(a\). The sum \(F=\sum_i f_i\) has expected value \(ka(1-\gamma/n)^t\). The two-copy products have eigenvalue \(1-2\gamma/n\ge0\) for \(k\ge2\), so distinct copies' contributions to \(F\) have nonpositive covariance. Consequently its variance is at most \(k\|f\|_\infty^2\). In equilibrium it has variance \(k\) and zero mean. At \(t=\lfloor n(\log k/(2\gamma)-C)\rfloor\), the square of the mean divided by \(k\) tends to \(a^2e^{2\gamma C}\). Chebyshev's inequality at the midpoint of the means gives separation exceeding \(1/4\) for sufficiently large fixed \(C\). Finally \(h\) is a trial function giving \(\gamma\le1-\theta\).

**The product profile.** In the channel from the previous center sign to the final state in section 1, let \(A_+,A_-\) be the two output laws, and set \(\phi=(A_+-A_-)/(2\pi_*)\), \(\sigma^2=\mathbb E_{\pi_*}\phi^2\), and \(\rho=\max_x|\mathbb E_x h_{\rm first}|\) for the sign just after the first center update. The exact local density after \(t\ge2\) sweeps from \(x\) is \(1+(\mathbb E_x h_{\rm first})\theta^{t-2}\phi\). Spin reversal takes \(\phi\) to \(-\phi\). A random spin reversal maps a law with maximal coefficient to any smaller signed coefficient and preserves equilibrium, so the extremal start on each copy realizes the product worst-case distance. We have \(\rho\ge\theta>0\) by conditioning the equilibrium starting center to be positive, and \(\sigma\ge\theta>0\) by testing the final center sign against \(\phi\).

For integer pairs \(k_j\to\infty,\ t_j\ge2\), suppose \(\sqrt{k_j}\rho\sigma\theta^{t_j-2}\to u\in[0,\infty]\). Then \(d_{Q,k_j}(t_j)\to 2\Phi(u/2)-1\), where \(\Phi\) is the standard normal distribution function. The finite nonzero case is the established small-tilt product profile of Lubetzky and Sly, Proposition 7, applied to this density. Indeed the log likelihood under equilibrium is a sum of independent log tilts with bounded \(\phi\). Taylor expansion, the central limit theorem and the law of large numbers give \(N(-u^2/2,u^2)\); the bounded continuous test \((1-e^z)_+\) yields the stated distance. For zero use the exact chi-squared product, and for infinity apply the preceding center-sign lower bound. The integer subsequence matters because the local scan is evaluated after complete sweeps. [Proposition 7](https://arxiv.org/pdf/1202.4246#page=5)

Text and data under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

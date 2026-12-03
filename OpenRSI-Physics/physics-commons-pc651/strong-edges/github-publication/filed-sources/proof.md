# Edge-deletion derivatives and strong-bond relaxation for finite Ising heat-bath dynamics

Yohtaro Soga · Independent researcher · 3 December 2026

Supplement to the bridge comparison for OpenRSI-Physics PC-651. The question asks whether increasing a ferromagnetic coupling can ever increase the single-site heat-bath spectral gap. The original contribution proved monotonicity on bridges and a one-edge quasiconcavity theorem on general graphs. This supplement gives an exact sign test at edge deletion for monotonicity in a fixed background, a sufficient monotone tail on every edge, and an explicit coefficient when a specified bond becomes strong. For a matching of equally strong bonds it determines all slow eigenvalues through a finite chain of pair signs. The monotonicity question for all edges on all finite ferromagnetic graphs remains open. [Original contribution, Issue #104](https://github.com/OpenRSI-Foundation/physics-commons/issues/104) · [Earlier contribution, Issue #34](https://github.com/OpenRSI-Foundation/physics-commons/issues/34)

## Model and time convention

Take a finite simple graph $G=(V,E)$ with free spins $\sigma_v\in\{-1,1\}$. In Sections 1–3 and 5 the field is zero and all dimensionless couplings are finite and nonnegative. Vary only $J=J_{uv}$ at the specified bond $e=\{u,v\}$. A zero coupling means that the edge is absent. Gibbs probabilities are proportional to $\exp(\sum_{ij\in E}J_{ij}\sigma_i\sigma_j)$ with each edge counted once. Write $\sigma^{(i)}$ for a configuration with spin $i$ flipped. The negative generator gap $\gamma(J)$ uses independent update clocks of rate one at each vertex. At its clock a spin is redrawn from its Gibbs conditional law, so that its actual flip rate is $\pi_J(\sigma^{(i)})/[\pi_J(\sigma)+\pi_J(\sigma^{(i)})]$. For one discrete uniformly selected site per time step the spectral gap is $\gamma(J)/|V|$. Throughout, $c_0=\mathbb E_0[\sigma_u\sigma_v]$ and $r=(1-c_0)/(1+c_0)>0$; both use the edge-deleted Gibbs law.

We use the following result from Issue #104. For $0\le a<b<c$, $\gamma(b)\ge\min\{\gamma(a),\gamma(c)\}$, with strict inequality when the positive-coupling support at the middle point is connected. In particular, $\gamma(J)\le\gamma(0)$ for all $J\ge0$ implies pairwise nonincrease for the specified edge. The variational argument in Section 5 recalls the fixed-space formula underlying this result. [Pinned original proof](https://github.com/gawakkyu0603-bit/physics/blob/d93fa5d85ae88a0fd8e537a99d89b9d0b1ac5d75/OpenRSI-Physics/physics-commons-pc651/proof.md)

Sections 1 and 2 compare individual couplings, Sections 3 and 4 identify the time scale and weights of rare changes of aligned pairs, and Section 5 reduces the full-strength question to the odd gap eigenspace at deletion. Only Section 4 permits external fields and signed fixed background bonds. Monthus and Garel treated two spins in the fields of a frozen exterior in §IV.C.2–4, equations (53)–(69), and their Appendix B.1, equation (B2), includes the two-spin case. Our matching formula averages over all free spins in each aligned sector and gives the full first-order spectrum for a fixed finite background. [Monthus and Garel, §IV.C](https://arxiv.org/pdf/1212.0643#page=8) · [Appendix B.1](https://arxiv.org/pdf/1212.0643#page=29)

## 1. All strengths on a chord of a linear-gap graph

Suppose the deleted graph has a gap eigenfunction $f=\sum_x a_x\sigma_x$, $a_x\ge0$. For fixed such $f$, the Rayleigh quotient is nonincreasing under ferromagnetic coupling increments by Mike N's Corollary 1.1, including the case of adding a new edge. Thus $\gamma(J)\le R_J(f)\le R_0(f)=\gamma(0)$ for every $J\ge0$. Apply the one-edge quasiconcavity of #104: at $0<s<t$, $\gamma(s)\ge\min(\gamma(0),\gamma(t))=\gamma(t)$. If the positive support is connected at $s>0$, strict quasiconcavity gives strict comparison for two different positive strengths. Comparison from zero then follows by insertion of an intermediate strength. Strictness for a disconnected graph is not asserted.

A sufficient and checkable graph hypothesis is that every component **after deletion** has maximum positive degree two. For this graph the gap is attained by a linear spin combination with nonnegative coefficients, using the closed linear subspace identified by Nacu. To verify this characterization directly, on a connected path or cycle $L\sigma_x=-\sigma_x+\sum_{y\sim x}b_{xy}\sigma_y$ with positive $b_{xy}$ for all positive edges. Perron–Frobenius gives an eigenfunction with strictly positive coefficients. Let $F$ be this strictly increasing linear eigenfunction and $g$ a nonconstant increasing gap eigenfunction, which exists by Nacu's Lemma 3. Since the configuration space is finite, $F-\epsilon g$ is increasing for some $\epsilon>0$. Positive association gives $\operatorname{Cov}(F,g)\ge\epsilon\operatorname{Var}(g)>0$. Self-adjointness now identifies the two eigenvalues. An isolated site has the spin itself as gap mode. For separate components choose the one giving the least gap. Its linear mode extends by zero coefficients.

Thus the conclusion covers a new interior chord of a path, including a cycle with two external path segments, or an inserted chord of a cycle (a theta graph). The claim concerns variation of **that chord**. The remaining cycle edges need not have maximum degree two following their own deletion. The input results are substantial: the nonnegative linear-test theorem and linear characterization were already in #34. Monotonicity on a pure cycle was proved by Nacu. This is a short corollary obtained by combining those inputs with the quasiconcavity result. [Issue #34, Corollaries 1.1–1.2](https://github.com/mnewlin/physics-commons-pc651/blob/c7273826c8d430420bfa74aa0960ad791a6cef6f/PROOFS.md) · [Issue #104](https://github.com/OpenRSI-Foundation/physics-commons/issues/104) · [Nacu, §§2–3](https://arxiv.org/pdf/math/0305056)

## 2. A monotone tail and an explicit envelope on every edge

Write $C(J)=\mathbb E_J\sigma_u\sigma_v$. Test with $f=\sigma_u+\sigma_v$. Only the two endpoints contribute to its Dirichlet energy. Since $\mathbb E(\sigma_u\mid\sigma_v)=C(J)\sigma_v$ by spin reversal, conditioning on all spins other than $u$ gives mean conditional variance no larger than $1-C(J)^2$, and the analogous estimate holds at $v$. The variance of $f$ is $2(1+C(J))$. Therefore
$$
 \gamma(J)\le1-C(J)
    =\frac{2r e^{-2J}}{1+r e^{-2J}}.                         \tag{1}
$$
The equality in (1) after the inequality is the elementary tilt of the two endpoint-alignment sectors when one bond varies. Define
$$
 J_*=\tfrac12\log\!\left(\frac{r(2-\gamma(0))}{\gamma(0)}\right).
$$
Equation (1) at $J=0$ implies $J_*\ge0$. For $t>J_*$, (1) gives $\gamma(t)<\gamma(0)$. Applying three-point quasiconcavity with endpoint 0 proves monotonicity on $[J_*,\infty)$. Together with strict quasiconcavity, the comparison is strict if the positive support is connected at the middle point. Use an intermediate strength to cover $J_*=0$. For disconnected products (1) and weak comparison still hold. At parameter $t>J_*$ the conclusion even compares $t$ with **any** smaller nonnegative $s$ by the same argument. The threshold suffices, while the actual monotone interval may start earlier.

## 3. Exact leading asymptotic for an arbitrary strong edge

For every fixed finite environment (including graphs with cycles),
$$
 \boxed{\gamma(J)=2\,\frac{1-c_0}{1+c_0}\,e^{-2J}
                    +O_G(e^{-4J})\quad (J\to+\infty).}       \tag{2}
$$
The implicit constant depends on all fixed couplings as well as the graph. In particular the equilibrium envelope (1) is asymptotically saturated. Even in a graph with low-lying internal modes they stay at a fixed positive gap in this one-edge limit. No uniformity in a varying graph or background temperature is assumed.

Put $x=e^{-2J}$. The generator $L(x)$ has entries real-analytic near zero: for an aligned endpoint its flip probability is $xa/(1+xa)$ with $a=e^{-2\sigma_i h_i^0}>0$ computed from its local field with the tested bond omitted. For a misaligned endpoint it is $1/(1+x/a)$. The other site rates are independent of $x$. At zero there are two irreducible closed classes $A_+$ and $A_-$ (the common endpoint spin), since all other source weights stay finite. The other configurations are transient: each endpoint has flip rate one, and the first such event reaches an aligned class. Internal flips cannot affect the probability of the two equally likely exit endpoints. On spin-odd functions, the zero eigenvalue of $L(0)$ is simple. Its right nullvector is $g=(\sigma_u+\sigma_v)/2$. On a misaligned state the two absorbing signs have equal hitting probabilities. A normalized left functional is $(\mu_+-\mu_-)/2$, where each $\mu_s$ is the Gibbs law of the remaining spins with endpoints fixed at $s,s$, so that the functional of $g$ equals one. The even sector has one zero eigenvalue (constants), which stays zero. All other spectral values stay away from zero by finiteness. Semisimplicity of a finite Markov generator at zero follows from boundedness of its semigroup.

From the usual simple-eigenvalue derivative (differentiate the eigenvector equation and apply the left functional), the derivative of the small eigenvalue of $-L(x)$ is $\mathbb E_{\mu_+}[a_u+a_v]$. Define $Z_{++}, Z_{+-}, Z_{-+}, Z_{--}$ as the unconstrained-background partition sums with the corresponding two endpoint values **held fixed**, omitting $e$. Flipping a single endpoint pairs each state in $A_+$ with its opposite at that endpoint. The ratio of their unnormalized background weights is $a_i$. Thus the derivative is $(Z_{-+}+Z_{+-})/Z_{++}=2r$, by spin reversal. Simple analytic eigenvalue perturbation gives (2), and identifies this as the actual spectral gap for all sufficiently large $J$.

## 4. An effective spin chain for any fixed matching of strong bonds

Let $m\ge1$ distinct, pairwise vertex-disjoint bonds all have the same dimensionless strength $J\to+\infty$. All remaining pair couplings and external fields are fixed finite reals, now allowed to have either sign. Use the Gibbs weight $w$ with the $m$ edges omitted. Index the $2^m$ aligned sectors by $s\in\{-1,1\}^m$. Let $Z_s$ sum $w$ in the sector where both endpoints of pair $i$ equal $s_i$. Let $M_i(s_{-i})$ sum $w$ with pair $i$ misaligned (either orientation) and the other pairs aligned as in $s$. The following generator on the $m$ signs is explicit:
$$
 (Bf)(s)=\sum_i\frac{M_i(s_{-i})}{2 Z_s}
                  \bigl(f(s^{(i)})-f(s)\bigr).                \tag{3}
$$
It is irreducible and reversible with weights $Z_s$. As $x=e^{-2J}\downarrow0$, exactly $2^m$ eigenvalues of $-L(x)$, including its zero, are $O(x)$. Dividing them by $x$ gives the spectrum of $-B$ in the limit, multiplicities included. All other eigenvalues are bounded away from zero. In particular the gap divided by $x$ tends to the gap of $-B$.

Indeed at $x=0$ the number of misaligned pairs can only decrease. Each such pair resolves at total rate two upon its first endpoint clock, regardless of spins elsewhere. Its two possible signs are equiprobable even if internal updates are interspersed. Every aligned sector is a closed irreducible class. Let $H$ extend a function of sectors harmonically via the eventual alignment probabilities and let $U$ average a function with the conditional Gibbs laws in aligned sectors. Then $UH=I$, $L(0)H=0$, $UL(0)=0$ and $HU$ projects onto the kernel. For a state in aligned sector $s$, the event breaking a single strong pair has first derivative $a_i^{(u)}$ or $a_i^{(v)}$ in its flip rate. The harmonic continuation there, starting with just this pair broken, is $(f(s)+f(s^{(i)}))/2$. Averaging those rates over the aligned sector replaces their sum by $M_i(s_{-i})/Z_s$, using the same endpoint flip pairing as above. Hence $UL'(0)H=B$.

For clarity about multiplicities, the spectral projector $P(x)$ of the small eigenvalue cluster is analytic via the finite resolvent on a circle separating zero from the other eigenvalues at $x=0$. In the frame $P(x)H$, the restricted matrix is $[UP(x)H]^{-1}U L(x)P(x)H$. Its constant term is zero and its linear term is $UL'(0)H=B$ since $UL(0)=0$. Continuity of the eigenvalues of the restricted matrix divided by $x$ gives the claimed convergence. Finite-$J$ reversibility guarantees real ordered eigenvalues even though the limiting generator on the entire configuration space has transients. The fixed background graph may be disconnected.

## 5. A necessary and sufficient first-variation test at deletion

Let $p=\pi_J(\sigma_u=\sigma_v)$, and write $\mu_{\mathrm a}$ and $\mu_{\mathrm b}$ for the deletion law conditioned on an aligned or broken bond, respectively. If $a,b>0$ are their unnormalized partition sums at deletion, then
$$
 p(J)=\frac{ae^J}{ae^J+be^{-J}},\qquad
 p_0=p(0)=\frac{1+c_0}{2},\qquad
 \frac{dp}{dJ}=2p(1-p).
$$
The conditional laws stay fixed as $J$ varies, so $\pi_p=p\mu_{\mathrm a}+(1-p)\mu_{\mathrm b}$. Write $\lambda_0=\gamma(0)$ and $W=\{f:f(-\sigma)=-f(\sigma)\}$. For $f\in W$, let $N_p(f)=\sum_\sigma\pi_p(\sigma)f(\sigma)^2$. Its Dirichlet form is
$$
 \mathcal E_p(f)
 =\sum_{\{\sigma,\tau\}:\,\text{single flip}}
 H(\pi_p(\sigma),\pi_p(\tau))\, [f(\sigma)-f(\tau)]^2,\qquad
 H(z,w)=\frac{zw}{z+w},
$$
where each unordered pair occurs once. Put $A(p)[f]=\mathcal E_p(f)-\lambda_0 N_p(f)$ and let $F$ be the kernel on $W$ of its polarized form at $p_0$. Equivalently, $F$ is the full odd gap eigenspace of the deleted chain. Then for this edge and fixed ferromagnetic background,
$$
 \boxed{\quad
 \gamma(J)\text{ is nonincreasing on }[0,\infty)
 \ \Longleftrightarrow\
 \min_{0\ne f\in F}\frac{A'(p_0)[f]}{N_{p_0}(f)}\le0 .
 \quad}                                                       \tag{4}
$$
The quotient uses differentiation with respect to alignment probability. Its minimum is the least eigenvalue of the first-variation form restricted to $F$ with mass form $N_{p_0}$. In particular, a single direction with zero variation suffices even if other directions have positive variation.

**Proof.** A finite attractive chain admits a nonconstant increasing eigenfunction at the gap. Spin reversal commutes with the generator, and the odd part of such a function is nonzero because its values at the two extreme configurations differ. This remains true when another eigenfunction with the same eigenvalue is even. Thus $\gamma(J(p))=\min_{0\ne f\in W}\mathcal E_p(f)/N_p(f)$ on $p_0\le p<1$. The argument uses zero field and ferromagnetic couplings. [Nacu, Lemma 3](https://arxiv.org/pdf/math/0305056) · [Issue #104](https://github.com/OpenRSI-Foundation/physics-commons/issues/104)

Fix a Euclidean unit sphere in $W$. On this compact sphere, $N_p$ stays bounded below by a common positive constant in a neighborhood of $p_0$. The quotient $R_p=\mathcal E_p/N_p$ has a uniform Taylor expansion there because all fiber masses are positive and affine in $p$. Its minimizers at $p_0$ are precisely the unit vectors in $F$. Keeping any such minimizer fixed supplies an upper bound on the right difference quotient of the gap. For a lower bound choose minimizers $f_h$ at $p_0+h$ for $h>0$. Compactness and continuity imply that each subsequential limit as $h\downarrow0$ belongs to $F$. The inequality $R_{p_0}(f_h)\ge\lambda_0$ and the uniform expansion give
$$
 \left.\frac{d^+}{dp}\gamma(J(p))\right|_{p_0}
 =\min_{0\ne f\in F}\frac{\mathcal E'_{p_0}(f)-\lambda_0 N'_{p_0}(f)}{N_{p_0}(f)}. \tag{5}
$$
Consequently a strictly positive minimum forces an increase at sufficiently small $J>0$, and monotonicity requires the condition in (4).

Conversely, take a nonzero $f\in F$ with $A'(p_0)[f]\le0$. The harmonic-mean factor $H$ is jointly concave on positive arguments. Indeed its second derivative along a line with velocities $(\dot z,\dot w)$ is $-2(w\dot z-z\dot w)^2/(z+w)^3$. The fiber formula then makes $A(p)[f]$ concave since $N_p(f)$ is affine. It vanishes at $p_0$ and is bounded above by its tangent there. Hence $A(p)[f]\le0$ throughout $[p_0,1)$, also when its initial derivative vanishes. The Rayleigh principle gives $\gamma(J)\le\lambda_0$, and the deletion reduction from #104 yields pairwise nonincrease. This proves (4). The concavity used for a zero direction is a statement about this fixed test function.

All entries in the test can be assembled at deletion. For fiber masses $z,w$, write $z'=(\mu_{\mathrm a}-\mu_{\mathrm b})(\sigma)$ and $w'=(\mu_{\mathrm a}-\mu_{\mathrm b})(\tau)$. The derivative of its conductance is $(w^2 z'+z^2 w')/(z+w)^2$. The mass derivative is $\sum_\sigma(\mu_{\mathrm a}-\mu_{\mathrm b})(\sigma)f(\sigma)^2$. Multiplying (5) by $2p_0(1-p_0)>0$ gives the right derivative in $J$. The criterion uses the full odd eigenspace or equivalent certified spectral data. A small numerical eigenvalue near zero does not certify a weak inequality. The sign for general graphs remains open.

**Two boundary checks.** For an isolated dimer $F=\mathrm{span}(\sigma_u,\sigma_v)$. For $f=x\sigma_u+y\sigma_v$ one finds $A'(p_0)[f]=-4xy$ and $N_{p_0}(f)=x^2+y^2$, so the compressed eigenvalues are $-2,2$ and the right derivative in $J$ is $-1$. For a path with three sites, one existing edge $K=\operatorname{atanh}(1/2)$ and a tested adjacent edge $J$, the known linear spin equations give $\gamma(J)=\tfrac12-\tfrac9{16}J^2+O(J^4)$. Two disconnected dimers of strengths $K,J$ instead have $\gamma(J)=\min\{\tfrac12,1-\tanh J\}$. These examples distinguish zero first variation followed by a decrease from a genuine plateau.

## Scope of the contribution

Section 1 combines Mike N.'s linear-observable comparison with the deletion reduction already published in #104. Sections 2–3 give a static upper envelope and its exact leading coefficient in the one-strong-edge limit. Section 4 obtains the partition-sum generator and the limiting slow spectrum of a disjoint matching with a common scale. Section 5 connects the sign of a single deleted-edge variational problem to every nonnegative value of that coupling. Each statement is finite volume. The general all-edges conjecture and the official universal Lean target remain open. [Sources and related results](literature.md) · [Verification record](verification.txt)

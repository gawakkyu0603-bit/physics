# A support obstruction for every logarithmic perturbation of a dephrasure input

**Yohtaro Soga · 2 December 2026 · PC-306**

Fix $0<p<1/2$, $c=1-2p$, and $n\ge1$. Let $B,E$ be the two complementary channels for $n$ independent dephrasure uses. For any input states $\rho,\sigma$, write $P_\omega$ for the support projector of $\omega$ and let

$$
 w_F=\operatorname{Tr}[(I-P_{F\rho})F\sigma],\qquad F=B,E.
$$

In the whole range $q\ge g(p)=c^2/(1+c^2)$, set $K_n=q^n-[(1-q)c^2]^n$. Then

$$
 \boxed{\quad w_E-w_B
  \ \ge\ K_n\,\operatorname{Tr}[(I-P_\rho)\sigma].\quad}
$$

This includes arbitrary coherent, entangled and mixed anchors and arbitrary fixed affine mixing directions. For a fixed pair $\rho,\sigma$,

$$
 I_c((1-a)\rho+a\sigma)
 = I_c(\rho)+(w_B-w_E)a\log(1/a)+O(a)
 \qquad(a\downarrow 0).
$$

The coefficient is always nonpositive at the boundary, and strictly negative in its interior if the perturbation leaves the support of the original state. If $\operatorname{supp}\sigma\subseteq\operatorname{supp}\rho$, order preservation under each channel gives $w_E=w_B=0$. In particular every fixed nontrivial linear mixing direction out of any fixed pure anchor gives negative coherent information for sufficiently small positive $a$ in the interior. The $O(a)$ bound is a statement for a fixed pair and channel, with no uniform size asserted for this neighborhood. The statement concerns the leading logarithmic term. It places no restriction on the sign of the order-$a$ remainder when the coefficient vanishes at $q=g(p)$, or on finite-amplitude witnesses. The general logarithmic criterion is due to Siddhu, and in support-projector form to Singh and Datta. [Siddhu (2021)](https://doi.org/10.1038/s41467-021-25954-0) · [Singh and Datta (2022), Theorems II.7 and II.14](https://doi.org/10.1038/s41534-022-00550-2)

## 1. Reduction to a random-set comparison

Let $\Delta$ pinch in the product $Z$ basis, set $A=\{x:\rho_{xx}>0\}$, and denote by $P_A$ the coordinate projector for $A$. Positivity of $\rho$ implies $P_\rho\le P_A$. Also $\rho\le M\Delta\rho$ for some finite $M$, by restriction to $P_A$. For each word $x$ and coordinate set $T$, define $u_x(T)=1$ if no word in $A$ agrees with $x$ on every coordinate of $T$, and zero otherwise. This event is increasing in $T$. Since $A\ne\varnothing$, $u_x(\varnothing)=0$ and $u_x([n])=1_{x\notin A}$. Let $U_x(s)=\mathbb E u_x(T_s)$, where each coordinate of $T_s$ is independently retained with probability $s$.

In a fixed flag sector let $J$ be the coordinates delivered to Bob. Bob's output is the phase-damped partial trace on $J$. On computational coordinates $b,b'$ its entries are those of the reduced density multiplied by $K_{bb'}=c^{\operatorname{dist}(b,b')}$. The matrix $K$ is positive definite as a tensor product of positive definite two-dimensional matrices. Therefore, for $\tau=\operatorname{Tr}_{J^c}\rho$,
$$
 K\odot\tau \ \succeq\ \lambda_{\min}(K)\operatorname{diag}\tau.
$$
This follows by the Schur product theorem and includes $J=\varnothing$ by the scalar convention. Coordinate vectors outside the projected set $A|_J$ have zero diagonal weight and hence zero rows by positivity. These facts establish that the Bob support projector is precisely the coordinate projection on $A|_J$. Consequently his leakage depends only on the diagonal of the rare signal,
$$
 w_B=\sum_x \sigma_{xx}U_x(1-q).
$$

Let $\bar w_E=\operatorname{Tr}[(I-P_{E\Delta\rho})E\sigma]$. Order preservation gives $P_{E\rho}\le P_{E\Delta\rho}$. In every sector $J$ the erased coordinates $J^c$ reach the environment intact, and the surviving coordinates $J$ reach it through a $Z$-measurement followed by pure-tag preparation. The state $E\Delta\rho$ is block diagonal in the erased word, hence its support projector is block diagonal there. The surviving inputs already undergo $Z$-measurement. This proves $\bar w_E=\operatorname{Tr}[(I-P_{E\Delta\rho})E\Delta\sigma]$. Further,
$$
 w_E-\bar w_E
 \ \ge\ q^n\operatorname{Tr}[(P_A-P_\rho)\sigma].
$$
Indeed each sector contributes the trace against a positive difference of nested support projections. On the all-erased sector the environment is the identity channel up to a fixed isometry, giving exactly the summand displayed.

## 2. A one-sided test against the coordinate support

Consider one term $x$ in the mixture $\Delta\sigma$. A measurement may depend on this $x$ because it only proves a lower bound on the same support-projector leakage for each term. For a surviving coordinate with pure tag $|t_z\rangle$, measure the projection $I-|t_{1-x_i}\rangle\langle t_{1-x_i}|$. It confirms $x_i$ with probability $1-c^2$ under input $x$ and with probability zero if the true symbol is $1-x_i$. All erased coordinates can be read in their computational basis. Accept if all read erased bits agree with $x$ and the coordinates read or confirmed exclude every word of $A$. On every basis word in $A$, acceptance probability is zero. The acceptance effect is thus supported in the kernel of $E\Delta\rho$ and is bounded by its kernel projection.

Under the candidate word $x$, each coordinate is confirmed or read with probability
$\alpha=q+(1-q)(1-c^2)=1-(1-q)c^2$, independently between coordinates. Therefore $\bar w_E\ge\sum_x\sigma_{xx}U_x(\alpha)$. Put $\beta=1-q\le\alpha$. A monotone coupling gives $U_x(\alpha)\ge U_x(\beta)$. A sharp comparison gives a quantitative improvement if $x\notin A$.

For such $x$, let $m_j$ be the mean of $u_x$ over subsets of exactly $j$ elements. A random ordering, read one element at a time, shows $0=m_0\le m_1\le\cdots\le m_n=1$. Let $D_j=\Pr[\mathrm{Bin}(n,\alpha)\ge j]-\Pr[\mathrm{Bin}(n,\beta)\ge j]$. The difference $U_x(\alpha)-U_x(\beta)$ equals $\sum_{j=1}^n(m_j-m_{j-1})D_j$, a convex combination. For $0<\beta<\alpha<1$ the ratio of the binomial point masses at $j$ for $\alpha$ and $\beta$ is increasing in $j$. Thus $D_{j+1}-D_j=\Pr[\mathrm{Bin}(n,\beta)=j]-\Pr[\mathrm{Bin}(n,\alpha)=j]$ changes sign at most once, from positive to negative. The minimum of the $D_j$'s is at $1$ or $n$. Now $\alpha+\beta\ge1$, since $\alpha+\beta=1+(1-q)(1-c^2)$. The intervals $[1-\alpha,1-\beta]$ and $[\beta,\alpha]$ have equal length and the latter lies further to the right. Integrating the nondecreasing derivative of $t^n$ therefore gives
$$
 D_n=\alpha^n-\beta^n\ \ge\ (1-\beta)^n-(1-\alpha)^n=D_1=K_n.
$$
Endpoints follow by continuity. For $x\in A$, $u_x=0$ identically. Combining,

$$
 w_E-w_B\ \ge\
 K_n\operatorname{Tr}[(I-P_A)\sigma]
 +q^n\operatorname{Tr}[(P_A-P_\rho)\sigma].
$$

Since $q^n\ge K_n\ge0$, the boxed result follows. Finally, for a finite-dimensional mixture $(1-a)\omega+a\tau$, eigenvalues issuing from zero have first-order coefficients equal to the eigenvalues of the compression of $\tau$ to $\ker\omega$. Eigenvalues issuing from positive values contribute $O(a)$ to the entropy change. Hence the coefficient of $a\log(1/a)$ is $\operatorname{Tr}[(I-P_\omega)\tau]$, proving the stated expansion.

**Sharpness for every blocklength.** Take $\rho=|0^n\rangle\langle0^n|$ and $\sigma=|1^n\rangle\langle1^n|$. Bob sees an orthogonal output as soon as one bit survives, so $w_B=1-q^n$. The environment sees an orthogonal output if any bit is erased. In the all-surviving sector its two pure tag words have squared overlap $c^{2n}$, giving $w_E=1-[(1-q)c^2]^n$. Thus $w_E-w_B=K_n$, attaining the uniform bound. In particular the logarithmic coefficient can vanish at the threshold for a genuine mixing direction. These are the two signals of the known weighted-repetition input. The optimality comparison with *all* perturbations, including entangled ones, is the result established here.

## 3. A class satisfying the support condition of Singh and Datta

For $g(p)\le q<k(p)=c/(1+c)$ the channel satisfies the necessary condition of Singh and Datta, published Theorem II.14, at *all* tensor lengths. Indeed the inequality just proved holds for every test density $\sigma$, so by duality it gives
$$
 E^*(I-P_{E\rho})-B^*(I-P_{B\rho})\succeq K_n(I-P_\rho)
$$
for all anchors. Taking the anchor pure and dropping the right side is the stated necessary condition. The discussion of their paper asks for further channels satisfying it. The example here has a Choi state with negative partial transpose and admits no antidegrading map. For the former, the partial transpose of the normalized Choi state's surviving block has eigenvalue $-(1-q)c/2$ on the antisymmetric two-qubit vector. For the latter, test the input states $|+\rangle$ and $|-\rangle$. Their output trace distance is $(1-q)c$ for Bob and $q$ for the environment, as its surviving tag branch sees the same diagonal for both. The former is larger for $q<k(p)$, ruling out a channel from the environment to Bob by data processing. Membership in the zero-capacity set remains undecided in this gap. [Singh and Datta, Theorem II.14 and Discussion](https://doi.org/10.1038/s41534-022-00550-2) · [Leditzky, Leung and Smith, §IV](https://arxiv.org/abs/1806.08327)

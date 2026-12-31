# Independent check of the orthogonal-label fidelity law

I checked [window.md](window.md), SHA-256
`2930E99DACE22CA982103DAD53320CE5C6573F7B03176D1655FF83FEC8466904`,
against [half.md](half.md), Sections 1 and 3. I found no remaining defect.

**One shot.** The list threshold is inclusive, so even a tie at $1/M$ leaves at most $M$ entries. A missing label needs no extra failure index. The revised text sends every auxiliary register back, including the copied label. This is essential to the Uhlmann argument. For the converse, splitting after applying $\sqrt{L_x}$ retains the possible interference between the two parts through the triangle inequality. The squared average tail norm is bounded by
$$
 M\sum_b p(b)\sum_{x:\,J(x,b)>t}p(x|b)T(y_x|b)\le M2^{-t}.
$$
Orthogonality gives the required subprobability sum even when the labels span only part of Bob's output. These steps give (W1) for root fidelity.

**Limits and endpoints.** On the conditional variance event in the proof, the Berry–Esseen third-moment ratio is at most $n\|J-a(X)\|_\infty^3/(nv/2)^{3/2}$. The square root costs at most the square root of that error. Slutsky's theorem applies without independence of the empirical variance and the centered conditional mean. For $v=0<u$ the limiting normal has no atom at $s$. For $u=v=0$ the uniform-subset protocol equalizes conditional success on every supported pair and meets the diagonal converse. The binary example has zero inner product and the stated complementary diagonal reductions. For additive noise the next probability satisfies $Mq\le S$, even at ties. The upper and lower type bounds differ at most polynomially for fixed alphabet.

**Overlap and limits.** [George, Berta and Tomamichel](https://arxiv.org/pdf/2612.34883v1) supply the channel converse in Section 6 and the NS exponent in Theorems 1.2 and B.6. An orthogonal target is equivalent at each budget to a classical copy $C=X$ with the same $XB$ law. Alice can match the initial purifications locally. At output Bob converts $y_x$ to $x$ and coherently generates $b$ with law $p(b|x)$, returning its purifying copy to Alice. Conversely he returns $b$ and maps $x$ to $y_x$. Alice can align the resulting purifications in each direction. For this copy, (369) reduces to the minimum of
$D(\theta_X\Vert p_X)+D(\theta_{XB}\Vert p_{XB})+sH_\theta(X|B)$.
In the additive case simultaneous translation averaging is valid by convexity, see (389). This gives $\min_\nu(D(\nu\Vert P)+sH(\nu))$, hence the stated NS exponent by minimax. The additive Gaussian window is familiar from [classical fixed-length coding](https://arxiv.org/abs/cs/0503089). I found no corresponding two-sided EA and NS bound (W1) or conditional square-root limit (W2) in GBT. The conclusions concern the specified marginals and do not extend by this argument to arbitrary quantum side information.

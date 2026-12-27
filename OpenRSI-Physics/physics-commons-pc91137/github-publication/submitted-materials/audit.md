The original input hashes refer to the two reviews before assembly. The one-cap proof is in solution.md with a scope note. The extension is in extension.md. Its verifier has been renamed spatial.py and relative links have been adjusted. SHA256SUMS lists release hashes.

# Independent audit of the contact process limit

27 December 2026 UTC

## Scope

I found no error requiring a change in the theorem or proof. The candidate answers the full joint path question in [issue 10034](https://github.com/OpenRSI-Foundation/physics-commons/issues/10034) for every fixed $\kappa,T>0$ and every fixed finite set of modes. I compared the statement with Zhang and Cui's [fixed proposal](https://github.com/DelicateNorman/contact-memory/blob/c0f9578abc8742d19994f1c24316611bda8dc7a1/proof.md), in particular §§2–7. The earlier work gives covariance and a one-time conditional mean. The present proof needs joint asymptotic normality of the local and orientation innovations, control of the nonlinear remainder, and path tightness. I checked those points separately.

Files audited, with SHA-256 values

```text
proof.md  F78DC4E77D85B607DF3BCF07DBF1005EACD4269A72D435A8F8D58D696709DC84
check.py  DD50D9B41AD2477E206079787D5D0FBDB02C5E903B38806E5B836EE106CB4C51
log.md    E7DFE3051802156EFC9BBA34D129C0EC5A342B0C290DF49D19854DD381E501C5
```

## Avoidance and high harmonics

The top eigenvalue estimate in §2 works unchanged for a union of as many as four caps. The gap from the rest is at least $1-4h^2-e^{-2\kappa h}$, positive and of order $h$. The normalized eigenvector has nonconstant part of squared norm $O(h^2)$ by the addition formula and the square summability of the inverse eigenvalues. Thus the error from replacing avoidance by $\rho_K^i$ is uniformly $O(h^2)$ even at early times. With $M\le4h^2$, the error in the once-substituted eigenvalue is $O(M^2(D/h)hD+M^2u_K/h^2)$, and the logarithm costs another $O(h^4)$. Multiplying by $i=O(h^{-2})$ gives $O(h^2D^2)$ from these terms.

In (5) the disjoint pairs admit the expansion with the $2i$ cross term, as the two one-cap terms cancel. Its pointwise size is $O(hD)$, so the second order exponential error is $O(h^2D^2)$. Intersecting caps allow a bounded error, and for each center their partners occupy measure at most $4h^2$. Both row and column integrals of the absolute error are $O(h^2D^2)$. This gives an operator norm bound uniform over all harmonics, avoiding any frequency growth from pointwise eigenfunction norms. The remaining nonconstant coefficient is bounded above by $2im^2/(e^{\kappa h\lambda_j}-1)\le C h/\lambda_j$. This proves the needed uniform version of (5).

## Conditioning and recent contacts

The one-cap eigenvector is a function of relative position by rotation symmetry and simplicity. The normalization $\int a_y=1$ is consistent with the eigenvalue equation. Before subtracting its conditional mean, the new martingale value at a proposed position $x$ equals
$$
 \rho^{-1}\left[\langle g,F_{i-1}\rangle
      -m(RK+K)(gF_{i-1})(x)\right].
$$
This proves the negative sign and the factor in (8). The identity uses the previous field, hence the function evaluated at $X_i$ is predictable as a function of position. For $g=1$ the initial martingale equals one, since $K1$ is constant and $R$ kills constants.

I checked (9) without treating the deleted contacts as independent. For each term of their majorant the point $X_i$ conditional on $X_a$ has a density bounded by $C(1+((i-a)h)^{-1})$. Each positive operator used in the short return estimate has bounded integral mass on a cap, of order $m$. Summing over the deleted contacts gives $C m(b+h^{-1}\log(2b))=O(hD)$. This calculation uses a separate conditional expectation for each summand. The remaining normalization error is deterministic of order $h$. Thus the short return field sampled at $X_i$ has first moment $O(\sqrt h D)$ and uniform maximum $O(D)$, giving second moment $O(\sqrt h D^2)$. Passing to the innovation can only reduce the second moment. The long return field has Lipschitz norm at most $Ch^{-1/4}$ by the stated gradient sum. Comparing it at $X_i$ and $X_{i-1}$ costs $O(\sqrt h)$ in squared mean, since the mean square geodesic step is $O(h)$. These errors vanish uniformly in $i$.

For the older field, $b$ transitions leave a uniformly bounded density, which suffices for the expectation comparison (10). The early case $l=0$ works by the deterministic initial field and stationarity. Integrating the nonnegative conditional variance in the comparison gives (11) by Parseval. This controls dependence on the observation location throughout the proof.

## Predictable covariances and the martingale limit

For (12), the two tangent-plane points have the uniform disk separation density $2xL(x)$. Their cap overlap contributes the factor $e^{t_l L(x)}$ after normalization by $\rho^{-2l}$. The total mass of the density is one, giving the subtraction of one in $H'$. This respects the fixed number of observations.

For (13), distance greater than eight cap radii suffices to ensure that the two unions in the four-cap estimate do not overlap. The leading exponent then splits, with error $O(hD)$. At closer points the area of the exceptional set in one variable is $O(h^2)$. Integrating it against one measure with density at most $C h^{-3/2}$ and the other with bounded variation costs $O(\sqrt h)$. This covers the signed orientation measure too, since its mass is zero, the one-step displacement bound controls its total variation by Cauchy–Schwarz, and $(1-p_j^2)^{-1/2}=O_j(h^{-1/2})$. For a fixed candidate location the estimate is uniform, so (10) can be applied to the squared error before evaluating at the random location. This order of operations is important.

The orientation bracket has the specified mean from orthonormality. Its Riemann sum fluctuations have variance $O(h)$ from summing the covariance decay $e^{-2\kappa hk}$ with the prefactor $h^4$ over $O(h^{-2})$ times. A finite time mesh and the uniform $Ch^2$ bound per conditional variance give uniform convergence in probability. For the other brackets the absolute errors after averaging over all times vanish in $L^1$ by (9), (12) and (13).

The characteristic-function calculation in §4 only needs deterministic limits for the cumulative predictable variances of linear combinations with deterministic step weights. Indeed $\exp(i\sum d_i+\sum v_i/2)$ has uniformly bounded modulus and its expected telescoping error is $O(\sum(\sqrt h v_i+v_i^2))=o(1)$ using the deterministic variance bounds. This implies the joint Gaussian finite-dimensional laws with zero mixed covariances. For a time block of length $s$ the mixed cubic term in the fourth-moment recursion costs at most $C\sqrt h\,s^{3/2}\le C(s^2+hs)$, and the other terms are bounded by $C(s^2+hs)$ as well. The block maximal argument also controls increments crossing one mesh boundary by summing the two neighboring oscillations. Linear interpolation preserves the bound. The realized square variations in (14) follow by the fourth-moment estimate and Doob's inequality. This identifies an independent Brownian local component with deterministic clock $H$.

## Quadratic component and uniform tails

The orientation telescoping formula leaves a boundary term of order $\sqrt h$ in the normalization of (15). For $g=\phi_j$, the initial and terminal corrections to the survivor coefficient cost $O(\sqrt h D)$ after division by $\sqrt h$. The scaled local martingale then has variance $O(h)$, and the return term with the older centered field is bounded by (16). For each fixed harmonic the product test $g\phi_k$ in (6) is bounded. Beyond a degree cutoff the right-hand side of (16) is bounded by the largest remaining inverse eigenvalue times a uniform Parseval bound. The resulting coefficient of $S_{i,j}$ is $-\sqrt{2/(\kappa\lambda_j)}$ in the limit. Multiplication by the second negative factor in the return innovation produces $2S_{i-1,j}/(\kappa\lambda_j)$ as the predictable coefficient. The conditional variance bound $O_j(h^2)$ and maximal $L^2$ convergence in (15) justify this replacement simultaneously over all partial sums at fixed cutoff.

For (18) the order of limits is essential. Remove recent contacts first at fixed cutoff. Their full innovation is small by (9), and each subtracted finite-mode coefficient costs $O_a(h)$ before the resolvent factor $O_a(h^{-1})$ and a harmonic innovation of squared mean $O_a(h)$. For the older tail the variance bound is
$$
 C\sum_{\ell(j)>a}\lambda_j^{-2}
 +C hD^2\sum_j e^{-\kappa h\lambda_j}/\lambda_j
 \le C(a+1)^{-2}+C hD^3 .
$$
The factor $h^2/\rho^2$ per step cancels the order of the number of steps and Doob's inequality then applies. The separate endpoint control holds uniformly in space by the addition formula for complete degree groups and $h r_j\le C/\lambda_j$, so the random endpoint creates no extra independence assumption. Subtracting its expectation is legitimate under the maximal bound. The actual ensemble centering and the joint coupling to the observed Brownian modes are both retained.

## Additional checks

I replayed the supplied script before and after the refinement to 100,000 midpoint panels. Its two exact mask tests gave 1,600 and 12,544 transitions. As a separate check I used nine cyclic sites, caps of three consecutive sites and the rational refresh chain $P=(1-q)I+q\Pi$ with $q=3/8$. Here $\rho=1-qm$, $a$ equals $q$ inside the cap and $\rho/(1-m)$ outside, $K$ is $q$ times cap average, and $R$ acts on centered functions by $(1-q)/(q(1-m))$. Direct rational summation over every mask and transition with a nonconstant signed test gave 41,472 checks of the innovation. For unions of up to four distinct caps, direct transition propagation for one through eight observations gave 2,040 checks of the exact avoidance probability $(1-M)(1-qM)^{i-1}$.

I also evaluated the clock by a polynomial moment recursion. For $v=2\arccos(x/2)$,
$$
 \mu_n=2\int_0^2 x L(x)^n\,dx
 =\frac{2}{\pi^n}\sum_{k=0}^n(-1)^k\binom nk I_{k+1,n-k},
 \qquad I_{p,m}=\int_0^\pi v^m\sin^p v\,dv.
$$
Twice integrating by parts gives
$$
 \begin{aligned}
 I_{0,m}&=\pi^{m+1}/(m+1),\\
 I_{1,m}&=\pi^m+\mathbf1_{m=0}-m(m-1)I_{1,m-2},\\
 I_{p,m}&=(p-1)I_{p-2,m}/p-m(m-1)I_{p,m-2}/p^2\quad(p\ge2),
 \end{aligned}
$$
with vanishing terms omitted. Thus $\mu_1=1$ and $\mu_2=1-16/(3\pi^2)$. I evaluated $\sum_{n=2}^{36}\mu_n t^n/n!$ using 384-bit Arb arithmetic. The omitted terms at $0\le t\le2$ are bounded by $4t^{37}/(37!(1-t/38))$. This gives $H(1)=0.282426194787974888786631893002\ldots$ and $H(2)=1.431516403626793686199854031\ldots$. The refined displayed midpoint values agree at the eight reported decimal places. These finite and scalar checks test constants and signs. The convergence of processes rests on the estimates above.

# Independent review of spatial first-contact fluctuations

27 December 2026 UTC. I found no required mathematical correction in the extension. This report concerns the spatial theorem, the critical two-time energy and the weight conditions. The original finite-mode total-charge assertion has an earlier public claim.

| File | SHA-256 |
|---|---|
| extension.md | D2D91B15C02FEC2E14FB64FE468C88EDF4CB8C4494F1A939E7DFA2CAC53365FE |
| spatial.py | 16BCC01C112C60C81D676D0023F7BD215D919D95D5DFCDC0CF8F53442F23D2DD |
| comparison.md | C98B9514B9253DC8F8EA07D319D41FD29C22427A5BBB44F574B841ED82D9E5A9 |
| Accompanying one-cap proof | F78DC4E77D85B607DF3BCF07DBF1005EACD4269A72D435A8F8D58D696709DC84 |
| Earlier submission, local prior-proof.md | 295F729B6EA10ECA1C715A072488DC87CA7A3A7EE67C8997B85E77C8A09DECA4 |

## Scope and prior theorem

[Qian's issue 10628](https://github.com/OpenRSI-Foundation/physics-commons/issues/10628), created at 10:24:32 UTC, claims an affirmative answer to [issue 10034](https://github.com/OpenRSI-Foundation/physics-commons/issues/10034). I compared the local source with the [pinned proof](https://github.com/QingyunQian/OpenProblemHunter/blob/2f2fd86a0628fc6c649a08612524cdae392d3495/problems/PC-91137-rotational-contact-charging/proof.md), Git blob e52f68e66fc95ae7eddfb79ce4d94a0b0bb7d012. Their text agrees after normalizing line endings and trimming exterior whitespace. Theorem 1 treats the total charge and finitely many orientation coordinates. The decomposition in §3 uses spatial harmonics, while the degreewise centering of the squared martingales in §5 uses a deterministic sum over a whole eigenspace. Proposition 6.2 and §7 give the joint scalar conclusion.

Taking the spatial test $g=1$ in the extension recovers that result. For general tests the mixed coefficients in (33) couple distinct degrees. For example the zonal polynomial product $x_3^2(3x_3^2-1)$ has nonzero integral $4/15$. The scalar theorem alone leaves these terms undetermined. The two-time critical defect (22) survives at frequencies escaping every fixed projection. This comparison addresses the scope of the earlier result, without certifying that entire proof or establishing exhaustive novelty.

## Martingale and spatial estimates

I checked §§1–5 of the one-cap proof as used here. In particular, $1-\rho=O(h^2)$, the nonconstant spectral gap of $P$ is comparable to $h$, and (3) with the squared projection error yields both normalizing estimates in §2 of the extension.

1. **Equation (24).** For $f_a=g(F_{a-1}-1)$ the increment of $M/h$ from the one-cap proof is $-(h/\rho)\mathcal D_a(I+R)K(g+f_a)$. Moving the two endpoint terms of (7) to the other side contributes $hRK(gF_i)(X_i)-hRK g(X_0)$. The occupation identity contributes the opposite endpoint signs for $hR_0g$. This gives all three boundary terms and $J$ as printed. On positive degree, $(1+r_j)/\rho=1/(\rho-p_j)$, giving $(RK-R_0)_j=-p_jJ_j$. The innovation variance of $Jg$ at a normalized degree block is $(1-p_j^2)J_j^2$ after spatial integration, so it is uniformly bounded and vanishes at fixed degree. The endpoint with the survivor uses the square-summability of the row of $hRK$ beyond a fixed cutoff. For the finitely many retained modes and fixed $g$, products of harmonics have finite degree. The estimate (25) for the constant component follows from the same martingale at $g=1$, since $RK1=0$ and the constant innovation vanishes. Its proof uses the single-time bound (27), which is independent of (25). There is no circular dependence.
2. **Equations (27)–(28).** For intersecting caps in (5) the exceptional area is bounded by $4h^2$ in either variable at fixed other point. For disjoint caps, subtracting both one-point means adds a uniformly $O(h^2)$ kernel error. The remaining principal operator $2im^2\mathcal C R_0\mathcal C$ annihilates constants. The row and column bounds on the error therefore apply to an arbitrary $L^2$ test. Removal of the last $\lceil1/h\rceil$ steps in a vector innovation works with the same scalar majorant. For short returns the bounded density estimate with conditional lag gives a second moment $O(\sqrt h\,d_h^2)$, and for long returns the Hilbert norm of the gradient is $O(h^{-1/4})$, giving $O(\sqrt h)$ by the next displacement. For a finite projection at fixed cutoff the discarded coefficients are $O_b(h)$ in norm, leaving bounded coefficients after $R$, multiplied by fixed-mode innovations of second moment $O_b(h)$. Thus the old-field substitution works also on the tail for each fixed cutoff.
3. Conditional domination in (10) applies to the nonnegative conditional variance given the older field and the present point. For $g_c\phi_j$, multiplying (27) by the bound $C p_j/(h\lambda_j)$ from (17) gives precisely the double sum and an error bounded by $Ch d_h^2\sum_j p_j/\lambda_j=O(h d_h^3)$. For $|g|\le1$, $\sum_{c,k}|a^c_{jk}|^2\le\int|g|^2\phi_j^2\le1$. Symmetry gives the same estimate after interchanging $j,k$. The arithmetic mean bound in the text then controls the full sum by $\sum_{\ell\ge1}(2\ell+1)/[\ell(\ell+1)]^2=1$. Uniform boundedness over spatial degrees and vanishing of the tail for each fixed test are the two distinct uses. A uniform tail rate over all tests is unnecessary.
4. **Equation (33).** In (31) multiplication by a fixed smooth harmonic preserves the bounded total variation and density bounds on the signed transition measure. The centering error costs $o(1)$ by (12) even for the mixed bracket. Centered covariances at lag $k$ are controlled by $Ce^{-2\kappa hk}$, so the weighted sum with spacing $h^2$ has variance $O(h)$. The local contribution has clock $H$ and the limiting orientation coordinates are independent of it by the deterministic joint Gaussian bracket. The two minus signs from (32) and the return innovation cancel. The integrand error is predictable and its squared maximum tends to zero in expectation. Multiplication by the conditional variance bound $Ch^2$ and summation preserve this convergence. In the partition proof, the left endpoint is always chosen before the integrated step. This selects the Itô integral. For indices $j,k,j',k'$,
$$
 \mathbb E\left(\int_0^T B_k\,dB_j\int_0^T B_{k'}\,dB_{j'}\right)
 =\frac{T^2}{2}\,\mathbf1_{j=j'}\mathbf1_{k=k'}.
$$
Thus the one-sided cutoff and symmetric cutoff yield the same series by (28). The product rule for the symmetric one gives exactly half of the centered square, including the diagonal subtraction. The first-order limit has the negative sign for $U_h$ in (20).

## Critical two-time energy and necessity

* **(35).** The degree factor $2\ell+1$ times $(\ell+1/2)^{-1}$ is two. With $q=e^{-2hR}$ the regularized sum is $2\sqrt q/\sqrt{(1-q)^2+qd^2}$. This yields the claimed kernel with $4\sinh^2(hR)$. The singular term $2/d$ is integrable in the conditional radial measure $(d/2)\,dd$. Its domination handles the Abel limit at the operator level by the row and column bounds. Direct radial integration gives mass $2(1-e^{-hR})$.
* **(37).** For disjoint consecutive time blocks the half-step factors multiply to a full transition at each join. The first and last half steps preserve the stationary constant. Thus the ordered product formula holds even though the different killed operators need not commute. If $\Pi_K$ is the top projection, $\|(I-\Pi_K)1\|_2=O(h)$ by the bound on the eigenvector correction. Hence $\|T_K^n1-\rho_K^n1\|_2\le2\|(I-\Pi_K)1\|_2$, also for a zero-length block. Replacing one block at a time from the right costs $O(h)$ in total. The correction in (3) is $O(h^3d_h)$ per step. Over $O(h^{-2})$ steps it costs $O(hd_h)$. Repeated points, repeated times and partially overlapping caps within a group need no independence assumption.
* **(36).** For two points the integrated union area is $v+t-(v\wedge t)\sigma(C_x\cap C_y)/m$. Multiplication by the exponential normalizers and subtraction of the means therefore give the stated covariance. For two pairs each expanded centered product involves at most four indicators. Under cross separation their forbidden areas add in every time block, giving factorization to error $O(hd_h)$. For the positive measure $h^{-1}K_{h,R}\,d\sigma\,d\sigma$, the two marginals are constant multiples of $\sigma$ with masses bounded by $2R$. Under its square the failure of any one of the four cross separations costs $O_R(h^2)$ by the area of a radius-$4h$ cap. The singularity inside each pair is harmless for this argument. The change $d=2hx$ gives the factor two in $J_R$. The temporally interpolated $\sqrt h U_h$ is bounded in supremum norm and Lipschitz in $L^1$ because one step changes the indicator by at most $h^2$ in $L^1$ and the normalizer by $O_T(h^2)$. Applying the marginal identities in each time gives a deterministic uniform modulus at fixed $R$. This upgrades the pointwise variance estimate to the asserted two-time uniform convergence in probability.
* **(38).** The uniform absolute two-time contribution at each degree is bounded by its squared one-time supremum. By (30) the tail is at most $C(h/(e^{2hR}-1)+1/b)$, which gives (38) without a logarithmic loss. Take $h\to0$ first with $b,R$ fixed, then increase $b,R$. The remainder between the temporary and actual multipliers is $O(\ell^{-3})$, hence negligible in the tail by (34). Finite projections already converge jointly, so the deterministic defect in (22) is joint with (21).
* The projection argument for necessity of $\ell w_\ell\to0$ uses nonincreasing weights only for the lower bound on the intermediate block. At $h=M/n$ its tail beyond $n$ has deterministic cost $O(1/M)$ under $a_{h,1}$. The fixed low modes vanish and $J_1(t)>0$ at every positive time. The first sample already requires the stated trace for $D_h$ and its differentiated variant. For either compensated field a conditional Gaussian Laplace product excludes finite norm when the trace diverges. Finite projection convergence makes this a genuine obstruction to tightness. No boundedness of arbitrary nonmonotone weights is needed for the trace statements.

## Reproduction and additional checks

I ran the adjacent spatial.py with standard Python and assertions enabled. It passed the 1,600 and 12,544 finite-chain tests and all 48 Legendre coefficient tests. I also checked the scaled version of (24) on a separate nine-state cycle with three-site caps, transition $P=(4/9)I+(5/9)\Pi$, and $F$ before a step equal to every possible mask divided by $\rho^2$. The test was $g(j)=j^2-3j-1$. Here $m=1/3$, $\rho=1-5m/9$, $K=(5/9)\mathcal C$ and $R$ on centered functions has multiplier $(4/9)/(\rho-4/9)$. The exact rational comparisons passed on $512\cdot81=41472$ transitions. For four successive decreasing forbidden unions of masses $M_i$, the ordered half-step probability matched $(1-M_1)\prod_{i=2}^4(1-5M_i/9)$ in 729 tests. The latter follows because retaining a previously safe point is automatically safe for a smaller forbidden set.

For a separate check of the limiting energy write $b_n=2\int_0^2 L(x)^n\,dx$. With $x=2\cos(v/2)$,
$$
 b_n=\frac2{\pi^n}\sum_{k=0}^n(-1)^k\binom nk
   \Im\left((2i)^{-k}\sum_{j=0}^k(-1)^j\binom kj J_{n-k,k-2j}\right),
$$
where $J_{m,q}=\int_0^\pi v^m e^{i(q+1/2)v}\,dv$. Integration by parts gives
$$
 i(q+1/2)J_{m,q}=i(-1)^q\pi^m-\mathbf1_{m=0}-mJ_{m-1,q}.
$$
This yields $b_0=4$, $b_1=16/(3\pi)$. I evaluated $\sum_{n=1}^{40} b_n t^n/n!$ with 384-bit Arb complex balls. The tail through $t\le2$ is at most $4t^{41}/(41!(1-t/42))$. I obtained $J_\infty(1/2)=1.003617635986827996\ldots$, $J_\infty(1)=2.408396625528099986\ldots$, and $J_\infty(2)=7.268200087032842752\ldots$. They round to all three displayed eight-place midpoint values. The finite checks concern identities and constants. The probability limits use the analytic estimates above.

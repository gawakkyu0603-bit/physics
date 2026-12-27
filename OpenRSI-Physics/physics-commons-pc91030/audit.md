# Independent AI review and response

The claim is restricted to the integrated asymptotic correction. The earlier integer result and the fixed-parameter gamma formula are explicitly credited.

# Independent AI technical review of the PC-91030 refinement

**Verdict.** I found no blocking error in the asymptotic result. The proof depends on the uniform estimates of Zhang and Cui. It offers a refinement of the asymptotic comparison. It gives no new integer sign or effective cutoff, and relevance to the original threshold question is a separate editorial judgement.

## Scope and existing work

I compared the proposal [#9180](https://github.com/OpenRSI-Foundation/physics-commons/issues/9180), the [Zhang–Cui note](https://github.com/DelicateNorman/sound-crossing/blob/bea5a61683066f17cdbf6ba3a139317cc8c73bfb/proof.md), [#10105](https://github.com/OpenRSI-Foundation/physics-commons/issues/10105), its [proof §1](https://github.com/sultan11th/physics-commons-research/blob/68cef027bbd1e8da42b0e0796687b2e9bf4f659e/pc-91030/proof.md) and selected passages in the public record, including [line 671](https://github.com/sultan11th/physics-commons-research/blob/68cef027bbd1e8da42b0e0796687b2e9bf4f659e/pc-91030/trace/session.md#L671) and line 2239. Both lines state the fixed-momentum gamma formula. The published proof supplies the map, transformed flux and endpoint factor. Its large-d bound with coefficient 7.6 is one-sided. I found no evaluation of the limiting integrated coefficient in those materials. The draft credits these predecessors appropriately. My search establishes no global priority and I did not audit the full integer certificate of #10105.

## Uniformity and endpoint selection

The relevant dependence in Zhang–Cui (14) is a bound on the absolute remainder uniform in the ratio of the two small parameters. If $0<\epsilon+u^2<1$, its logarithm in absolute value is at most $2|\log u|$. Their §§4–5 supply the other two ranges. This justifies the use of dominated convergence after subtraction. The prefactor correction is order $d^{-2}$ in the ratio and order $d^{-1/2}$ in the gap. Neither changes the constant.

I recomputed the two map identities in §2 with SymPy using independent variables $x,w,\mu$, substituting $\lambda=1/(1+\mu)$ and differentiating by $\partial_x+\lambda w(1-w)\partial_w/x$. I divided out $1+b$ and used $b x^{-\lambda}=(1-w)/w$. Both rational residuals simplified to zero. The endpoint coefficient of $Z'$ also checks. Writing $L_y=x y'/y$, I checked $xL_y'+\lambda L_y-L_y^2=2\mu x/(x+\mu)^2$ symbolically, which gives the flux potential.

For fixed $b>0$ the exterior logarithmic normalization gives unit limiting flux at the horizon. Positivity of the transformed solution and flux yields the bound by $z$ in the limit. Since $\nu>0$, reduction of order produces growth faster than $z$ for the second solution. This excludes even a small admixture of that solution. One needs only convergence on compact subsets separated from the left endpoint. This avoids assigning a regular boundary value at zero to a singular limiting equation.

The beta integral has the correct coefficient recurrence. Through the upper half-plane the continued logarithm acquires $+i\pi$. On the positive imaginary axis the weight is bounded by $v^{-1/2}(1-v)^a$ after removing the constant factor. At the ordinary point zero this gives precisely the modulus in (3). The sign argument uses $0<\log 2<2$ and strict inequality for positive $\nu$. Both omitted-tail estimates follow from the stated elementary bounds.

## Numerical cross-check

I inspected the [python-flint callback contract](https://python-flint.readthedocs.io/en/latest/acb.html#flint.acb.integral) and the script. On analytic boxes where $\Re\nu\ge0$, the beta integral bounds $|g|$ by $2|B|$, so each component of $g^2$ is enclosed by the symmetric ball used in the callback. In the other accepted boxes both gamma arguments lie in the open right half-plane. The square root receives the branch flag and division by a ball containing zero cannot supply a spurious finite enclosure.

As an independent diagnostic I used mpmath at 100 decimal digits, substituting $u=e^t$ and using $\nu=(\sqrt{1+2u^2}-1)/2$ directly. Gauss–Legendre integration of $(g^2-1-u^2\log 2)e^{-3t}$ on the intervals with endpoints $-42,-20,-10,-5,0,3,8,15,30,42$, multiplied by $8/(\pi\sqrt2)$, gave approximately $-1.10053920075092644068$. The two omitted tails in this check together cost at most $48e^{-42}/(2\pi\sqrt2)<3.11\cdot10^{-18}$ by the manuscript's inequalities. This is a numerical cross-check. The certified decimal claim relies on the supplied Arb run. I did not rerun python-flint in this independent review.

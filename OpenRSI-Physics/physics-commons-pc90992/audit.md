# Independent technical review of PC-90992

**Assessment.** I found no blocking error in the proposed affirmative solution. The argument covers the deterministic infimum over bounded measurable real controls of finite action, without a common supremum bound. It gives one finite shift for every fixed real offset. Neither existence of optimal controls nor evaluation of the shift is required by [Zhang and Cui's question](https://github.com/OpenRSI-Foundation/physics-commons/issues/8824).

## Dependence on the earlier estimates

I compared the accepted statement and the [proposers' fixed proof](https://github.com/DelicateNorman/two-window-heat/blob/83f175f1277170df2bcf0204f8a673ce00f01f56/proof.md). Sections 2–8 of that proof give the single-window bounded error, the exact separate upper bound by taking a maximum, and a shared upper bound uniform over $H/2\le a^2\le2H$. The uniformity supplies a strict saving at sufficiently negative fixed offsets. The two simultaneous budget restrictions in their Section 9 enter their lower-bound strategy. The strip identity itself uses only agreement of potentials on the cutoff support. The relative gradient inequality in their Section 14 is a spatial identity followed by positivity of the common quadratic form. Both apply under the different budget condition (2) here.

## Checks of the proof

1. **Single-window limit.** The energy dissipation selects a slice with diverging rate and vanishing relative defect. Rescaling by $b^{-1/2}$ gives squared gradient norm tending to $2$ and fourth power integral tending to $2/c$. Translation recovers a nonzero weak limit. If its mass and kinetic integral are $m,k$, the missing quantity in the splitting inequality is $m(2-k)+(1-m)k$. It can vanish only at $m=1,k=2$ when $m>0$. On the return dilation, transport has no translation term and the logarithmic endpoint terms cancel. The normalized contraction turns the pairing deficit into squared norm error at most twice that deficit, uniformly in the extra cost. The subsequent change of horizon loses a factor at most $1+\tau$. This allows the old liminf sequence to bound every sufficiently large target.

2. **Arbitrary competing controls.** Positive-part replacement preserves feasibility. For a saving $\eta$ below $2A_1(H)$, each median half costs strictly less than $A_1(H-\eta/4)$ for large $H$. This leaves a fixed fraction for the strip even when the saving is small. On its complementary terminal side put $s=1-\sigma(x_1-b)\ge0$. The longitudinal squared Gaussian with inverse weight is bounded by $\exp[-(2B-\sigma b-1+s)^2/B+2(1+s)/\sqrt B]$ up to normalization. The integral has uniform exponential decay in $s$ for the first sign and later for both signs once $|b|=O(\log B)$.

3. **Concentration.** The transverse split discards a full quarter of the action from the sum of forward and backward budgets. For the difference field, the source is square integrable for each fixed control and vanishes where the cutoff is nonzero. This justifies the capped-weight test in (7). The cutoff cost is then controlled by the central field independently of the potential supremum. In (5) the opposite tail excess enters with a minus sign. Differentiating $P=e^{-D_{-\sigma}}$ pays for that excess in the relative gradient estimate. The remaining time exponential is $e^{-3t/16}$ before absorbing polynomials. Thus (9) is summable even for arbitrarily uneven instantaneous spending.

4. **Exclusion of a persistent separate contribution.** Using $2+t$ in place of $1+t$ changes the integrated rate by at most $E\log 2$. This gives uniform truncation of the backward data on finitely many early cells. Estimate (12) then forces bounded exterior action about both centers, so their balls must meet. On unit squares far from the median, the normalized half-flow is exponentially small. On the other squares the backward Gaussian estimate supplies the decay. Retaining half its distance exponent makes the sum uniform under translations. Consequently the entire single-half term is negligible. The stronger common pairing (13) follows for both signs with one compact initial datum.

5. **Transfer.** The sum of the two nonnegative trapped defects has bounded integral over a growing logarithmic interval, giving one common cut. The normalized stationary propagators fix their respective limiting shapes. The longitudinal shift cancels unequal inserted costs, and transverse scaling preserves the terminal displacement in rescaled coordinates. Taking the maximum of the physical tails can only reduce the budget relative to their sum. The final Gaussian comparison loses at most the factor $(1+\tau/B')e^{\tau/2}$. Sending the target height to infinity first makes (15) available in both directions between strict offsets. At every other offset the separate bound and the definition of the liminf force equality with $2C_1$.

## Finite checks and scope

I reproduced the recorded algebra checks with CPython 3.14.11. Independently, I tested (5) and the bound on its prefix correction with three cap integrals $(60,42,18)$ and each half-rate integral equal to its cap times $0,1/2,1,3$ or $10^6$. All $5^6\cdot4\cdot2=125{,}000$ choices of rates, split and sign passed in integer arithmetic. The finite tests cover algebra only. This AI-assisted review supplies no proof-assistant certification or stochastic large-deviation result.

---

# PC-90992 — Technical review of the shared-peak transfer

I checked the proposed proof against the deterministic problem and the fixed Zhang–Cui note. I found no fatal gap. This is an analytic review. It does not determine the shift or certify the argument formally.

## Inputs to the transfer

In §1 the linear shrinking and expanding path spends exactly $1/\delta$, while its integrated squared speed is at most $4\rho$. The two endpoint widths agree, so the entropy terms cancel. Positivity on the truncated pairing and contraction then bound the normalized insertion error independently of the prescribed finite cost.

In §§2–4, expanding (5) gives $A-A_{-\sigma}(t,B)+\int_t^B(m_\sigma-E/h)$. The retained exponential in (9) bounds the opposite excess at the fixed integer $S$ because every earlier cell ends by $S$. The local estimate (12) then bounds the early cost outside a sufficiently large fixed ball about each center. This step is needed to improve the one-half signal from a fixed fraction to $o(e^H)$ before using (13).

A useful detail for (7) is that capping the increasing weight can leave a constant at transverse infinity. For each fixed competitor, Duhamel gives
$$
\|u(t)-u^Y(t)\|_2
\le e^{B\|r\|_\infty}\int_0^t\|(r-r^Y)u^Y\|_2\,ds<\infty .
$$
This suffices to start the capped energy argument. The uniform estimate (8) uses only the transition strip and (1).

## Uniformity in the target height

In §5 the sign of the normalization is correct. Half the derivative of $\|G_\sigma\|_2^2$ in **increasing** log time equals the displayed nonnegative dissipation. Both norms have positive lower bounds from (13)–(14). The sum of the two shape excesses thus has bounded integral on a growing interval, giving a common cut. At that cut write $G_{\sigma,n}=a_{\sigma,n}f_{\sigma,n}$, with unit shape converging to $f_\sigma$. The normalized stationary propagator $T_\sigma(l)$ fixes $f_\sigma$ and is contractive. Hence
$$
\sup_{l\ge0}\|(T_\sigma(l)-I)G_{\sigma,n}\|_2
\le 2a_{\sigma,n}\|f_{\sigma,n}-f_\sigma\|_2 .
$$
The terminal perturbation adds at most $C(|b|+1)/\sqrt B$ by Gaussian translation and $\sup_{l\ge0}le^{-l/2}=2/e$. The transverse shift cancels exactly. In (13) the change from $X$ to $x$ costs only $\sqrt S$ in the norm. All these bounds precede the choice of target height.

For either sign the log ratio of the coefficients in (14) is directly
$$
D_0-(B'-B)-\beta l+2d_\sigma^*l+\sigma(b'-b)
=H'-H+\delta .
$$
Thus unequal stationary rates cause no loss. The maximum dominates the two branch trials separately. The Gaussian rescaling loses at most $\log(1+\tau/B')+\tau/2$ in log amplitude by completing the square, and the fixed margin $(1-4\epsilon)/(1-6\epsilon)>1$ absorbs the errors.

For each sufficiently good old member, $D_0\ge0$ for all sufficiently large targets. The target limsup can therefore be taken first, then the old subsequence limit and then $\epsilon\downarrow0$. At strict offsets, (15) in both directions identifies a single intercept. At any remaining offset the independent upper bound gives equality with $2C_1$, and transfer from one strict offset places the shared line above or at that value. This covers the threshold itself.

## Author response

The opening now credits the maximum-of-controls comparison to Section 2 of the prior manuscript as well. Section 3 adds the fixed-control energy justification for the growing weight. The finite checks are algebraic diagnostics. The limit and the quantifiers over offsets use the analytic argument.

# Independent audit of the exponential persistence bound

I reviewed [exponential.md](exponential.md), SHA-256 **1B44FE5D87BA6244FACB4321D146536DED1635947FAC1F86B82DCD0CE55D46F6**, with [strength-cuts.md](strength-cuts.md), §§1–2 and [iterate.md](iterate.md), §2.

**Verdict.** I found no gap in the uniform upper bound $q_k(T)\le C e^{-cT}$ for $\zeta^k\ge4T$. In particular this proves strict positivity of the limiting exponential rate. [Submission #16066](https://github.com/OpenRSI-Foundation/physics-commons/issues/16066) supplies existence of the limits and the stated numerical upper bound on the rate. I treat that numerical bound as a prior result. The proof reviewed here does not imply that the ratio $q(T)e^{\lambda T}$ is bounded away from zero.

## Descent and constants

Iterating the one-sided gate bound and comparing normalized power means yields the upper-direction estimate in (2) with constant one. For the other direction, each tree of intermediate complements has height $D-1$ and uses disjoint pairs of original leaves. Increasing the product by $u$ forces one intermediate above $p+u/4$. Squaring the deviation estimate for a paired leaf costs a factor of two after summation. This gives $c_1=\zeta^{-\alpha}/32$ even at $D=1$.

For the sorted deviations $d_i$, the dyadic rank bound is
$\sum_i d_i^2\le\sum_{l=0}^{2D}2^l d_{2^l}^2$. The last bin can have only one member, which is harmless. The selected prefix length $2^l$ has common guaranteed threshold
$$
 u_l=u\sqrt{c_1R_*^\alpha/((2D+1)2^l)} .
$$
Pigeonholing over the input nodes costs a second factor $2D+1$. Thus (3) permits $c_2=c_1/4$ and $c_D=\zeta^{-D}\sqrt{c_1/(2D+1)}$. The first is independent of $D$, essential for later choosing $D$ large. Thresholds come from a finite deterministic list. At a common time distinct parents have disjoint descendant sets.

## Uniform conditional estimate

Given a full starting configuration, the subtree variables at the evaluation time combine through the same multilinear gate, and disjoint subtrees use independent fresh randomness. The conditional mean is $U$ by the semigroup property and the conditional variance is $V-U^2$. Absence of a warning implies $V-U^2\le\epsilon/2+p\epsilon/4$. The tolerance in the centered exponential moment calculation in the iteration note is used only for the gate increment and variance estimates. The actual root mean is treated separately, so a fixed tolerance is compatible with $\eta$ tending to zero.

Marked vertices are determined by the conditional laws before sampling the future. The budget bound in (7) follows by charging each marked parent to a distinct exceptional child. In the lower-tail calculation write the two intermediate variables as $A,B$. They are conditionally independent, so the mean of their product is the product of their means. The increase of $AB$ over this product is at most $(A-EA)_++(B-EB)_+$. The two intermediate trees have the same disjoint-pair description as above. Pairing and then marking can shift depth by two levels, explaining the weight loss $c_B^{-2}$. For instance it suffices to take $c_3$ strictly below both $c_B$ and $\theta c_B^2/(2\cdot4^r)$ after fixing the tolerance. This excludes exceptional roots of the original and intermediate trees and pays for the smallest threshold $\eta/4$ in (7).

The height floor only costs fixed factors. For $s\ge s_0$ and fixed $D$, the bound $H_0\ge(\nu/2)\log_\zeta s$ holds eventually even at $s=s_0$. The condition on $\chi$ makes $\eta^r(\mathcal D/4^\kappa)^{H_0}$ diverge uniformly. The same holds with height one less. Hence the positive term in (7) and the finite union over the upper and two lower-tail tests are absorbed into (6), with $c_4$ independent of $D$ for sufficiently large $s_0(D)$. No fixed-threshold tail estimate has been applied at a shrinking threshold.

## Event cover and independence

1. The time class is chosen by deterministic entry counts. If there are at most $m$ times, the largest time alone controls the event since every listed entry is required. Otherwise, retaining the largest class gives $J_1\ge J/m$ and $\zeta^j t\le T$ by counting gaps. The prior retained observation is measurable at the next conditioning time. A predictor at a time is a function of that time's state, even when its prediction lag overlaps the next observation.
2. For each fixed subset in (9), condition first at the last retained time's preceding configuration. Flags are already known there. For a required unflagged entry the probability is bounded by (6). Distinct subtrees at that time are conditionally independent. Earlier subset requirements are measurable by the conditioning time. Iteration therefore gives the product estimate without any assumption of unconditional temporal independence.
3. On the all-deviations event, if fewer than half the retained entries are unflagged, at least a quarter satisfy one common alternative in (5). The alternatives may overlap. For the second alternative, total warning weight is at least $c_3 J_1\eta^r/4$. If all type-depth counts fell below the ceiling in (11), the weight would be less than $2c_6 J_1\eta^r\sum_{h\ge0}(1+h)^{-2}$, a contradiction for sufficiently small fixed $c_6$. Duplicate counting of the two warning types only enlarges the latter bound.
4. The union over predetermined warning locations drops any further selection conditions before using association. At times ordered along the stationary chain, each bit is an increasing function of independent uniforms. Both $V$ and $2U-V$ are increasing on these samples. For an event requiring all the selected second-moment warnings, the mean of every selected $U$ conditional on that event is at least $p+\epsilon/8$. Hence the expected fraction above $p+\epsilon/16$ is at least $\epsilon/16$, yielding the claimed positive conditional probability. This gives an unconditional bound by a constant times a union of first-moment events. There is no association claim under extra conditioning.
5. Every descendant list is at one common new depth. All its times are a subset of the retained times with a common backward shift, preserving the span. Their gaps in original units are at least $\zeta^j t\ge\zeta^j(s+t)/2$. The upper lag bound follows from $s+t\le\zeta^d$. In (10) the new lag grows at least as $s^{1+\nu}/(2R_*)$, which absorbs the fixed loss in threshold from (3). In (12) the lag is at least $2s_0^{1-\nu}s^\nu$, so a fixed positive descendant threshold also suffices. Both passages strictly decrease the remaining depth by at least $D$.

## Cost and quantifiers

The ratios needed to absorb (9), the final three-case sum and the first-moment subset counts have positive powers of $s_0$, respectively $\nu(a-1)-1/100$, $1/100-2\chi$ and $1/100+\nu-2\chi$. In (11) the ratio $J_1 4^h/n$ is at most a fixed constant times $(1+h)^2s^{r\chi}R^{2r-\ell}$, so the entropy cost is $O(n\log s)$ even when $J$ is arbitrarily large. The first bound of (12) absorbs this cost because $(s/s_0)^\nu/\log s$ is increasing for $\log s>1/\nu$. Its second bound uses the positive infimum of $\zeta^{(\ell-1)h}/(1+h)^2$. Constants multiplying $R_*^{\alpha-1}/(1+D)^2$ in (10) and (12) are independent of $D$. The possibly large selection costs depending on $D$ are paid only after fixing $D$. All these estimates are uniform in list size and depth, so the induction does not accumulate a prefactor at each step.

At the root the bounded differences are the realized next indicators minus the predictions at the preceding observations. Persistence implies all realized indicators are one. The martingale bound and the final subset union therefore apply without conditioning the predictors on persistence. Fixing $s_0$ sufficiently large makes $b/4\ge s_0^{-\chi}$ and absorbs the subset cost since $\rho s_0=s_0^{1/100}$. Taking $k$ to infinity at fixed $T$ gives the asserted positive rate.

## Diagnostic calculations

I checked the deterministic descent and rank inequalities directly on all 65,536 binary inputs at height two and 1,000 real inputs at each height from one to five (NumPy default generator, seed 91627, first two rows replaced by the constants $p\pm10^{-4}$). No failure occurred. As a separate check of association, I used the 16-state one-gate chain with independent transitions of success probability $p+(x-p)e^{-t/\zeta}$ per starting bit $x$. For $(s,t)$ equal to $(0.2,0.3),(0.25,0.5),(0.7,0.8)$, time separations $0.1,0.8,8$, and thresholds $v=0.001,0.003,\ldots,0.449$, I tested conditioning both sampled states on $V>EV+v$. On all 1,497 nonempty cases both conditional means of $U$ were at least $p+v/2$ within $10^{-14}$. These checks are numerical diagnostics only.

## Fixed constants in §6

I compared the final version with the initial argument and checked the added constants separately. Since $2^{-1/r}=\zeta^{-1}$, the relative error in the increment coefficient is at most $(16\zeta+1)d_* /(b-d_*)<10^{-4}$. Each derivative in distinct arguments of the multiaffine gate has modulus at most one on the unit cube. With $b<0.382$ I obtain $(b+3d_*)^2+11d_*<0.145927$. Using $c_B>0.58$ and $\gamma<0.8$, the cutoff for the small-moment case is below $16.16$, safely below 25. The exponent comparison can be checked over the rationals as $(4c)^{48}\lambda_0^{65}(101/100)^{128}<1$, which I evaluated at approximately $0.81163$. Also $\zeta^{20r\chi}=2^{1/500}<1.01$.

The choices $c_3=\theta/256$, $c_6=c_3/32$ obey both budget restrictions above. Passing from a fraction $c_7$ of entries to a threshold $c_7$ costs precisely the factor $c_7^3$ in the squared sum. I checked the final comparison by multiplying out the integer inequality
$$
 11^{10000}>10\cdot 10^{10000}\cdot10001^2
      \cdot512\cdot(32\cdot10^7)^3\cdot3^{300}\cdot256\cdot32\cdot2000.
$$
This verifies sufficient gain at the stated fixed descent. No explicit numerical lower bound for the final rate follows from this check alone.

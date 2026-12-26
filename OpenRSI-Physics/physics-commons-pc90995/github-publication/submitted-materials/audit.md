# Independent technical review of PC-90995

26 December 2026 UTC · AI-assisted mathematical review and independent rational calculations.

**Assessment.** I found no blocking error in the stated partial results. The separated-spectrum theorem bounds the number of strict minima by $n$ for every positive finite target under (1). The second-target theorem holds for general spacings and $a>0$. The five material-specific certificates bound strict minima by three for every target at $a=1/5$. The unrestricted count in [problem #8955](https://github.com/OpenRSI-Foundation/physics-commons/issues/8955) remains unresolved by these arguments.

I read `solution.md`, `log.md`, `check.py` and `check-output.txt`. The reviewed manuscript has SHA-256 `b8b2f45396f3eb3a4f56cfe86d79b304ff30383f9ba8ffe2117c7477b5812c6d`. The script has SHA-256 `f7227fda95f2ea99e893cb397a9515c6e5fec2a4907eefc76d498728ebf4e82e`.

## Comparison with the proposal

The archived title and body matched the live issue. I checked the [fixed manuscript](https://github.com/DelicateNorman/peakless-fit/blob/ffe00fdcf80f7bbbaabb76045141819f18651ca3/proof.md), the [research log](https://github.com/DelicateNorman/peakless-fit/blob/ffe00fdcf80f7bbbaabb76045141819f18651ca3/log.md) and the five scripts in the [pinned version](https://github.com/DelicateNorman/peakless-fit/tree/ffe00fdcf80f7bbbaabb76045141819f18651ca3).

* Sections 2–4 already establish identification, the cumulative Gram metric and the $s-2$ derivative bound. In particular, §2 guarantees that a minimum away from the true wait has positive error. One can also see this directly. Equality of the two normalized weight vectors at distinct waits $w,y$ would give three or more distinct positive zeros in $x$ of $a(1-K)+e^{-wx}-K e^{-yx}$ with $K=D(w)/D(y)>0$. The real-power sign rule after setting $u=e^{-x}$ permits at most two.
* Sections 5–7 construct equal-strength examples with a selected target and strict endpoint projections. For fixed $n$ all their log gaps grow without bound, so they eventually satisfy (1) and witness sharpness. The draft's estimate covers arbitrary strengths and targets subject to (1), including vanishing endpoint projections.
* Sections 8–9 and [count.py](https://github.com/DelicateNorman/peakless-fit/blob/ffe00fdcf80f7bbbaabb76045141819f18651ca3/count.py) isolate trial roots for one target in the first material. The rejection, quadrature and plotting scripts concern that example. Sections 10–13 and [band.py](https://github.com/DelicateNorman/peakless-fit/blob/ffe00fdcf80f7bbbaabb76045141819f18651ca3/band.py) cover the separate 1% band. I found no counterpart there to the general second-target characterization, the uniform gap argument or the five all-target bounds. This comparison establishes scope relative to those sources only.

## Analytic checks

**Separation and degeneracy.** The off-diagonal row sums on each side are at most $\log 2/L$. Subtracting both from the diagonal leaves at least $(L_j-4\log 2)/L\ge L_j/(2L)$. Every displacement $c_i-b$ has absolute value at least $m/6$ in every coordinate. The factor $Dc_i-N$ is independent of $s_i$, giving $\partial_i H_i\ge m^4/72$ even at cube faces. The product rule gives bounds $6/5,13,140,2100$, within (3).

The slow velocity estimate in a transition needs $v\ge\delta$, which holds whenever a slower mode exists. The final unbounded transition has only faster corrections, with the extra factor $v$ from (4). At the opposite end the first transition has no faster correction. The lower bound for $F'$ stays positive at the finite window edges.

In a gap I recomputed the combination $A'''+2cA''+c^2 A'$. Its fast contribution has multiplier $v(1-c)^2=vr^2$ and its slow contribution has multiplier $r\alpha(c-r)^2$. The mixed terms after division in (5) are bounded by $42r^2+28r^3$. In (6), the pure nonlinear chain terms cost at most $480\rho^2+2400\rho^3$. The terms involving derivatives of the direction, together with the two replacements in the linear term, fit inside the remaining allowance. With $S=v+r^2/v$, both $\rho$ and $(r/v)\rho$ are at most $S$, even when $v/r$ is arbitrarily small. The resulting lower margin for $J''/(\delta S)$ is $10^7/144-11070=525370/9$.

Analyticity and nonconstancy force a local maximum to give a positive-to-negative crossing of the scaled first derivative $F$, including at a flat maximum. Two such crossings force $F'$ to have ordered signs $-,+,-$ at three points. This contradicts convexity of $J$ since $F'=cqJ$ with $cq>0$. Thus each open gap contributes at most one maximum. The windows, including their edges, contribute none.

**Second target.** A horizontal line intersects the strictly unimodal rate function $H$ at most twice, so at least three distinct rates ensure a nonzero velocity. The signs of its cumulative components can only change from positive to negative. The product of two ordered exponential minors in the Gram integral is positive. Consequently the row ratios of $T$ increase with the column index, preserving that sign order even with zeros. The resulting $\xi$ sequence has at most two sign changes.

The diagonal derivative in the target variable is strictly negative. For nonzero $A$ the additional constant term allows at most three roots by sign variation, while equal nonzero endpoint signs force an even count on $y>0$ with multiplicity. This leaves exactly one extra simple root with positive target derivative. For $A=0$ the roots at $0$ and $w$ already attain the upper bound of two. Here $\xi_1=0$ would leave at most one coefficient sign change. The nonzero leading term at infinity and simplicity at zero justify both finite branch-end expansions. At the external ends, positivity of $U,V$ against every interior displacement excludes a finite interior limit. The local sign of $\Phi_y$ rules out a second root near the diagonal at either end. The crossing test uses the sign of $y-\tau(w)$ and therefore includes horizontal crossings. Equal limits at the ends of each branch give balanced crossing counts but no upper bound on the number of turns.

## Elimination and independent computation

Eliminating the **largest** remaining rate sum preserves positivity of all surviving weights, including when multiple pairs share a sum. Differentiation cancels the term involving $R_k'$ in $W_k'$. The last $W$ is a positive constant because the two smallest sums are $0,\lambda_1$ and $\langle c_1-c_0,Y-c_0\rangle>0$. An initial zero inherits the next nonzero sign by integration. Rolle's theorem with multiplicities then gives (8), with the extra derivative zero before the first root when the initial signs agree. Five derivative zeros allow at most three strict minima.

I reran `python -B -X utf8 check.py` under CPython 3.14.11 with assertions enabled. The output matched the saved text after newline normalization. I checked log tails, outward rounding, the monomial endpoint choices for negative coefficients, the two possible signs of uncertain entries and the recursion limit. The two fixed signs apply on the open physical interval. Allowing closed boxes for intermediate signs is conservative.

I independently rebuilt the certificate using unordered pairs, doubled off-diagonal weights and a direct product over all previously eliminated sums. For each target atom $\ell$ I averaged $\langle c_i-c_\ell,c_j-c_\ell\rangle$ in cumulative coordinates with the unscaled matrix $LT$. I multiplied successive differences by $\pi_\ell$. The extra squared norm cancels. I bounded each log cross ratio by reducing it to $2^k u$ with $1\le u\le2$ and expanding $-\log(1-z)$ at $z=1-1/u$ through degree 130. The tail is at most $z^{131}/(131(1-z))$. The same formula at $z=1/2$ encloses $\log 2$. I rounded the metric outwards at $10^{-38}$ and the final coefficients at $10^{-36}$. On each dyadic box I used all four endpoint products per monomial and retained every attainable pair of final sign and variation count under the allowed sign choices.

| Modes | Distinct sums | Terminal boxes | Deepest split | Boxes with upper bound 1 / 3 / 5 |
|---:|---:|---:|---:|---:|
| 3 | 10 | 7 | 6 | 0 / 4 / 3 |
| 4 | 15 | 11 | 8 | 0 / 2 / 9 |
| 5 | 21 | 17 | 6 | 0 / 7 / 10 |
| 6 | 28 | 25 | 8 | 0 / 8 / 17 |
| 7 | 36 | 24 | 9 | 3 / 7 / 14 |

I checked adjacency and total length one for each cover. For the first material I also evaluated the derivative in trial survival at both endpoints of each of the [five published cells](https://github.com/DelicateNorman/peakless-fit/blob/ffe00fdcf80f7bbbaabb76045141819f18651ca3/cells.json), using the same independent metric bounds and target survival $299/300$. In increasing survival order the pairs were $(-,+),(+,-),(-,+),(+,-),(-,+)$. This gives five distinct roots. The upper bound forces simplicity and excludes any others in the open interval. Only this row was checked for attainment of three minima.

This review is a mathematical audit with finite rational checks. It gives no formal proof-assistant verification, experimental inference, priority guarantee or organizer decision.

## Revision record

The first mention of a false minimum now refers expressly to the unique-zero result in Section 2 of the prior note. The rational checks and claims are unchanged.

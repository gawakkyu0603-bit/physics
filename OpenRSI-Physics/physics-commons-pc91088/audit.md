# Independent review of the supporting line and orbit classification

**Finding.** I found no gap in §§1–2 for [PC-091088, issue 9593](https://github.com/OpenRSI-Foundation/physics-commons/issues/9593). In particular, the compactness argument excludes even a single forbidden local pattern anywhere in a maximizing period sufficiently close to the transition. The statement about long visits is conditional on the existence of maximizing periods containing changes.

## Supporting line and prior input

I checked the uses of [Zhang and Cui, fixed version](https://github.com/DelicateNorman/two-colour-coating/blob/036f7e0be7a330dfb708595919bf0e6fab2599e4/proof.tex), pp. 2–9. The four connecting products span the matrix space and have zero charge. Closing and joining therefore preserve the harmonic estimate, with only a bounded length cost. Reversal here reverses the individual slots. The weighted upper estimate on pp. 6–7 has the correct normal-step factors and the minimum of $k\zeta+(\xi/2)e^{-2lk}$ is $\zeta[1+\log(l\xi/\zeta)]/(2l)$. The projection construction on p. 8 gives the matching leading term used in (1).

The two normal points force strictly positive supporting weights. At $\Gamma/l$ the right side of (2) is $(1+h/l)(\Gamma-\Gamma_0)$, so both nonnegative endpoint heights are $O(H)$. In the trial with $m=2k$ the charge is $1/3$, the length is $24k$ pairs, and the gain per pair is $H/3+o(H)$. Since $1/3<\lim d_0<1/2$, an affine excess over $1-2x$ nonnegative at the two endpoints and zero at this interior point vanishes identically. This proves (3) for arbitrary choices of support.

## Why an isolated defect cannot survive

The trace test after each of the four connectors bounds every normalized product uniformly. The supremum norms thus have a common Lipschitz bound and a common positive lower bound on the Euclidean unit circle. A maximizing period has a simple real eigenvalue of modulus one by the strict determinant bound. Its eigenvector gives a two-sided trajectory, possibly changing overall sign after a period. Nonexpansion forces constant norm at every intermediate position.

There is a sign detail behind the use of p. 5. Write $B$ for the two common letters acting after a turn, in their order of action. At each of the four turns, with new and residual indices $k,\bar i$, direct multiplication gives

$$
Bv_k=-v_k,\qquad Bv_{\bar i}=-\big((1-p)g v_k+p v_{\bar i}\big).
$$

Thus the coefficient magnitudes after $m$ steps counting the turn are exactly $g(1-p^{\lceil m/2\rceil})$ and $p^{\lceil m/2\rceil}$. Both remain positive at every finite step. At the turn from 7 the two components have opposite signs after the first common letter, but their contributions align on the second. This rules out cancellation as a way to permit an extra letter.

At the threshold the limiting norm has equal values on each normal pair and the four turns give cyclic inequalities between the pairs. Normalize the common value to one. Convexity then puts this norm below the polygon gauge. On the limiting trajectory the gauge decreases weakly and is bounded below by one. Shifting toward negative infinity realizes its past supremum $M$ as a constant gauge on a second trajectory. In any convex vertex decomposition of the starting point divided by $M$, a loss on any positive-weight vertex would force a strict loss of gauge. A surviving vertex must therefore alternate eventually by the preceding sign check. Powers along that alternating tail converge up to sign to a vertex line. The limiting norm stays one, so the projected component cannot vanish and $M=1$. This forces constant gauge already on the original marked limit.

Marking a suspected defect before taking subsequences retains its letters on the chosen window, regardless of its frequency. Starting a surviving vertex at the left edge of any window gives at most one change. The complete enumeration in action order is

| Kind | Triples |
|---|---|
| Alternating | 010, 030, 101, 121, 131, 212, 303, 313 |
| Changes in successor order | 301, 012, 213, 130 |

The new unordered pair after each change admits just the next listed change. The minimum entries are $1,21,3,0$. All further waiting consists of whole two-letter repetitions. Marking two changes a bounded distance apart, including across a seam, contradicts the same window test. Hence the minimum repetition count diverges uniformly.

## Independent checks and scope

I verified all eight normal actions, four turns and eight predecessor formulas on p. 8 by exact algebra. I reduced powers using $g^2=y(1+d)/(1+2d-d^2)$ and $y^4=d(1+d)/(1-d)$, cleared denominators and tested the coefficient polynomials at more distinct integers than their degrees. A separate outward-rounded interval calculation on 64 equal cells of $[0.540,0.542]$ with mesh $10^{-26}$ gave oriented edge determinants above $0.0406$ for nonincident vertices and $0.0410$ for the 20 disallowed images. It also confirmed $1<b$, $b^2<r$ and the stated transition bracket. I enumerated the triples by branching from all eight vertices and intersecting both allowed-letter sets after a turn.

I checked the interface with the later sections. The entry $21$ from 4 leaves residual vertex 4 upon arrival at 2. The four bases have positive orientation and every first entry letter is disallowed on the corresponding residual vertex. The repetition weights are $e^{-2a}$ at 0 and 2 and $e^{-2b'}$ at 4 and 7. The entries per circuit have length five and charge one. This review covers the dynamics and these interfaces. It gives no independent verdict on the entire later nonattainment argument.

| Reviewed file | SHA-256 |
|---|---|
| 91088.json | dc5cc0cbc6c3330644468f31357ac7d9988dffc2d6e276f51bcb6eb37458b27b |
| prior.tex | 7bc4e627ce9b6b41884a6a12fe110d5bf422087c0dbced0898b67608c9349655 |
| one.md | 054fd389d3f69d87656daac86ed4191b6b382cbfc38b50c83823a7981f4f77fd |
| two.md, interfaces | e24670bc146cca983b35057839e062e5495ce5c3609f5c14a5bc3411d3704249 |

# Independent audit of the periodic comparison in PC-91088

**Assessment.** I found no counterexample or blocking gap in §§1–6 of *Failure of finite-period attainment near the two-colour reflection transition*. Taking the stated results of [Zhang and Cui (ZC), pp. 2–5 and 8](https://github.com/DelicateNorman/two-colour-coating/blob/036f7e0be7a330dfb708595919bf0e6fab2599e4/proof.tex) as inputs, the argument excludes every finite optimal mixture at transcendental contrasts in the selected open intervals. This suffices for a negative answer to [the question](https://github.com/OpenRSI-Foundation/physics-commons/issues/9593). The argument leaves nearby algebraic contrasts open. This is a mathematical review. I did not rerun ZC's polygon certificate.

## Checks and suggested clarifications

1. **Uniformity in §§1–2.** The test charge $1/3$ lies strictly below the limiting $d_0$, which is below $1/2$. An affine difference nonnegative at both endpoints and zero at this interior point vanishes identically. This gives the same limits for every choice of support. A hypothetical bounded gap between changes can be marked even across a period boundary. The limiting trajectory has polygon norm at least one because the limiting norm is at most one on the polygon. Shifting into the past produces a constant polygon norm, and the eventual normal cycle forces that constant to be one. Thus the marked gap contradicts the one-turn description. This step supplies the uniform divergence used later.

2. **Signs in §3.** For clarity, record the following identities directly from the two action tables. In order $0,4,2,7$ use $\sigma=(-1,-1,+1,-1)$ and the sign-corrected $D_i$ of §3. Then
   $$
   D_i u_i=(1-p_i)g v_i+p_i u_i,\qquad
   F_i v_i=\sigma_i\big((1-p_+)g v_++p_+u_+\big).
   $$
   In particular the entry from $4$ is $B_1B_2$ in matrix order. Applying $P_i$ gives $P_i u_i=g v_i$. The normalization divisor is $\sigma_i g$ and $\beta_i=p_+/g$. At threshold the first letter strictly contracts the residual vertex, giving $|1-c_i|<1$. The increasing projective maps contract a common interval, so estimates for the right and left directions hold independently of the number of circuits.

3. **One edit in §4.** For each fixed maximizing word, even powers converge to its leading projection. After multiplication by the edited word the limit has rank at most one, so its absolute trace is at most one by continuity of spectral radius. This gives both inequalities in (7) without any uniform convergence rate for the powers. In (8) the error is relative because $t_iq_i$ stays bounded away from zero and $p_i^{k_i-1}$ tends uniformly to zero. The logarithmic phase uses the current $p$, so there is no error proportional to $k_i$ from replacing $p$ by its threshold value.

4. **Comparing arbitrarily long periods in §5.** The denominator in the trace formula is positive since $TQ=p_i^{k_i}t_iq_i=o(1)$ at every cut. Subtracting the denominator from the numerator gives exactly $(T_1-T_2)(Q_1-Q_2)$. Fix $\rho<1$ above all nearby $p_i$. At corresponding visits both ratios of the $t$ values and both ratios of the $q$ values exceed $\rho$ sufficiently near threshold. A difference of two repetitions therefore violates (9) at the proposed offset cuts. After a difference of one, strict order persists along every finite common string, however small the separation becomes. Alternation also holds across the seam of a common period of the visit lists. Summing over a common multiple of their circuit counts gives equal mean total repetitions $S$. With $k_0,k_2$ fixed, the signed charge is $(1+S-k_0-k_2)/(5+2S)$ for both periods.

5. **Exact balance in §6.** Cyclic rotation can reverse the alternating count, and deleting four equal slots preserves its magnitude. After reduction, each odd high-index run contributes at most one in absolute value to $E$, hence $0<|E|\le m$. To reach degree $m$, all high-index runs must use the lower-left entry. This forces every low-index run to use the upper-right entry. If $o$ runs are odd the absolute leading coefficient is $2^{-o/2}<1$, excluding either Laurent identity. As a finite check I multiplied the slot matrices scaled by $\sqrt2$ using integer Laurent coefficients for every even length from 2 through 16. All 69,804 words with nonzero alternating count among 87,380 words agreed with the predicted degree and coefficient magnitude after undoing the scale.

## Relation to prior results

The projection trace in §5 is the reciprocal of the cross-ratio in [Bochi and Rams, Lemmas 4.2–4.3](https://arxiv.org/pdf/1312.6718#page=15) when defined, taking the two leading lines through $(1,T_i)$ and the transverse lines through $(Q_i,1)$. This precedent merits a citation. Their domination hypothesis fails on the full alphabet here since $C_0^2$ is scalar. The direct projection proof handles the required periodic comparisons. The pair results of [Jenkinson and Pollicott](https://arxiv.org/abs/1501.03419v4) and [Gao, Theorem 1.1](https://arxiv.org/html/2512.07340v2) do not directly give the charge constraint for this four-generator system. ZC excludes fixed libraries. The additional argument here compares all hypothetical maximizing periods at one contrast and one support before invoking exact balance.

## Response

Section 2 gives the signed common continuation. Section 3 now displays the signed entry relations for all four vertices and the normalization of the two coordinates. Section 5 records the uniform ratio margin, the comparison with Bochi and Rams, and the explicit common charge. The conclusion excludes all finite mixtures for the specified transcendental contrasts. The reviews refer to one.md and two.md, the two development sections combined in solution.md. No claim of nonattainment at every nearby contrast is made.

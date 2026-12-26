# PC-90988 · Adversarial review of the proposed upper bound

**Verdict.** I found no counterexample or missing mathematical hypothesis in the proof of $p\le N$ for every periodic configuration orbit. This improves the upper bound for odd rings. The stronger prior bound $p<N$ remains available for even rings. The resulting interval $1/2\le\Lambda\le1$ leaves the exact question open. This is an independent AI-assisted mathematical and computational check, with no claim of formal verification or external peer review.

## What was compared

The statement in [proposal #8880](https://github.com/OpenRSI-Foundation/physics-commons/issues/8880) matched the archived text. The [decision](https://github.com/OpenRSI-Foundation/physics-commons/issues/8880#issuecomment-8100318773) accepts the problem into Physics Commons. I compared the extracted text with all eleven rendered pages of [Zhang and Cui's research note](https://github.com/DelicateNorman/reciprocal-hysteron-rings/blob/53fa522efdf3fe9889990e1a6f67d3a1b1ffbd36/proof.pdf). Its Git blob matched the pinned file.

The common schedule, alternating complement, odd double cover, common velocity, denominator divisibility and inverse-shift ordering are on pp. 3–5. The cell construction and argument for visible least period $2m$ from saturation are on pp. 6–9. The extra hypotheses on p. 10 are unnecessary here. **Priority detail.** The proposers already prefer the same site when tracing predecessors in [their winding code](https://github.com/DelicateNorman/reciprocal-hysteron-rings/blob/53fa522efdf3fe9889990e1a6f67d3a1b1ffbd36/winding.py#L25-L36). Credit that choice explicitly. The work beyond the cited argument uses what a jump implies for the two inputs, counts first passages, rules out two turns in the numerator on the odd cover and translates a delay bound into a speed bound.

On 27 December 2026 JST, searches for “PC-90988” in issue titles, bodies and comments in the Physics Commons repository returned only the proposal. The two comments acknowledged and accepted it. A broader search for “hysteron” in titles and bodies also returned [#3254](https://github.com/OpenRSI-Foundation/physics-commons/issues/3254) and [#4367](https://github.com/OpenRSI-Foundation/physics-commons/issues/4367) on other problems. Web queries for the note title, problem number and reciprocal hysteron ring periods disclosed no matching improvement. This limited check cannot establish global priority.

## Attempts to break the proof

### Layers, signs and hidden predecessors

Use $t$ for the layer just executed, and $t-1$ for its input. At the first layer of a half, read the input physical bits in the **new** sweep coordinates. Within that half, an inactive threshold cannot decrease. Each possible negative value appears in the list, with duplicate pairs collapsed. A site that fires at layer value $\theta$ must therefore have current threshold exactly $\theta$. At a different physical site, an inactive threshold equal to $\theta$ is forbidden. On the double cover the two centers for the same physical site are separated by $N\ge3$, including in the smallest odd case.

In sweep coordinates each bit can only move from zero to one. An opposite discrepancy cannot reverse sign at one update. Equal ones cannot become unequal. Retaining the same predecessor whenever possible therefore forces both center inputs to be zero at every jump. Exactly one comparison trajectory fires. Its threshold is strictly smaller, so some neighbor is zero there and one on the other trajectory. The alternating complement gives that neighbor the required sign. If both neighbors qualify, either works. In particular **at every rightward record** this pattern holds at the left neighbor used by the path.

### Distinct paths, time shifts and integer ordering

A phase collision propagates to a return-state collision. Comparability propagates to a cyclic chain, forcing equality. Both signs thus exist for every admissible shift. The finite predecessor graph supplies a closed path for each sign after any consistent tie choices. Opposite signs with different shifts still disagree on the unshifted bit at a meeting. Independent centers exclude adjacent swaps. Bounded separation between spatial translates then forces common velocity even for two paths of the same sign, by comparison with an opposite path.

For a plus path and its own $kW$ translate the shared bit would have opposite values at a meeting modulo $M$. Increments are periodic, so the mean displacement over $kW$ layers is $kaM/b$. If $p\nmid b$, choose a path specifically for $k=b$. Its displacement cannot meet or cross $aM$, contradicting the mean. Hence $p\mid b$. This also excludes zero velocity for $p>1$. A reflection about site zero preserves parity if the orientation needs reversal.

For $ka=1+qb$, consecutive lifted paths are strictly ordered by nonmeeting and mean separation $M/b$. This requires no disjointness assumption for nonconsecutive translates modulo $M$. Passing to running maxima preserves a gap of at least one. The uniform error estimate follows by writing $f(t)=vt+E(t)$ with $v=aM/(bW)>0$ and bounded periodic $E$. The same bounds on $E$ apply after taking the maximum over all earlier times, using the present value for the lower estimate. Integer spacing implies $b\le M$.

### Multiple arrivals and saturation of the passage count

Set $J_i(t)=\min\{j:R_j(t)\ge i\}$. Each passage lowers $J_i$ by exactly one. Two simultaneous passages into the same integer site would tie the running maxima. Thus consecutive passages there are by paths $j+1,j$. In a single half the shared physical trajectory must stay zero at the center until the later event. At the earlier arrival it consequently has left input one. Its role switches between the two comparisons, so at the later arrival it fires with left input zero. This would decrease the left bit within the half. Repeated trajectory labels modulo $p$, including $p=2$, leave this contradiction intact.

There is an exact count without any limit interchange. Let $T$ be a closed path period in layers, $D$ its displacement and $r=aT/W$. Then
$$
 f_{j+r}(t)=f_j(t+T),\qquad R_{j+r}(t)=R_j(t+T),\qquad
 J_i(t+T)=J_i(t)-r .
$$
Indeed $rkW=(1+qb)T$ and $qbD=rqM$. Each column receives exactly $aT/W$ passages in $2T/W$ halves. A numerator of two would fill every half of every integer column, including both copies of each physical site.

### Ascent and descent on the odd cover

Within such a filled half, adjacent passage times differ by the cross-site rule. If $\tau_i<\tau_{i+1}$, a path ahead has already reached $i+1$ by $\tau_i$, and a path behind would need a second passage through $i$. The same path must make both passages. At the first event its right neighbor is still zero on both trajectories, and its firing trajectory has left input zero. Thus $\tau_i=c_i$.

If $\tau_i>\tau_{i+1}$, the path reaching $i+1$ began the half with maximum exactly $i$. Every path between it and the one later reaching $i$ would have to move from below $i$ to above $i$ in that half. Uniqueness forbids this. The shared trajectory has zero at $i$ before the earlier event, so it fires at $i+1$. It fires again at $i$ since both parity and comparison role reverse. Its input at $i-1$ is zero at this later event and hence at the earlier one. Immediately before the earlier event its two neighbors of $i$ are therefore zero. Inactivity and distinct thresholds force $c_i>\tau_{i+1}\ge c_{i+1}$.

Descents require the second trajectory to fire at $i$, fixing one parity in this half. A descent exists because the finite alphabet of times forbids an infinite strict ascent. At $i+N$ parity reverses and offsets repeat. An ascent there forces $\tau_{i+N}=c_i$. An ascent also at $i+N+1$ would give the smaller $c_{i+1}$ as its time, impossible. The descent thus propagates by $N+1$, advancing one physical site each time and forcing a strict cycle of offset inequalities. This argument never equates the two copies' passage times.

### Delay, backtracking and the observed period

With $k=1$, $f(t+W)>f(t)$ implies $n_i<n_{i+1}\le n_i+W$ by unit steps, even after backtracking. At the input of the later event and the output at $n_i+W$, use the same half's coordinates when $h_i=2$. If $e_i=1$, that output at $i$ is zero by the shifted comparison, whereas the earlier input there must be one because $e_{i+1}=0$. This violates monotonicity. The argument also works if the later event opens the half. The possible transitions are

| Half-index gap | Allowed $(e_i,e_{i+1})$ |
|---|---|
| 0 | $(0,1)$ or $(1,0)$ |
| 1 | $(0,0)$ or $(1,1)$ |
| 2 | $(0,1)$ |

Hence $\sum_{j=i}^{i+L-1}h_j\le L+1$. Half indices differ from layer times divided by $W/2$ by less than one. Since $f(n_i)=i$ and $f(t)=vt+O(1)$, the elapsed layers per site tend to $1/v\le W/2$. Thus $M/b\ge2$ once $a=1$. This gives $p\le N$ on the odd cover. The case $p=1$ is immediate. The saturated trajectory eventually lies on an orbit of this kind, and its upper-reversal count period divides the configuration period. Equality of these two periods is unnecessary.

## Replay and a missing branch in the eight examples

I reran the supplied checker with assertions enabled on CPython 3.14.11. All eight output lines matched. A separate replay recalculated the minimum over every eligible site at each flip, detected periodicity by the first repeated lower state, and minimized the observed count over the resulting cycle. The periods were $2,4,6,8,14,16,30,48$ for $N=5,9,13,17,29,33,61,97$. I also checked all 62 ordered lists of one through five cells of lengths four and five from saturation. Five reached a fixed point. The other 57 comprised 26 even and 31 odd rings. For each of these I traced both signs for every nontrivial shift from the first marked site at phase zero, trying both neighbor orders after same-site preference. All 1,204 traces passed common-velocity and divisibility checks within each ring. I tested the delay inequality for the one-cycle shifts.

The original eight examples have no $h=2$ event. A targeted variation exercises the branch. Use the two-cell instance $m=2$ and change only the nominal falling offset of the **third site of the four-site cell** from $-48$ to $-18$ before the usual integer conversion. This change exceeds the robustness margin in the note and was checked directly. The scale is 40, and the distinct nonzero residues of the offsets still ensure genericity. Both the independent replay and an in-memory variant of the companion checker give $N=9$, $p=4$, count period four, winding $1/4$ and gap frequencies $(11,6,1)$ over 18 passages. The counts begin $9,8,7,8,9$.

With the checker's zero-based post-event indexing, start layer zero at the first scheduled event of the second rise. Each half has 33 layers. At layers 190 and 238 modulo 264 the plus path makes successive records at physical sites 2 and 3, counted from zero. The half indices are 5 and 7. The second trajectory fires at the first passage and the first trajectory at the next, giving $(e_i,e_{i+1})=(0,1)$ as required. These finite checks do not establish any universal exclusion, in particular the contradiction for a hypothetical numerator of two.


## Revision record

The main text now credits winding.py for the self-first predecessor convention and states the stricter even-ring bound. The new use of this convention concerns fresh switches and first-passage counts.

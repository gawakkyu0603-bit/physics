# Adversarial review of the two string obstructions

**Verdict, 27 December 2026.** I find the argument for $\liminf K m_{\rm emb}(K)\ge12$ and the two conditional $K^{-1/2}$ lower bounds valid. I found no necessary correction. The result is **partial** for [PC-91114](https://github.com/OpenRSI-Foundation/physics-commons/issues/9754). The unrestricted question still allows both waves to make many large excursions. The coefficient 12 concerns a lower estimate of order $1/K$.

I compared the stored statement with the live issue, read its two intake and acceptance comments, and reviewed the complete [pinned manuscript of Zhang and Cui](https://github.com/DelicateNorman/string-peak-speed/blob/6888452a514317e0879c50b3eb8cac42ff002de3/proof.tex). Its pages 2–3 give the chord criterion and frame, pages 5–6 the four-passage exclusion and the coefficient 8, and pages 6–8 the upper construction and a more specialized obstruction. I evaluated the proposed proof with access to its claimed conclusions. The following checks address where a loss of uniformity or an unwarranted restriction on the waves could invalidate it.

## 1. Admissibility, localization and the use of embedding

For points at spatial parameters $\sigma_0\pm h/2$, twice their position difference is $P_h(t+\sigma_0)-Q_h(t-\sigma_0)$. The two centers range independently since one can solve for $t$ and $\sigma_0$ on real lifts. Thus any one simultaneous equality with $0<h<1$ contradicts spatial injectivity. No linking assumption or injectivity of the individual primitives is needed. A reversal of a tangent's argument just maps integration arcs to reflected arcs of the same length.

The estimates used in the proof are uniform. For instance, testing the top covariance eigenvalue equation and using the mean gives $|q_X|\le6m$. Orthogonalization costs at most $(6m+18m)/\sqrt{1-(18m)^2}$ in the bound for $|p_Y|$, below $30m$ for small $m$. At a zero of $f$ orient $Z$ toward $p$ to infer $q_Z\le(1+30)m/\sqrt{1-900m^2}$. A zero of $g$ then has $q_Z<0$ close to $-1$ and gives the opposite wave's bound. With $z=p_Z$ and $w=-q_Z$, each negative part has mass at most $40m$ and each positive part has the same mass. The inequality $1-|p_X|\le|p_Y|+|p_Z|$ suffices for the claimed $110m$ bound. The two connected mean-zero sphere images would each span dimension at least two, so $m=0$ is impossible.

At $|f|\le1/4$ the unit-length constraint and the negative floor imply $z>0.9$ eventually. The Lipschitz estimate gives $z\ge1/2$ through distance $1/(4K)$ on either side. A full window has integral at least $1/(4K)$, whence $1/K\le160m$. A one-sided window has integral at least $1/(8K)$. The same checks apply to $g,w$.

An explicit intermediate scale illustrates the order of limits. After the finite subsequence selections let $L_i$ be all scales known to have $L_i/m\to\infty$, and take

$$
e=m\sqrt{\min\{m^{-1},(Km^2)^{-1},L_1/m,\ldots,L_r/m\}} .
$$

Then $1/K=O(m)=o(e)$, $e=o(1)$, $e=o(L_i)$ and $Kme=o(1)$. At the short length face a horizontal equality forces a point of small $|f|$ by the integral mean-value theorem. Even at an arc endpoint there is room on one side for the required window. The net gain is at least $1/(8K)-80me$. Complementation reverses both horizontal equalities and the vertical sign. This localization does not require monotone spherical motion.

For the box argument, put $S$ equal to the sum of the two squared horizontal differences. On the initial face $D>0$ on $S=0$, so on its compact subset $D\le0$ the minimum of $S$ is positive whenever that subset is nonempty. Thus $D+MS>0$ on the entire face for large $M$. The same argument with $-MS$ works on the final face. Interpolate the coefficient between the two faces. The resulting continuous map satisfies the [Poincaré–Miranda face conditions](https://doi.org/10.1515/ans-2013-0112), and any simultaneous zero still has $S=0$ and $D=0$. Position intervals varying with $h$ can be parametrized linearly before applying the theorem.

## 2. Four-switch exceptions

An $O(m)$ error in a sign model controls every horizontal arc integral at that scale. It does **not** bound a vertical integral to order $o(1/K)$. The proof uses the sign models only in the horizontal equations and to locate actual zeros. The vertical estimates use the one-sided floor, zero total integral and actual positive windows.

- **Collapsing runs and ties.** A run of length $a=O(m)$ can be deleted and the new long run shortened by $a$ to rebalance. Replacing $b,d$ by quarters when $1/4-b=O(m)$ also changes only $O(m)$ total length. When $1/4-a=O(m)$ both short lengths are that close to a quarter. The finitely many ratios to $m$ can be selected in the extended half-line before choosing $e$. This includes parameters that tend to zero arbitrarily slowly compared with $m$.
- **Dominant minimum.** In order $+c,-b,+a,-d$ the lowest interior valley of the primitive is $c-b$. Unless all quarters were selected, this exceeds $e$ by an unbounded factor. Together with the slopes on the first and last runs this proves the opposite faces in (5) for every $e\le h\le1-e$. The two-switch primitive has the same property.
- **A centered turn.** With center offsets $\pm e/4$ the endpoints stay on the two prescribed adjacent runs through length $2(R-e)$. The horizontal margins are $e/2$ before the $O(m)$ errors. At the final face each interval fits in the radius $R-e/2$ enclosing arc, leaving length $e$ in that arc. Removing length $e$ can increase the corresponding vertical integral by at most $40me$. For a fixed tiling the uncovered length after shrinkage is the number of arcs times $e$. The total enclosing integral is bounded above by the negative of any captured positive window plus $40m$ times the uncovered length. An omitted model turn gives an actual zero within $e/4$, since otherwise one side alone costs at least $e/4$ in $L^1$ error. The full window fits since $1/K=o(e)$.
- **Separated short lengths.** For $h=1/2-2e$ and $1/4-b\gg e$ the model with left endpoint $s$ has only two relevant zeros. Same-sign endpoints can enclose zero or two turns. Enclosing all four would put the complementary length $1-h>1/2$ in one run, which is impossible. The resulting absolute integral is $h$ or $|h-2L|$ for a whole intervening run of length $L$, at least $\min(h,2(1/4-b)-2e)$. With opposite endpoint signs either the arc or its complement crosses just one turn. Its halves must agree to $O(m)$, requiring incident lengths at least $1/4-e-O(m)$. Only $c,d$ qualify. Thus its left endpoint is within $O(m)$ of $(1-h)/2$ or $1-h/2$, with the candidates on different sides of $1-h$. This also handles endpoints exactly at a switch by continuity. The two enclosing arcs cover up to gaps of total length $2e$ and one has vertical integral at most $O(me)$. There is no need to continue an individual horizontal root as $h$ varies.
- **One exact short quarter.** The second wave's radii $a,1/4-a,1/4$ tile its circle in the order displayed in the candidate proof. Its two copies match, with multiplicities, one four-arc tiling and one two-arc tiling of the first wave. Equal radii give equal final lengths. At least one actual turn window is left out after shrinking. Summing before selecting a pair gives a strictly negative integral of order $1/K$ for at least one pair, uniformly after paying $O(me)$ for the two position offsets. This argument remains valid when $a=1/8$, where the first two radii coincide.

## 3. Six passages and the infimum

If six alternating visits occur, the distance from a zero to either bordering level is at least $\arcsin(\rho)/K$ by geodesic distance on the sphere. The six windows have disjoint interiors even for nonmonotone paths. At each selected zero, $p$ and the same fixed $E=-q(v_0)$ satisfy $|p-E|=O(m)$, where $g(v_0)=0$. Hence the integral of $p\cdot E+m$ on each window is at least $(2\rho-O(m))/K$. Outside the windows this integrand is nonnegative, and over the full circle its integral is $m$. Consequently $Km\ge12\rho-O(m)$.

Under $Km\le12-\epsilon$, a fixed $\rho$ close enough to one excludes six visits for each wave. The closed sets of large positive and negative values are nonempty and separated. The cyclic number of changes between them is even, so it is at most four. Holding the sign until reaching the opposite set can only misclassify points in the region $|f|<\rho$, whose measure is at most $110m/(1-\rho)$. Mean zero gives a duration error $O(m)$, which the longest excessive-sign run can absorb. The approximation constant depends on fixed $\rho$, as permitted. Since $Km^2\to0$ on this sequence, the four-switch obstruction applies. Finally, a failure of the infimum bound would give actual examples with slack by approximating the infimum within $\epsilon/(2K)$. Existence of minimizers is unnecessary.

## 4. The nested chord and the winding test

The second interval's lifted left endpoints stay in $[-1/2+e/4,-e/4]$ and its right endpoints in $[e/4,1/2-e/4]$. These are contained in the prescribed sign regions. The derivative with respect to the center is the difference of the endpoint values of $g$ and is strictly positive. Opposite endpoint tests and uniqueness give a continuous center including as $t$ winds around the circle. If the left endpoint moved right by $d>0$ while $h$ increased by $\Delta h$, the gain in the second horizontal integral would exceed $\|p_Y\|_\infty(2d+\Delta h)$, or be strictly positive if that norm is zero. The first integral changes by at most $\|p_Y\|_\infty\Delta h$. The opposite motion of the right endpoint is excluded identically. The branch is therefore nested without any bound on the rate of motion of the center.

At a minimum of the first primitive the selected open side is $H>0$, and at a maximum it is $H<0$. On its closure the primitive stays within $30m$ of the extreme value. On a piece of length between $240m$ and $480m$ its endpoint difference yields a point with $|f|\le1/8$, with at least $120m>1/(4K)$ available on one side. The increment is bounded below by $1/(8K)-38400m^2>0$ eventually. For a shorter interior component of length $\Delta$, the endpoint equalities and nesting imply a point with $|f|\le30m$. If $\Delta\le1/(2K)$ the stated increment is at least $(1/4-80m)\Delta>0$, and otherwise it is at least $1/(8K)-19200m^2>0$. For components meeting a length face, the second-wave window controls the entire short length or its complement by nesting. No assumption of finitely many components is needed.

The appended segments preserve the signs of $D$ at their respective ends. Thus a passage of the lifted angle from $\pi/2$ to $-\pi/2$ through the open right half-plane would cross an actual selected component with positive initial and negative terminal $D$. Taking the last initial-angle visit before the first terminal-angle visit isolates one such component even if there are infinitely many tangencies. At the maximum the forbidden passage is from $\pi/2$ to $3\pi/2$ through the open left half-plane. The final lifted angle is constant in $t$ by the continuous nonvanishing homotopy with fixed endpoints. The two exclusions are incompatible. This uses only spatial embedding and the single prescribed sign pattern.

For the upper family in the original note, $p$ attains both $\pm X$, so $m\ge\eta$ and the second wave's ramp half-width is at most $\eta/2\le m/2$. Its dominant component has magnitude above $1/2$ off the ramps. The asserted coverage of that family follows.

## 5. Reproduction and limits

I ran `python -B -X utf8 check.py` and `python -B -X utf8 search.py` with Python 3.14.11. The first reproduced 1,214 primitive tests, 92 tiling tests and 1,122 root tests. The second reported zero exceptions for half-word sizes three through nine. The graph exploration gives no general embedding theorem.

As a separate check I tested a quantitative version of the two-root separation using integer interval overlaps. In 10,108 parameter cases the model integral had magnitude at least $e$ outside the two neighborhoods of radius $e/2$, verified on 101,080 affine pieces. Units in the following code are $1/N$ of a period. This finite calculation is supplementary to the real-parameter argument above.

```python
cases = test_count = 0
for d in (3, 7, 23, 61, 127):
    N, e = 80*d, 4
    h = N//2-2*e
    for i in range(1,d):
        for j in range(i,d):
            a, b = 20*i, 20*j
            c, r = N//2-a, N//2-b
            turns = (0, c, c+b, c+b+a)
            intervals = [(0,c),(c+b,c+b+a)]
            def integral(s):
                return 2*sum(max(0,min(s+h,v+k)-max(s,u+k))
                             for u,v in intervals for k in (0,N))-h
            roots = ((N-h)//2,N-h//2)
            cuts = {0,N,*turns,*((x-h)%N for x in turns)}
            cuts.update(x+t for x in roots for t in (-e//2,0,e//2))
            assert all(integral(x)==0 for x in roots)
            cuts = sorted(cuts)
            for l,u in zip(cuts,cuts[1:]):
                if any(abs(l+u-2*x)<e for x in roots):
                    continue
                f,g = integral(l),integral(u)
                assert f*g>0 and min(abs(f),abs(g))>=e
                test_count += 1
            cases += 1
print(cases, test_count)
```

## Response to review

The proof clarifies the four-turn count in the two-root argument, the sides in the angle argument and applicability to the proposal example. The independent check covers this revision. The optional finite search gives no assertion for general sign functions. The reviewed proof.md is included under the name solution.md.

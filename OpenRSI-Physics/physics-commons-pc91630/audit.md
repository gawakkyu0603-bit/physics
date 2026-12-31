# Independent review of the 27-cycle bounds

I checked the following versions, with SHA-256 hashes.

| Item | Digest |
| --- | --- |
| [Proof](proof.md) | 3821F615B2920D83BCF66D02DE4D318178215CD731A6E393ED86AAE5FA77AC39 |
| [Checker](check.py) | B2F08079B2472BBA07CB894D8B149E2C7A058219F113208CF724E9D97C1C7BC8 |
| [Gradina's compressed data](https://raw.githubusercontent.com/ilgrad/large-wave-effect/58f536e64d5568821aa2a9456df69b342e7141ee/exact/pari/b27_psatz_cert.gp.gz) | 15D0E34E0CB90B5D5E18D494EE19B5DB23CF20F23E6734AA66EB4C2B46A96598 |

**Verdict.** I found no remaining gap in either quantitative bound. [Gradina's pinned theorem, part (4)](https://github.com/ilgrad/large-wave-effect/blob/58f536e64d5568821aa2a9456df69b342e7141ee/paper/sections/linear.tex) explicitly excludes a flat point on the 27-cycle phase torus. This already resolves [the original question](https://github.com/OpenRSI-Foundation/physics-commons/issues/15876). The present contribution is the interval for the worst single-site probability deviation. It uses the prior integer data.

## Normalizations

The row exponents reproduce the triple relations and reflection, with $X_0$ representing the unit frequency. The nine real frequencies are rationally independent and continuous positive time is dense on their torus. The inverse Fourier expansion of $p_j-1/27$ has coefficients $R_l/27^2$ at the nonzero frequencies. Parseval thus contributes $27^{-3}$, with each $1\le l\le13$ counted twice. For zero-sum real deviations the extremal squared norm at fixed sup norm uses 13 entries of each sign and one zero.

In the block form the substitution $128y$ makes the cross coefficient $2\cdot128/256=1$. The lower right term contributes $\gamma/4$ times the squared norm of $y$, which includes **27 copies of each correlation**. Thus the probability bound has $27^4$ in its denominator. Direct rational evaluation gives $D^2>53063/1347202935000$, whose square root is approximately $0.0001984629258966$.

## Arithmetic and independent tests

I ran the original and final checkers with isolated Python and bytecode generation disabled. Both reproduced [the saved output](check_output.txt). I added one explicit range test after subtracting the diagonal safety margin so that the bound on the shifted target is checked directly. It does not affect the proposed decomposition.

- Every encoded signed exponent lies within the injective digit range. The orbit tags are below $3139^2$, within signed 32-bit range. Aggregation of the full Laurent identity is bounded in absolute mass by the coefficient budget in §4. Before splitting repair, a fibre has at most $27\cdot3139$ terms bounded by $2^{28}$, and all unsplit multipliers together cost less than $18\cdot14075\cdot2^{29}$. These bounds protect the repair arithmetic as well as the independent sum check.
- With factor entries below $2^{28}$ the coarse row sum of squares is safely computable, even using the floor for negative values. Its verified bound gives a full squared row norm below $2^{58}$ by $(1024x+y)^2\le2^{21}(x^2+1)$ for $0\le y<1024$. The sharper measured limit $2^{57}$ then bounds every absolute partial dot product by Cauchy–Schwarz. The shifted target is below $2^{55}$ after the left shift. Subtraction, absolute values and row sums fit signed 64-bit arithmetic since individual errors are checked below $2^{44}$ first. The off-diagonal left rectangles in the blocked check are accumulated in both directions exactly once.
- For an independent evaluation with the same proposed matrices, I regenerated the basis using all ordered triples and keys in base 61. Grouping the Gram differences and the split sums with these keys and adding all 27 translates per correlation gave the residual norm $613102/4096$. For the matrix test I split the rounded factor entrywise as $L=2^{14}H+G$ by floor division and took all rows against all columns in strips of 128, without a triangular shortcut. The binary64 subproducts $HH^\top$, $HG^\top+GH^\top$, $GG^\top$ are exact integers since their absolute accumulation bounds are at most $2\cdot3490\cdot 2^{28}<2^{53}$. I checked their magnitudes below $2^{30},2^{43},2^{42}$ respectively before signed 64-bit recombination. The largest full row error was $114790328490<2^{40}$. The largest shifted target entry at the $2^{20}$ scale was $1047591680$.
- The upper witness is certified by the rational Taylor test. Its phase and truncation errors bound the amplitude error by $\eta$ and the probability error by $(2+\eta)\eta$. As a numerical check I used 65-digit decimal arithmetic, obtained each $R_l$ from the cosine of the phase differences, and evaluated all 27 site deviations as $2\sum_{l=1}^{13}R_l\cos(2\pi lj/27)/729$. The maximum was $0.0012616513824926042$ and the absolute residual in the Parseval identity was $10^{-64}$.

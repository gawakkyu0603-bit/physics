# Independent AI review and response

The independent checks below confirm the reductions, numerical ranges and the final orientation test. No change of scope was needed.

# Independent adversarial audit of PC-91059

I found no blocking defect in the computer-assisted proof. This internal AI review concerns the stated order of limits, with launches drawn from the invariant collision measure. The conclusion is equality of the limiting minima. The argument does not require a uniqueness claim or the precision of the proposed local minimizer.

## Prior work and reductions

I checked [proposal #9403](https://github.com/OpenRSI-Foundation/physics-commons/issues/9403) and the fixed [Zhang and Cui manuscript](https://github.com/DelicateNorman/three-window-escape/blob/a93a2e64252e4ce3324f5e05d9590cb5e62a6e59/proof.tex), especially §§3–8 and 11. The finite rational-base reduction and the residue costs are inputs. In particular, sufficiency of the rational layouts comes from their rank-two argument and its converse. Their finite bounds alone do not exclude competitors. The new calculation does this globally. A search for both identifier forms in repository titles, bodies and comments returned the proposal alone at the time of checking. This does not establish worldwide priority.

I checked the gap curvature bound including changes of order. Each gap adjacent to a two-point crossing has a downward slope change. The vanishing gap contributes no positive jump. At a triple crossing the full gap shrinks away from contact on either side. Separate interpolation in the two drift variables therefore gives a total error of one side length squared. The time estimate uses the average interpolation error and the factor three in the cost. Over-counting boundary squares or squares that only touch an admissible half-space is safe.

## Fourier budgets

The nonaxis coefficient is nonnegative by applying the sine triangle inequality followed by weighted Cauchy–Schwarz with weights m and n. The sum over primitive lines includes three choices for the negative coordinate. The factor for the two signs is already in the individual line budget. I checked the total using the sum of reciprocal fourth powers. In the directional calculation the two terms with a factor of the squared third frequency in the denominator contribute together, after halving, $2\zeta(2)/n^2-1/n^4$. The other term contributes $2\zeta(2)/n^2-3/n^4$. Thus dropping the negative correction leads to exactly $D(q)/6$. In particular q at least 18 is excluded before using the large common denominator argument.

The determinant bound uses the hexagon of normalized frequency pairs. Two lines of orders dividing two below height eight would force $s\le 2\cdot 7^2$. The single allowance restored across all these heights in the checker is sufficient. The first order-one line is handled separately. The integer floors for subtracted savings weaken the lower bound on cost, as required. The two drift estimates follow from integration by parts and the exact cosine product integral. When summing over harmonics the reciprocal fourth-power series gives the first constant $1/30$ and bounds the second by $1/(120\pi)<1/375$. The signed difference of the two displacements may use interchanged m and n because the ordered-pair sum includes both. Zero frequency in a drift sector receives no oscillatory saving.

## Verification

I reran the supplied checker with assertions enabled and NumPy 2.4.2. It returned 47 oriented cases with largest denominator 14. At denominator 2 the 41 surviving coarse squares reduce to 36 cells wholly inside the box by depth 17. At denominator 3 the ten survivors are excluded. The final reflection sends the original central displacement a to b and preserves the trial cost. I separately evaluated the rational trial using the two closed forms of Zhang and Cui §4. Their weighted average agreed exactly with the checker’s crossing integration.

I also tested the existence of a unit carrying a pair difference to the normalized q for every primitive ordered-by-residue triple with s below 128 and q below 18. The stabilizer and the reference-pair swap act by cost symmetries. Restoring all labelings after screening preserves the possible assignments of sorted drifts. I checked 141 vectorized corner numerators and denominators against direct Python integer sorting and summation, one corner for every oriented case at each of D equal to 2, 8 and 32. The signed integer guard covers the weighted squares, sums and prefactor, and the base-1000 coordinate keys are injective in the tested grid. Fine comparisons use exact fractions with all time crossings split before integrating each positive part.

These checks validate the implementation and test the analytic reductions. They are not a machine formalization of the prior capture-tail theorem.

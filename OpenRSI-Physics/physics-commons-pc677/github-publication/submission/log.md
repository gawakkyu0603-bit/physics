# PC-677 research and reproduction log

**Yohtaro Soga · Independent researcher · 2 December 2026**

## How the construction developed

The motivating question is how much entropy production can be inferred from passages between regions that leave microscopic states unresolved. Earlier studies recover the full rate on a driven one-dimensional ring with resolved milestones. Other examples hide dissipation at every observation depth. We looked for a sensor with a programmable *first* asymmetric order that still retains the full rate at long times. [Meyberg, Degünther and Seifert](https://arxiv.org/html/2402.18155v1) · [Igoshin, Kolomeisky and Makarov](https://doi.org/10.1063/5.0247331) · [Literature and search coverage](literature.md)

A periodic coloring balances all short spatial factors against their reverses. A coloring that identified every site would expose the biased walk immediately; an unrestricted coloring allowed local ambiguities at backtracks. Forbidding repeated colors at distance one or two preserves the backtrack pattern while keeping the individual sites hidden. An Euler circuit constructs the cycle and makes the next asymmetric word identifiable. Comparing an untimed itinerary to a continuous lifted displacement yielded a finite bound on the lost log likelihood, independent of the observation time.

The internal reviewer challenged the treatment of clocks. Forward first-arrival delays alone cannot simply be reversed. We specified the ideal contact sets and used the last contact at the departure milestone and first contact at the next milestone, together with intervening residence times. Spatial reflection and stationarity then give equality of *joint* marked frequency measures in both directions when restricted to shorter words. The bounds concern the specified event-anchored statistics.

The prior symbolic order-of-irreversibility literature led us to separate the first asymmetric word from the first statistic supporting inference in a known model. In this walk the aggregate ABA fraction and total passage rate already determine the magnitude of dissipation with only two passages. To test model independence we constructed a reversible continuous-space realization using a hidden free rotor. Its exact finite-depth match gives lower bound zero in a larger explicitly defined class. A positive-drive perturbation in an independent hidden coordinate gives the same infimum if only strictly positive entropy rates are admitted. The two-sided equilibrium ensemble, odd-momentum convention and degeneracy are essential to this particular comparison.

## Reproduction

Run the following commands in this directory with Python 3.10 or later. All three programs use only the Python standard library.

~~~sh
python verify.py
python fiber_check.py
python independent-block-check.py
~~~

The first program enumerates every initial site and nearest-neighbor direction history at the tested orders. For prescribed onset at 3, 4 and 5 passages, with clockwise probability 3/4, the first witness ratios were 27, 81 and 243. The corresponding site counts were 120, 480 and 1,920. For unit spacing and diffusivity each reconstructed rate was 1.206948960813.

The fiber test constructs six separately randomized cycles and groups paths by their observed word. A second reviewer programmed an integer transfer recursion for biases 2/7 and 7/10. At each of the three depths it verified the mirror-mixture identities and obtained total two-passage return fractions 20/49 and 21/50. The exact scripts test the symbolic skeleton. The physical-time marks, likelihood bounds, hidden parity and long-time limit are proved analytically. [All captured program outputs](verification.txt)

## Internal scientific review

The independent reviewer rederived the lifted-displacement and endpoint bounds, tested the kinetic Gaussian likelihood including the initial velocity law, and checked conditional Brownian laws for the rotor comparison. We specified the aggregate ABA normalization, the odd-parity two-sheet competitor, the enclosing interval of feasible displacements and the continuously monitored point detector. An independent literature search identified prior results on reversible Brownian projections, higher-order Markov completions and constrained universal cycles. The [paper](proof.md) and the [priority comparison](literature.md) give the resulting scope. Physics Commons assigns external expert review to PC-677.

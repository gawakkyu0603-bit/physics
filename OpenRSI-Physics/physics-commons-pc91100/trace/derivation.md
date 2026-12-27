# PC-91100 selected mathematical milestones

27 December 2026. These are manually selected results with approximate times. See [the work log](../log.md) for the sources, [the review](../audit.md) for independent checks and [the output](../check-output.txt) for the numerical record.

05:34–05:35 UTC. An attempted decomposition of the original difference set gave no improvement. The alternative was to move only k reflected pairs through distance h = 1/(4pk), leaving all other ends fixed. The edge and coherent overlap costs scale as pkh^3 and k^4 h^3 / p. Balancing them gives k of order p^(2/3).

05:37 UTC. The real-space proof separated the even and odd strip terms. A sampling argument bounds the selected additive energy by a constant times k^2 + k^4/p. The new boundaries still delimit R arcs at half filling.

05:38–05:40 UTC. An exact sweep over changes in the piecewise linear overlap and a separate fine-cell calculation agreed for all 21 direct comparisons. The constructed gap scales as p^(-10/3).

05:43 UTC. Independent review compared the endpoint calculation by another route using the fourth Bernoulli polynomial. The 3,254 exact comparisons agreed.

05:49 UTC. Reproduction with python -I -B check.py passed. At p=4091 and k=255, the additive energy was 17112474 and the gap times p^(10/3) was approximately 0.103626990. The two-sided rate applies to these examples alone.

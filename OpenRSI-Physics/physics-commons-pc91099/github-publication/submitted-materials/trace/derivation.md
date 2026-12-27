# PC-91099 selected mathematical milestones

27 December 2026. These are manually selected results with approximate times. See [the work log](../log.md) for the sources, [the review](../audit.md) for independent checks and [the output](../check-output.txt) for the numerical record.

05:38 UTC. A cyclic linear program at sizes 24, 48, 96, 150 and 300 suggested peaks near 0.2435, 0.0812 and 0.00541. The finite objectives alone did not certify exchange. The resulting ansatz put masses proportional to absolute binomial coefficients of exponent 2/3 divided by 3k−1 on either side of the origin.

05:46 UTC. The first proof used Fourier interpolation for a feasible lower sequence and a local-window relaxation for the upper sequence. Its nearest-neighbor estimate gave U below 0.368433. A hard window edge would not preserve a constant weight in local limits. A linear taper of width equal to the square root of the window scale resolved this difficulty.

05:50 UTC. Review kept the second-neighbor term and bounded the gap from the chord by a quadratic. This changed the coefficient in the upper bound from 4/(9A) to 29/(54A) and the additive term from 2/27 to 29/324.

05:52 UTC. Final check with python -I -B check.py gave an upper bound below 0.354679110. At truncation 50000 the explicit pair gave [0.264847987, 0.264850440]. The position of the optimal constant within the enclosure is certified by the separate stopping procedure in the paper to any chosen precision in principle.

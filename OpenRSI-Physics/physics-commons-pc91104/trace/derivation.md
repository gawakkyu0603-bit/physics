# PC-91104 selected mathematical milestones

27 December 2026. These are manually selected results with approximate times. See [the work log](../log.md) for the sources, [the review](../audit.md) for independent checks and [the output](../check-output.txt) for the numerical record.

05:57 UTC. The earlier bracket was (0.6277, 14]. The first task was to control the radial profile rather than assuming the most restrictive core was Gaussian.

06:01–06:05 UTC. Compactness led to a last-contact problem. The first variations force the potential to be affine in the powered coordinate and exclude a finite cutoff. This reduced the remaining search to a scalar shape. The binary point still needed separate treatment.

06:05–06:11 UTC. The check at the lower endpoint found a positive excess exceeding 1.47 times 10 to the power minus 25. At the upper endpoint, two cells touching the binary shape and 254 other cells certified the sign. The tail was bounded by a second moment.

06:12 UTC. A repeat of python -B check.py and python -B refine.py 1e-25 gave the bracket in Section 6 and width 1/10640821536254882812500000. A separate calculation with special functions is included in the review.

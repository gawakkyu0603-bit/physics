# PC-91102 selected mathematical milestones

27 December 2026. These are manually selected results with approximate times. See [the work log](../log.md) for the sources, [the review](../audit.md) for independent checks and [the output](../check-output.txt) for the numerical record.

05:59 UTC. The proposal left a growing number of Fourier modes unused. To test a bounded loss I examined the two Fourier copies for a grid of even size just below the critical scale.

06:00–06:02 UTC. Direct bounds on the jump of the width multiplier did not suffice. Centering the cumulative count at half-integers and cutting off the cubic discrepancy gave a positive fourth-order remainder after subtracting two terms.

06:02–06:04 UTC. The scale M^(2/5) makes the rounding contribution small while keeping the sine expansion valid. The constant and first harmonic also restore the squared displacement when only one wire is present.

06:04–06:07 UTC. Review checked the sign at negative frequencies and the inverse estimate. With python -B check.py the seven linear margins at sizes 128 through 8192 were positive. The four direct tests gave errors below 2e-14. These diagnostics do not substitute for the fixed-point argument.

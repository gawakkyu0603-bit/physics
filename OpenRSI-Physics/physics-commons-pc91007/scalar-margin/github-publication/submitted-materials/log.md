# Research record for PC-91007

27 December 2026 UTC. This supplement responds to the [numerical suggestion for #9877](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/da6b626be3e437983a8b950ec5e4441750a909a4/data/commons_contributions.json#L233127-L233132). I started with the [submitted comparison and its rational checker](https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91007). The rotor question is due to [Zhang and Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/9008).

1. The first finite positive margin obtained by reusing a coarse cover was about 0.000061625. Re-running the box selection for a target of 0.055 succeeded but required 9,856 leaves. These were development tests only.
2. For the sharp scalar question I kept both affine lower bounds as functions of Y. In implementing the equal-height condition I corrected an extra factor of r in the comparison of intercepts. The formulas in the proof and the interval implementation were checked against (7).
3. Near the optimum the negative and positive slopes make the lower constraint on Y active at the switch. This reduces the three-parameter problem there to a one-dimensional minimum. I used outward intervals for the first and second derivatives on 240 subintervals. A separate exclusion test kept a fixed margin of 0.057 away from that neighborhood.
4. The included run bounds the optimal relaxed margin to 19 decimal places. The simpler constant 0.05666 applies directly to the original inequality. No trajectory attaining the relaxed minimum was constructed.
5. An independent Codex reviewer checked the identification and the numerical inequalities with a different partition, derivative calculation and rational enclosures. See [the review](audit.md).

Reproduce with Python and python-flint 0.9.0, assertions enabled. Run python -B check.py in this directory with box.py alongside. The output is in [check-output.txt](check-output.txt).

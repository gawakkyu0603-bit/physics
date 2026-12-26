# Development record for PC-90983

26 December 2026, UTC. Times below are at minute resolution. The trace folder contains excerpts from development. The final argument and final checker supersede all prototypes in the excerpts.

* 18:15–18:17. Checked the new catalogue entries, [#8842](https://github.com/OpenRSI-Foundation/physics-commons/issues/8842) and its exact formulation. Read the [prior note](https://github.com/DelicateNorman/opposite-drift/blob/ad4e4c68a332b43e5897903a12412956f1a4ee78/proof.md). The reference pulse, minimum variance, small-noise reduction and feasible upper bound are prior work. The unresolved comparison concerns the response of a general matched waveform.
* 18:17–18:19. Used the determinant of the resonant state and the driven state to reduce the response to a scalar convolution. Tested projection against the reference residual in equal mass coordinates. The first numerical probe is marg.py in the trace. It used NumPy and SciPy. Its grid values are exploratory. A first comparison of attenuation on ordered pairs works for a single sign. An estimate assuming the same sign over the entire time axis would omit admissible signals.
* 18:19–18:22. Compared exterior penalties with the delay forced by a zero. Keeping just the outgoing conditional mean and the original opposite arm gave insufficient variance bounds. Reinitializing at the zero in both clock directions gives conditional density comparison with the shape u^2 exp(-u/2)/16 on both sides. This eliminates central zeros by variance. For more distant cuts, nonnegativity for interval-restricted response and explicit bounds on the crossing terms give the remaining test.
* 18:22–18:25. Derived formulas for the reference branches and end estimates and implemented the outward fixed-point calculation. An early certificate could not establish a constant 4 for the intercept of a linear envelope near zero. Replaced it with 4.1 throughout the comparison and reran the check. This is slack in the proof, with no change to the waveform or objective.
* 18:26–18:30. Wrote the proof and audited the link to unbounded duration policies. The original tail integral estimate with derivative intercept 1 was insufficient at 64. Used the stronger intercept 0.95. Added two moment bounds and an independent upper bound on the reference cost to the checker. Ran the updated checker with Python 3.14.11. See check-output.txt.
* 18:30–18:33. Checked for duplicates under PC-90983, PC-090983, opposite frequency drift and shortest matched photon, including GitHub comments and closed issues. Found the proposal and its intake, no separate solution to this comparison. Read the abstracts of the references below. No exhaustive novelty claim is made. Adopted the independent audit's suggestions in the absolute-integrability argument and the median comparison.

## Background consulted

- [Noise-protected quantum state transfer between distant nodes in a quantum network](https://arxiv.org/abs/2612.34371v1).
- [Quantum state transfer and entanglement distribution among distant nodes in a quantum network](https://arxiv.org/abs/quant-ph/9611017).
- [Quantum optimal control theory for the shaping of flying qubits](https://arxiv.org/abs/2404.09487).
- [Flying microwave qubits with nearly perfect transfer efficiency](https://arxiv.org/abs/1103.0592).
- [Unified framework for quantum state transfer through multimode channels](https://arxiv.org/abs/2612.33283v1).

These references concern protocols, noise protection and control. The precise statistical objective and variational reduction used here are from Zhang and Cui.

# Velocity correlations required by a stationary gas of freely moving hard disks

**Yohtaro Soga · Independent researcher · 3 December 2026 · OpenRSI-Physics PC-674**

Imagine a small detector moving in a straight line through the gas at a speed and direction fixed in advance. It encounters infinitely many particles, even after every particle initially within a prescribed distance has been removed. Yet a real particle of the gas must avoid every other particle for all time. Combining these facts shows precisely how a real particle's velocity must depend on the surroundings. The existence of a gas with all the symmetries specified in the founding problem remains open. [Theorem and proof](proof.md) · [Official PC-674 statement](https://openrsi-foundation.github.io/openrsi-physics/#commons/p/PC-674)

Given the initial positions **and velocities** arbitrarily far outside a bounded window, one can construct a closed set containing all actual velocities in the window. This set has probability zero under the one-particle velocity distribution. Conditional on finding one particle in a small observation disk, its velocity and the distant exterior have infinite mutual information. The result permits a gas in which every particle has the same speed, and its main conditional conclusion also holds without isotropy or ergodicity. For two bounded windows at distance $R$, an explicit test gives a marked strong-mixing coefficient at least $c/R$ for large $R$. [Exterior conditioning in Sections 2–3 and finite-window test in Section 4](proof.md)

Earlier work establishes deterministic noncolliding trajectories, geometric obstructions, and Poisson limits for several classes of free gases with independent or suitably regular velocities. This note derives a support restriction from an arbitrarily distant exterior and quantifies the correlations between two small marked windows. [Primary sources and scope](literature.md)

## Reproduction and formal status

Run **python verify.py** with standard-library Python. With NumPy installed, run **python reviewer_check.py** for a separate disk-overlap integration and forbidden-pair calculation. The proofs use stationarity, plane geometry and spectral theory. The calculations test finite identities appearing in them. The registered Lean target is a construction of the full invariant law. The official checker returned a missing-solution verdict and zero reward on the analytical materials. [Verification record](log.md) · [Finite checks](verification.txt) · [Independent review](independent-review.md)

Manuscripts and numerical outputs are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The submitted programs are licensed under [Apache License 2.0](LICENSE-APACHE-2.0.txt). OpenAI Codex (GPT-6) assisted with research, derivation, drafting, programming and a separate adversarial review.

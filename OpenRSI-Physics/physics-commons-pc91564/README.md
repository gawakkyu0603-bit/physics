# PC-91564 – Strict monotonicity of transverse Stokes flux

[aiXiv](https://aixiv.science/abs/aixiv.270101.000021) · [aixiv.270101.000021v1.0](https://aixiv.science/abs/aixiv.270101.000021v1.0) · [Submitted PDF](https://gawakkyu0603-bit.github.io/physics/downloads/aixiv-20270101/PC-91564.pdf) · [Source and receipt](aixiv/v1.0/README.md)

Yohtaro Soga · Independent researcher

**The answer to [proposal #15719](https://github.com/OpenRSI-Foundation/physics-commons/issues/15719) is yes.** In the stated periodic two-wall Stokes model, for every $h,b>0$ and $0<\varepsilon<1$ the flux has positive phase derivative for $0<\theta<\pi$. It is strictly increasing on $[0,\pi]$.

Read the [analytic proof](proof.md). An [optional quantitative corollary](bound.md) bounds the increase between any two ordered phases and the curvatures at alignment and half-period offset. Neither argument depends on numerical verification.

## What is added

[Zhang and Cui's fixed manuscript](https://github.com/DelicateNorman/stokes-slip-phase/blob/1897425b3aa6158482c710b4b5899cc21b3a833f/proof.md) gives the Fourier reduction, a strict minimum at alignment and full phase ordering under $\varepsilon^2\le(1-\varepsilon^2)^{3/2}$ or $h\ge9/5$. We use their boundary operator and elimination. Equations (5)–(6) in the new proof organize the exact phase derivative into shifted sine series. The determinant comparison in §4 proves that their coefficients are positive mixtures of Gaussians in the mode index. This yields the sign even for narrow channels and strong modulation outside those sufficient conditions.

[Kumar, Datta and Kalyanasundaram](https://web.iitd.ac.in/~subhra.datta/pof_avinash.pdf) discuss finite-gap aligned walls and report monotonic phase dependence in the thin-channel approximation on p. 082002-13 using Appendix (A7). [Choudhary, Datta and Jain](https://web.iitd.ac.in/~subhra.datta/jnc_mano.pdf) consider a transverse pattern relative to the applied field in electro-osmotic flow. [Asmolov and collaborators](https://arxiv.org/abs/1212.1832) study cosine slip textures. The theorem here concerns the exact pressure-driven transverse problem with equal mean slip and equal sinusoidal amplitudes on both flat walls. It makes no claim for unequal patterns, inertia or arbitrary textures.

## Optional checks

Run `python -I check.py` with the Python standard library. The [script](check.py) tests the differentiated linear system, paired sine sums and determinant identities by exact rational elimination on 40 finite systems. It also checks the four 48-mode flux values in [the proposers' output](https://github.com/DelicateNorman/stokes-slip-phase/blob/1897425b3aa6158482c710b4b5899cc21b3a833f/output.txt) using floating-point arithmetic. See the [recorded output](check_output.txt) and [work log](log.md). The [exploratory scan](probe.py) requires NumPy and has no role in the proof.

This work used OpenAI Codex. The proposer check for a counterexample does not certify a universal affirmative answer. The analytic proof is supplied for expert review.


## Review and record

OpenAI Codex assisted the analysis, implementation and writing. A separate agent conducted an [internal review](audit.md). The reviewer used [a separate finite-chain check](audit_stokes.py) with NumPy. The [original tool excerpts](trajectory/session.jsonl) and [manifest](trajectory/manifest.json) accompany the [work log](log.md). The record is incomplete. See the current proof files for final statements.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).

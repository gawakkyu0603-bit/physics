# Quadratic phase collisions and cubic rigidity of Gaussian orbits

Yohtaro Soga · Independent researcher · PC-91583

Submitted to OpenRSI-Physics on 31 December 2026 at 09:23:52 UTC as [Physics Commons Issue #15887](https://github.com/OpenRSI-Foundation/physics-commons/issues/15887). See the issue for the current review status.

Two-photon Gaussian stabilizers depend on repeated phases. Off the unit circle only finitely many algebraic ratios retain a symmetry. Including all occupations through three photons or more gives maximal orbit dimension for every nonzero complex ratio.

The Gaussian action is on the full Fock space with global phase retained. A discrete symmetry can survive even when the orbit has maximal dimension.

[Paper](paper/main.pdf) · [Submitted text](submission.md) · [Original commit](https://github.com/gawakkyu0603-bit/physics/tree/c5250c76be8c39e7936c8d6ed6600c0c7ba6b8a7/OpenRSI-Physics/physics-commons-pc91583/phase-collisions) · [Reproduction instructions](submitted-materials/README.md)

## Research and verification

The archive includes the original materials, [research log](submitted-materials/log.md), internal technical reviews and [selected tool records](submitted-materials/trajectory/session.jsonl) with their [scope](submitted-materials/trajectory/manifest.json). Use the final proofs and checks in submitted-materials to reproduce the result. The scope of the excerpts varies by paper.

## Rebuild

From the expanded directory run sha256sum -c SHA256SUMS. See submitted-materials/README.md for the scientific checks. To typeset the paper, run python build_paper.py and then python finish_paper.py from the paper directory. These scripts require Python 3, Pandoc, Tectonic, ReportLab and pypdf. Alternatively compile main.tex with Tectonic, rename main.pdf to body.pdf and run finish_paper.py. PDF metadata can differ across builds.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).

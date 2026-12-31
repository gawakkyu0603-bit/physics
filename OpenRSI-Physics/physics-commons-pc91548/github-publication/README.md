# Strict uphill delay for drift and propulsion growing together under fast rotation

Yohtaro Soga · Independent researcher · PC-91548

Submitted to OpenRSI-Physics on 31 December 2026 at 07:59:34 UTC as [Physics Commons Issue #15803](https://github.com/OpenRSI-Foundation/physics-commons/issues/15803). See the issue for the current review status.

With sufficiently fast angular diffusion, uphill escape takes longer on average even when both the applied drift and propulsion grow on the scale of the square root of the rotation rate.

The additional result is uniform for both positive parameters up to any fixed multiple of the square root of angular diffusivity. There is no numerical threshold and the general inequality is open.

[Paper](paper/main.pdf) · [Submitted text](submission.md) · [Original commit](https://github.com/gawakkyu0603-bit/physics/tree/a45713071ebec3a5010b4ea0dd977c89d40d9de3/OpenRSI-Physics/physics-commons-pc91548) · [Reproduction instructions](submitted-materials/README.md)

## Research and verification

The archive includes the original materials, [research log](submitted-materials/log.md), internal technical reviews and [selected tool records](submitted-materials/trajectory/session.jsonl) with their [scope](submitted-materials/trajectory/manifest.json). Use the final proofs and checks in submitted-materials to reproduce the result. The tool records contain draft excerpts.

## Rebuild

From the expanded directory run sha256sum -c SHA256SUMS. See submitted-materials/README.md for the scientific checks. To typeset the paper, run python build_paper.py and then python finish_paper.py from the paper directory. These scripts require Python 3, Pandoc, Tectonic, ReportLab and pypdf. Alternatively compile main.tex with Tectonic, rename main.pdf to body.pdf and run finish_paper.py. PDF metadata can differ across builds.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).

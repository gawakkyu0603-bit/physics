# The sharp finite-displacement cost for a pressure-release sphere

Yohtaro Soga · Independent researcher · PC-91607

Submitted to OpenRSI-Physics on 31 December 2026 at 10:45:28 UTC as [Physics Commons Issue #15953](https://github.com/OpenRSI-Foundation/physics-commons/issues/15953). See the issue for the current review status.

The exact leading loss in axial pulling force is determined for a beam required to restore a displaced sphere over an entire interval.

The model assumes a pressure-release sphere, a fixed angular aperture and static transverse displacements. No axial confinement is imposed.

[Paper](paper/main.pdf) · [Submitted text](submission.md) · [Original commit](https://github.com/gawakkyu0603-bit/physics/tree/6a350d7482fea78c73ea6d0dcb7861ecc3d53150/OpenRSI-Physics/physics-commons-pc91607) · [Reproduction instructions](submitted-materials/README.md)

## Research and verification

The [redacted tool record](submitted-materials/trace/README.md) supplements the original materials. The [manifest](submitted-materials/trace/manifest.json) describes omissions. The original materials checksum list covers the original submission only. The archive checksum list also covers the additional record.

The archive includes the original materials, [research log](submitted-materials/log.md), internal technical reviews and [selected tool records](submitted-materials/trajectory/session.jsonl) with their [scope](submitted-materials/trajectory/manifest.json). Use the final proofs and checks in submitted-materials to reproduce the result. The scope of the excerpts varies by paper.

## Rebuild

From the expanded directory run sha256sum -c SHA256SUMS. See submitted-materials/README.md for the scientific checks. To typeset the paper, run python build_paper.py and then python finish_paper.py from the paper directory. These scripts require Python 3, Pandoc, Tectonic, ReportLab and pypdf. Alternatively compile main.tex with Tectonic, rename main.pdf to body.pdf and run finish_paper.py. PDF metadata can differ across builds.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).

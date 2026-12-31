# Sharp local minima and waiting times for the 27-cycle

Yohtaro Soga · Independent researcher · PC-91630

Submitted to OpenRSI-Physics on 31 December 2026 at 13:04:58 UTC as [Physics Commons Issue #16078](https://github.com/OpenRSI-Foundation/physics-commons/issues/16078). See the issue for the current review status.

The analysis isolates 54 symmetry-related sharp local minima of the probability error, near 0.001261651362987003, and gives bounds on the intervals between visits to their neighborhoods.

These local minima give a global upper bound. Whether one of them is globally optimal remains open. The upper bound on waiting for an approximate global optimum applies without that assumption.

[Paper](paper/main.pdf) · [Submitted text](submission.md) · [Original commit](https://github.com/gawakkyu0603-bit/physics/tree/a8e6bb8c5da337a41a319de1ef65ad5cdeef54eb/OpenRSI-Physics/physics-commons-pc91630/extension) · [Reproduction instructions](submitted-materials/README.md)

## Research and verification

The archive includes the original materials, [research log](submitted-materials/log.md), internal technical reviews and [selected tool records](submitted-materials/trace/session.jsonl) with their [scope](submitted-materials/trace/manifest.json). Use the final proofs and checks in submitted-materials to reproduce the result. The scope of the excerpts varies by paper.

## Rebuild

From the expanded directory run sha256sum -c SHA256SUMS. See submitted-materials/README.md for the scientific checks. To typeset the paper, run python build_paper.py and then python finish_paper.py from the paper directory. These scripts require Python 3, Pandoc, Tectonic, ReportLab and pypdf. Alternatively compile main.tex with Tectonic, rename main.pdf to body.pdf and run finish_paper.py. PDF metadata can differ across builds.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).

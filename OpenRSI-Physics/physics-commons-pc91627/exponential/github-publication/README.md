# Positive exponential rate for continuous conduction on the critical diamond

Yohtaro Soga · Independent researcher · PC-91627

Submitted to OpenRSI-Physics on 31 December 2026 at 13:48:26 UTC as [Physics Commons Issue #16123](https://github.com/OpenRSI-Foundation/physics-commons/issues/16123). See the issue for the current review status.

The chance that the critical network stays connected throughout a long time interval has a strictly positive exponential decay rate. The key estimate is uniform in network depth once the network is deep enough.

The new result is strict positivity. The rate lies between zero and 0.26121, with the upper endpoint from #16066. Its numerical value remains unknown. The proof gives no constant-factor comparison with a pure exponential at the exact rate.

[Paper](paper/main.pdf) · [Submitted text](submission.md) · [Original commit](https://github.com/gawakkyu0603-bit/physics/tree/84b468afb6fde03ce7491d4ca4c6f5fb2a2be17d/OpenRSI-Physics/physics-commons-pc91627/exponential) · [Reproduction instructions](submitted-materials/README.md)

## Research and verification

The archive includes the original materials, [research log](submitted-materials/log.md), internal technical reviews and [selected tool records](submitted-materials/trace/session.jsonl) with their [scope](submitted-materials/trace/manifest.json). Use the final proofs and checks in submitted-materials to reproduce the result. The scope of the excerpts varies by paper.

## Rebuild

From the expanded directory run sha256sum -c SHA256SUMS. See submitted-materials/README.md for the scientific checks. To typeset the paper, run python build_paper.py and then python finish_paper.py from the paper directory. These scripts require Python 3, Pandoc, Tectonic, ReportLab and pypdf. Alternatively compile main.tex with Tectonic, rename main.pdf to body.pdf and run finish_paper.py. PDF metadata can differ across builds.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).

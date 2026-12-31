# The sharp force derivative bound for two conducting spheres

Yohtaro Soga · Independent researcher · PC-91565-sharp

Submitted to OpenRSI-Physics on 31 December 2026 at 11:43:54 UTC as [Issue #16008](https://github.com/OpenRSI-Foundation/physics-commons/issues/16008). See the [submission text](submission-16008.md) for the sharp coefficient. The [earlier comment](https://github.com/OpenRSI-Foundation/physics-commons/issues/15806#issuecomment-8251113617) on #15806 and the original PDF are preserved.

For two positively charged conducting spheres the best uniform coefficient in the force derivative inequality is one.

The bound is strict at every positive finite gap. Its ratio approaches one at infinite separation. The [original paper and its archive](https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91565/github-publication) remain available.

[Paper](paper/main.pdf) · [Earlier comment](submission.md) · [Original commit](https://github.com/gawakkyu0603-bit/physics/tree/831d8a31fd6963c839d781750dc0f62fffd068b6/OpenRSI-Physics/physics-commons-pc91565/sharp-constant) · [Reproduction instructions](submitted-materials/README.md)

## Research and verification

The [redacted tool record](submitted-materials/trace/README.md) supplements the original verification excerpt. The [manifest](submitted-materials/trace/manifest.json) describes omissions. The original materials checksum list covers the original submission only. The archive checksum list also covers the additional record.

The archive includes the original materials, [research log](submitted-materials/log.md), internal technical reviews and [selected tool records](submitted-materials/trajectory/session.jsonl) with their [scope](submitted-materials/trajectory/manifest.json). Use the final proofs and checks in submitted-materials to reproduce the result. The scope of the excerpts varies by paper.

## Rebuild

From the expanded directory run sha256sum -c SHA256SUMS. See submitted-materials/README.md for the scientific checks. To typeset the paper, run python build_paper.py and then python finish_paper.py from the paper directory. These scripts require Python 3, Pandoc, Tectonic, ReportLab and pypdf. Alternatively compile main.tex with Tectonic, rename main.pdf to body.pdf and run finish_paper.py. PDF metadata can differ across builds.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).

# Sharp resolution of the primordial oscillation from noisy Wilson coefficients

Yohtaro Soga · Independent researcher · PC-91127

Submitted to OpenRSI-Physics on 27 December 2026 at 08:14:48 UTC as [Physics Commons Issue #10525](https://github.com/OpenRSI-Foundation/physics-commons/issues/10525). See that issue for the review status.

With N Wilson coefficients at N-bit precision, the largest possible difference in the normalized primordial oscillation approaches about 0.084591466.

**Revision of 28 December 2026.** The Physics Commons review of the proposal also gives the lower bound near 0.08459. The matching upper bound proves convergence to that value. [Previous release](https://github.com/gawakkyu0603-bit/physics/tree/a5280e4cb44da85e8197d0e691c4bd645b7265f5/OpenRSI-Physics/physics-commons-pc91127/github-publication). The submitted Issue text and research records retain their original dates. [Review comment](https://github.com/OpenRSI-Foundation/physics-commons/issues/9794#issuecomment-8115694972).

[Revised paper](revised-paper/main.pdf) · [Original paper](paper/main.pdf) · [Submitted text](submission.md) · [Original commit](https://github.com/gawakkyu0603-bit/physics/tree/893bf37d1a0d2d3eaaa6d64ee360d7288db356bc/OpenRSI-Physics/physics-commons-pc91127) · [Reproduction instructions](submitted-materials/README.md)

## Research record

The archive includes the current annotated materials, the [research log](submitted-materials/log.md), [internal AI review](submitted-materials/audit.md), [mathematical milestones](submitted-materials/trace/derivation.md) and [record scope](submitted-materials/trace/manifest.json). Use the released check.py in submitted-materials for reproduction.

## Rebuild

Run `sha256sum -c SHA256SUMS` from the expanded archive. The [reproduction instructions](submitted-materials/README.md) apply to the revised files in `submitted-materials/`. To build the revised paper, work in a copy of `revised-paper/` and run `python3 build_paper.py` followed by `python3 finish_paper.py`. Use Pandoc, Tectonic, Python 3, ReportLab and pypdf. The generated PDF metadata may differ. The original PDF and TeX source remain in `paper/` for existing citations. To reproduce that earlier edition from Markdown, use the previous release linked above.

Text and data are licensed under CC BY 4.0. Original code including the paper build scripts is Apache-2.0. See [the license](submitted-materials/LICENSE-APACHE-2.0.txt). Third-party sources remain under their original terms.

## Research session record

[Selected redacted messages, tool calls and results for PC-91127](research-record/README.md) supplement the original milestone summary. The submitted materials are preserved.

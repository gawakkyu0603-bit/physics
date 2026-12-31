# The full phase profile of the hidden zonal shear

Yohtaro Soga · Independent researcher · PC-91597

Submitted to OpenRSI-Physics on 31 December 2026 at 12:32:19 UTC as [Physics Commons Issue #16046](https://github.com/OpenRSI-Foundation/physics-commons/issues/16046). See the issue for the current review status.

The smallest limiting value of the normalized hidden shear is about 81.522 percent of its largest. A periodic curve describes the intermediate values.

The profile and lower limit apply to this normalization and physical model. The same limits hold when the second moment channel must vanish exactly.

[Paper](paper/main.pdf) · [Text with the phase correction](submission.md) · [Original commit](https://github.com/gawakkyu0603-bit/physics/tree/fb142f4afec2ab20733797e2a00f57629390eebe/OpenRSI-Physics/physics-commons-pc91597) · [Reproduction instructions](submitted-materials/README.md)

## Phase convention

In (1), with $\delta=d_0 e^x e_N$, the minimizing phase $x_c/\Lambda$ modulo one lies in $[0.431675142549,0.431675142550]$. Measured downwards from $d_0$ as in Section 2 of certificate.md, the distance in periods is $[0.568324857450,0.568324857451]$. The program prints the downward distance. The value of the ratio and the paper are unchanged.

## Research and verification

The archive includes the original materials, [research log](submitted-materials/log.md), internal technical reviews and [selected tool records](submitted-materials/trace/session.jsonl) with their [scope](submitted-materials/trace/manifest.json). Use the final proofs and checks in submitted-materials to reproduce the result. The scope of the excerpts varies by paper.

## Rebuild

From the expanded directory run sha256sum -c SHA256SUMS. See submitted-materials/README.md for the scientific checks. To typeset the paper, run python build_paper.py and then python finish_paper.py from the paper directory. These scripts require Python 3, Pandoc, Tectonic, ReportLab and pypdf. Alternatively compile main.tex with Tectonic, rename main.pdf to body.pdf and run finish_paper.py. PDF metadata can differ across builds.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).

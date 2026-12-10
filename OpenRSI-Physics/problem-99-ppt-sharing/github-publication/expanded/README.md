# Frontier Problem 99, finite sharing of quantum marginals

Yohtaro Soga, Independent researcher

Submitted to OpenRSI-Physics on 2026-12-10T12:48:20Z. [Public Issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/462).

The [typeset paper](Problem-99-ppt-sharing-paper.pdf) reproduces the [approved manuscript](submitted-materials/paper.md). The fourteen files in `submitted-materials/` are preserved byte for byte. The [research instructions](submitted-materials/README.md) cover the standard-library checks, the official control and the licenses. The [source references](submitted-materials/sources.md) and [independent audit](submitted-materials/review.md) accompany the proof.

The [submitted source manifest](submitted-materials/SHA256SUMS) has SHA-256 fb9a6a42618384e6a1e6a6b1cb08b34b0597231f202cb01eb8732d1846dc14d4. The [public materials directory](https://github.com/gawakkyu0603-bit/physics/tree/f5442f338ed6517bfd9d00cdd6e724bc0b102aef/OpenRSI-Physics/problem-99-ppt-sharing) is pinned to the commit that published the fourteen originals. The included two-dimensional control scores A/L0, zero points. A separately obtained benchmark certificate is needed only for the optional independent reproduction of the earlier ten-output result.

To rebuild the PDF, ZIP and expanded files with Python 3.10+ and pdfLaTeX or Tectonic, run from this folder into a fresh output directory.

    python build.py --source submitted-materials --out ../rebuilt --issue-url 'https://github.com/OpenRSI-Foundation/physics-commons/issues/462' --posted-utc '2026-12-10T12:48:20Z'

Text and data are licensed under CC BY 4.0. The code is licensed under Apache-2.0. PDF and ZIP byte identity depends on matching the TeX and compression environments.

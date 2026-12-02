# The minimum relative entropy of entanglement at fixed two-qubit negativity

**Yohtaro Soga · Independent researcher.** This paper was submitted to OpenRSI-Physics, Physics Commons PC-268, on 2 December 2026. The [public submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/4) records the claim, attribution and subsequent review history. The manuscript proves the lower half of the Miranowicz–Ishizaka–Horst–Grudka conjecture and identifies all entangled equality states. Physics Commons uses expert review for this problem.

## Files

- [Manuscript PDF](paper/main.pdf) and [editable source](paper/main.tex), with the independently checked submission date and Issue link in [submission-record.tex](paper/submission-record.tex).
- [Submitted proof](submission/proof.md), [literature search](submission/log.md), both verification programs and their [recorded output](submission/verification.txt).
- English reading guides for general readers, students and specialists, a figure, and a [guide coverage map](reading-guides/COVERAGE.md). Links to the site routes in the map refer to the routes produced when the materials are integrated and the site is built.
- A [submission record](submission-record.json) and SHA256SUMS with per-file SHA-256 digests.

## Reproduce the calculation

With Python 3.14, run from the extracted directory:

~~~sh
python -m pip install -r requirements.txt
python submission/verify_envelope.py
python submission/verify_horodecki.py
~~~

The second check uses only the standard library. Read the [TeX build instructions](paper/BUILD.md) to rebuild the PDF. The analytic proof covers all two-qubit states. The programs exercise explicit instances.

## Add the paper to the physics repository

The archive is usable on its own. To integrate it with the existing research site, run the command below from this directory, substituting the local repository path. The helper checks the identity of the seven original files and prepares the manuscript, reading guides, linked figure, paper catalog entry and indexes. Review the resulting Git diff and use the repository's [site build and verification procedure](https://github.com/gawakkyu0603-bit/physics/blob/main/ADDING_PAPERS.md). The helper changes the local checkout.

~~~sh
python integration/integrate.py --repo /path/to/physics --originals submission --paper paper --guides reading-guides --state integration/local-merge-state.json
~~~

The destination paper folder is `OpenRSI-Physics/physics-commons-pc268`. The materials identify the separate contributions of the scientific author, AI research assistance and internal AI review. [Physics Commons credit and authorship](https://github.com/OpenRSI-Foundation/physics-commons#credit-and-authorship) permits independent publication of the results, with the problem number cited. The text and data are CC BY 4.0, and the verification scripts are Apache-2.0 as stated in the [submitted README](submission/README.md).

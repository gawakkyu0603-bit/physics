# A one-party neighborhood of Fourier optimality for general CGLMP measurements

Yohtaro Soga · Independent researcher

Submitted to OpenRSI-Physics, Physics Commons PC-277, on 3 December 2026 at 08:39:59 UTC. [Public Issue #103](https://github.com/OpenRSI-Foundation/physics-commons/issues/103) · [Original submitted materials](https://github.com/gawakkyu0603-bit/physics/tree/1c8b15fa74cca32182ecd2f11a75ac76524edba1/OpenRSI-Physics/physics-commons-pc277)

For a maximally entangled pair of local dimension d, Fourier strategies are optimal if one party's two settings are within the specified radius of their common Fourier frame. The other party can use arbitrary POVMs. The result includes equality and convexification. Earlier global fixed-state POVM results cover dimensions up to eight. The all-dimensional global POVM problem remains open in this work.

- [Paper](paper/main.pdf) · [LaTeX source](paper/main.tex) · [Typesetting instructions](paper/BUILD.md)
- [Filed proof](filed-sources/proof.md) · [Prior work](filed-sources/literature.md) · [Independent review](filed-sources/independent-review.md)
- [General](reading-guides/pc277-general-en.html) · [Student](reading-guides/pc277-student-en.html) · [Expert](reading-guides/pc277-expert-en.html) reading guides. Each guide opens locally and links to the paper by page.
- [Official filing record](submission-record.json) · [File integrity manifest](SHA256SUMS)

Run these commands in the expanded archive directory with Python 3. The authors' numerical run used Python 3.14.7 and the NumPy and SciPy versions in the requirements file.

~~~sh
python -m pip install -r requirements.txt
python filed-sources/check.py
python filed-sources/reviewer_check.py
sha256sum -c SHA256SUMS
~~~

The reference transcripts contain [10 lines](filed-sources/verification.txt) and [13 lines](filed-sources/reviewer-verification.txt). Numerical rounding may vary by linear algebra library. The registered V1 checker requires two global Lean targets. Its local run reported valid=false because Solution.lean was absent and Lean was not invoked.

The files in filed-sources/ reproduce the ten original Git blobs. The paper and reading guides are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The Python verification programs and build script use the [Apache License, Version 2.0](filed-sources/LICENSE-APACHE-2.0.txt).

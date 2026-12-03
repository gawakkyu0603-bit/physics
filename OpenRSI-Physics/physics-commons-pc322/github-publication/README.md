# The smallest critical Kochen–Specker set two rays outside the Conway–Kochen alphabet

Yohtaro Soga · Independent researcher

Submitted to OpenRSI-Physics, Physics Commons PC-322 on 2026-12-03T09:35:09Z. [Official Issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/126). [Fixed primary materials](https://github.com/gawakkyu0603-bit/physics/tree/652bed2543b5dbb5fe497d2faaa3afa05ea758ab/OpenRSI-Physics/physics-commons-pc322)

A vertex-critical Kochen–Specker set having exactly two rays outside the 49-ray height-two integer pool requires at least 34 rays. The enclosed 34-ray example attains the bound even after optimization over the common frame. For the unrestricted real minimum the published bounds are 25 to 31.

- [Paper](paper/main.pdf) · [LaTeX](paper/main.tex) · [Build instructions](paper/BUILD.md)
- [Exact coordinates](filed-sources/rays.json) · [Proof and certificates](filed-sources/proof.md) · [Independent adversarial review](filed-sources/independent-review.md)
- [General](reading-guides/pc322-general-en.html) · [Student](reading-guides/pc322-student-en.html) · [Expert](reading-guides/pc322-expert-en.html) reading guides with local links to the paper
- [Filing record](submission-record.json) · [Reference transcript](filed-sources/verification.txt) · [Checksums](SHA256SUMS)

From the archive root run the reproducibility check with standard Python 3.10 or newer:

~~~sh
python -B filed-sources/check_result.py
sha256sum -c SHA256SUMS
~~~

The local official checker accepted the 34-ray witness at A/L1 with no improvement over the 31-ray unrestricted construction record. The included standard-library checker independently verifies the sharp restricted lower bound, all 34 deletion colorings and the frame obstruction. Original files in filed-sources/ are byte-identical to the eleven public primary objects. Text and data use [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/); the verification programs and build script use the [Apache License, Version 2.0](filed-sources/LICENSE-APACHE-2.0.txt).

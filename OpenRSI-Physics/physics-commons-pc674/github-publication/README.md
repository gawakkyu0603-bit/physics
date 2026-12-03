# PC-674 | Velocity correlations in a stationary gas of freely moving hard disks

Yohtaro Soga · Independent researcher

Submitted to OpenRSI-Physics on 3 December 2026 at 08:40:48 UTC. [Official Physics Commons Issue #105](https://github.com/OpenRSI-Foundation/physics-commons/issues/105) · [Original research files at the submitted revision](https://github.com/gawakkyu0603-bit/physics/tree/6de0387f71ff0512f29057da000d194d5a235472/OpenRSI-Physics/physics-commons-pc674)

If a stationary planar gas of noncolliding hard disks with the stated speed and symmetry assumptions exists, the configuration outside an arbitrarily large bounded region restricts a local velocity to a closed set with zero one-particle probability. A pair of small marked windows has a strong-mixing coefficient bounded below by a constant of order inverse distance. Existence remains open. The local official comparator returned valid=false and zero reward at its missing-Solution.lean check.

## Contents

- [Paper](paper/main.pdf) and [typesetting instructions](paper/BUILD.md).
- [Original analytical proof](filed-sources/proof.md), [prior work](filed-sources/literature.md), [independent review](filed-sources/independent-review.md), and [verification log](filed-sources/log.md).
- [General](reading-guides/pc674-general-en.html), [student](reading-guides/pc674-student-en.html) and [expert](reading-guides/pc674-expert-en.html) guide sources for the series website. Their paper-link templates are resolved by the site's build.
- [Submission record](submission-record.json) and [SHA-256 file manifest](SHA256SUMS). The original files under filed-sources are byte-identical to the pinned public revision.

## Reproduce the finite checks

From the extracted archive root, run the following. The first check uses only Python. The second uses NumPy for quadrature.

~~~sh
python filed-sources/verify.py
python -m pip install -r requirements.txt
python filed-sources/reviewer_check.py
~~~

Compare the output with [the main verification](filed-sources/verification.txt) and [the reviewer's output](filed-sources/reviewer-verification.txt). Their 8 and 6 lines respectively check rational closest-approach and projection identities, signed covariance enumeration, angular probabilities, disk-overlap corrections and bin endpoints. The mathematical proof treats the infinite, stationary process. The finite computations illustrate the identities it uses.

The paper, data and guides are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The two Python programs are licensed under [Apache 2.0](filed-sources/LICENSE-APACHE-2.0.txt). OpenAI Codex assisted with research, calculation, drafting and independent adversarial review.

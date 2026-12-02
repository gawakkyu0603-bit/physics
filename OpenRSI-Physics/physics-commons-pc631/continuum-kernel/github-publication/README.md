# An explicit Green kernel for the harmonic-chain covariance conjecture

Yohtaro Soga · Independent researcher

This analytical supplement was submitted to OpenRSI-Physics, Physics Commons PC-631, on 2 December 2026 at 11:21:47 UTC. [Submission on Issue 17](https://github.com/OpenRSI-Foundation/physics-commons/issues/17#issuecomment-7343813973) · [Original posted materials](https://github.com/gawakkyu0603-bit/physics/tree/c4fa30b5f8a979bc6ece6b957806603c4e465876/OpenRSI-Physics/physics-commons-pc631/continuum-kernel).

The [paper](paper/main.pdf) constructs the unique continuous inverse of the endpoint-constrained cosine form. It also evaluates the separate Green–Kubo spectral identity of Kundu et al. The microscopic stationary covariance limit and its universal multiplier remain open.

- [Manuscript and figure](submission/manuscript.md) · [TeX build instructions](paper/BUILD.md) · [Scientific sources](submission/references.md).
- [General guide](reading-guides/pc631-continuum-general-en.html) · [Student guide](reading-guides/pc631-continuum-student-en.html) · [Expert guide](reading-guides/pc631-continuum-expert-en.html).
- [Verification methods](submission/verification.md) · [Recorded results](submission/results.txt) · [Independent output](submission/reviewer-output.txt) · [Checksums](SHA256SUMS).

With Python 3.14.7, install the listed versions and run the two independent calculations. The 12 numerical lines in results.txt follow a one-line environment description. The separate high-precision calculation prints six lines. The figure can be regenerated in a working copy with the optional final command.

~~~sh
python -m pip install -r requirements.txt
python submission/check.py
python submission/reviewer-check.py
python submission/figure.py
~~~

Research text, figures and data use CC BY 4.0. Python programs use [Apache-2.0](submission/LICENSE-APACHE-2.0.txt). The [author and contribution statement](submission/README.md) records the AI assistance.

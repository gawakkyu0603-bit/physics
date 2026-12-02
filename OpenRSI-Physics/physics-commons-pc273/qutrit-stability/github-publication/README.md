# An exact logical qutrit under arbitrary small changes in two errors

**Yohtaro Soga · Independent researcher**

This paper was submitted to OpenRSI-Physics, Physics Commons PC-273, on 02 December 2026 at 13:14:22 UTC. The [public Issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/29#issuecomment-7346563396) records the submission and its review status.

## Read and reproduce the result

- [Paper](paper/main.pdf) · [LaTeX source](paper/main.tex) · [Build the paper](paper/BUILD.md).
- [Critical-size transversality](filed-sources/transversality.md) · [Explicit perturbation ball and recovery](filed-sources/ball.md) · [Research log](filed-sources/log.md) · [Prior results](filed-sources/transversality.md).
- [General reader's guide](reading-guides/pc273-qutrit-general-en.html) · [Student reader's guide](reading-guides/pc273-qutrit-student-en.html) · [Expert reader's guide](reading-guides/pc273-qutrit-expert-en.html). The packaged HTML guides open locally.
- [Public filing record](submission-record.json) · [Checksums for each file](SHA256SUMS).

From this directory run the commands below. The first script certifies the whole perturbation ball using rational arithmetic. The other two independently demonstrate and test the correcting frames and flagged channels. Small numerical residuals depend on the linear-algebra library. The recorded output is in [verification.txt](filed-sources/verification.txt).

~~~sh
python -m pip install -r requirements.txt
python filed-sources/certify_radius.py
python filed-sources/check_local.py
python filed-sources/check_independent.py
~~~

The filed-sources/ files are exact copies of the [materials associated with the official Issue](https://github.com/gawakkyu0603-bit/physics/tree/f96101ce7ab1d71437ae2a7e1804802de157bf4f/OpenRSI-Physics/physics-commons-pc273/qutrit-stability). Text and data are CC BY 4.0 and the Python programs are distributed under [Apache-2.0](filed-sources/LICENSE-APACHE-2.0.txt). The [original attribution](filed-sources/README.md) describes research and internal review assistance.

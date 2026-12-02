# Two endpoints of maximum relative entropy of entanglement at fixed two-qubit negativity

**Yohtaro Soga · Independent researcher**

This paper was submitted to OpenRSI-Physics, Physics Commons PC-268, on 02 December 2026 at 10:34:30 UTC. The [public Issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/21) records the submission and its review status.

## Read and reproduce the result

- [Paper](paper/main.pdf) · [LaTeX source](paper/main.tex) · [Build the paper](paper/BUILD.md).
- [Original proof](submission/proof.md) · [Research log](submission/log.md) · [Priority and comparison sources](submission/literature.md).
- [General reader's guide](reading-guides/pc268-upper-envelope-general-en.html) · [Student reader's guide](reading-guides/pc268-upper-envelope-student-en.html) · [Expert reader's guide](reading-guides/pc268-upper-envelope-expert-en.html). The packaged HTML guides open locally.
- [Public filing record](submission-record.json) · [Checksums for each file](SHA256SUMS).

From this directory run the commands below. The programs use NumPy and the Python standard library. They test the fixed-negativity faces, the small-negativity limiting argument and the strict upper estimate for mixed states near a Bell pair. Python 3.14.7 and NumPy 2.4.2 were used for the recorded output. The recorded output is in [verification.txt](submission/verification.txt).

~~~sh
python -m pip install -r requirements.txt
python submission/check_asymptotic.py
python submission/independent_stress.py
python submission/check_bell_end.py
~~~

The submission/ files are exact copies of the [materials associated with the official Issue](https://github.com/gawakkyu0603-bit/physics/tree/a636c21751a399fc82761b36fa62c02f292aabc5/OpenRSI-Physics/physics-commons-pc268/upper-envelope). Text and data are CC BY 4.0 and the Python programs are distributed under [Apache-2.0](submission/LICENSE-APACHE-2.0.txt). The [original attribution](submission/README.md) describes research and internal review assistance.

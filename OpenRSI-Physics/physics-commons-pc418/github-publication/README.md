# Local spin anisotropy in an SU(2)-invariant ladder at matched thermal energy

**Yohtaro Soga · Independent researcher**

This paper was submitted to OpenRSI-Physics, Physics Commons PC-418, on 02 December 2026 at 10:34:58 UTC. The [public Issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/22) records the submission and its review status.

## Read and reproduce the result

- [Paper](paper/main.pdf) · [LaTeX source](paper/main.tex) · [Build the paper](paper/BUILD.md).
- [Original proof](submission/proof.md) · [Research log](submission/log.md) · [Priority and comparison sources](submission/literature.md).
- [General reader's guide](reading-guides/pc418-spin-anisotropy-general-en.html) · [Student reader's guide](reading-guides/pc418-spin-anisotropy-student-en.html) · [Expert reader's guide](reading-guides/pc418-spin-anisotropy-expert-en.html). The packaged HTML guides open locally.
- [Public filing record](submission-record.json) · [Checksums for each file](SHA256SUMS).

From this directory run the commands below. The program checks the physical spin ladder, equilibrium comparison, energy-resolved preparations, finite-size formulas and level statistics. The largest full Gibbs computation includes twelve spins. Larger ladder entries in the scaling table use the proved closed forms. The launcher uses one OpenBLAS and OpenMP thread to match the recorded rounding of two Gibbs quadrupoles whose analytical value is zero. The recorded output is in [verification.txt](submission/verification.txt).

~~~sh
python -m pip install -r requirements.txt
python reproduce.py
~~~

The submission/ files are byte-for-byte copies of the [revised materials](https://github.com/gawakkyu0603-bit/physics/tree/ff603d4b4ca8054c1535660b56fcb26d89b49f20/OpenRSI-Physics/physics-commons-pc418). The [original submission](https://github.com/gawakkyu0603-bit/physics/tree/a636c21751a399fc82761b36fa62c02f292aabc5/OpenRSI-Physics/physics-commons-pc418) and the [review request](https://github.com/OpenRSI-Foundation/physics-commons/issues/22#issuecomment-7392265565) document the history of this edition. Text and data are CC BY 4.0 and the Python programs are distributed under [Apache-2.0](submission/LICENSE-APACHE-2.0.txt). The [original attribution](submission/README.md) describes research and internal review assistance.

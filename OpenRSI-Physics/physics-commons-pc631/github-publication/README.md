# A pointwise bath-temperature reduction for energy correlations in the harmonic momentum-exchange chain

**Yohtaro Soga · Independent researcher**

This paper was submitted to OpenRSI-Physics, Physics Commons PC-631, on 02 December 2026 at 09:33:26 UTC. The [public Issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/17) records the submission and its review status.

## Read and reproduce the result

- [Paper](paper/main.pdf) · [LaTeX source](paper/main.tex) · [Build the paper](paper/BUILD.md).
- [Original proof](submission/proof.md) · [Research log](submission/log.md) · [Priority and comparison sources](submission/literature.md).
- [General reader's guide](reading-guides/pc631-energy-correlations-general-en.html) · [Student reader's guide](reading-guides/pc631-energy-correlations-student-en.html) · [Expert reader's guide](reading-guides/pc631-energy-correlations-expert-en.html). The packaged HTML guides open locally.
- [Public filing record](submission-record.json) · [Checksums for each file](SHA256SUMS).

From this directory run the commands below. The momentum generator and separation checks use NumPy and SciPy. The independent two-site calculation uses exact fractions from the standard library. The package was tested with Python 3.14.7, NumPy 2.4.2 and SciPy 1.17.1. The finite-chain checks supplement the analytical thermodynamic-limit comparison. The recorded output is in [verification.txt](submission/verification.txt).

~~~sh
python -m pip install -r requirements.txt
python submission/moment_check.py
python submission/two_site_gramian.py
python submission/separation_audit.py
~~~

The submission/ files are exact copies of the [materials associated with the official Issue](https://github.com/gawakkyu0603-bit/physics/tree/80390e3c441637c88a716990f8ed46ada617dbcc/OpenRSI-Physics/physics-commons-pc631). Text and data are CC BY 4.0 and the Python programs are distributed under [Apache-2.0](submission/LICENSE-APACHE-2.0.txt). The [original attribution](submission/README.md) describes research and internal review assistance.

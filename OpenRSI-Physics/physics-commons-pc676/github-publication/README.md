# Minimum-work translation of a Brownian trap with unavailable center positions

**Yohtaro Soga · Independent researcher**

This paper was submitted to OpenRSI-Physics, Physics Commons PC-676, on 2 December 2026 at 08:47:15 UTC. The [submission and review record](https://github.com/OpenRSI-Foundation/physics-commons/issues/7) provides the current status. The result is a partial solution for an overdamped harmonic trap with a prescribed compact set of accessible center positions.

## Read the result

- [Manuscript PDF](paper/main.pdf) and [TeX source](paper/main.tex).
- [Submitted proof](submission/proof.md), [research log](submission/log.md), [prior literature](submission/literature.md), and [computational methods](submission/computation.md).
- [English guide for general readers](reading-guides/pc676-trap-positions-general-en.html), [student guide](reading-guides/pc676-trap-positions-student-en.html), and [expert guide](reading-guides/pc676-trap-positions-expert-en.html). These HTML files may be opened locally.
- [Machine-readable submission record](submission-record.json) and [per-file SHA-256 hashes](SHA256SUMS).

## Reproduce the calculation

With Python 3.11 or later, run the commands below from this directory. The solver and first check use the standard library. The independent timing optimization requires NumPy and SciPy; the pinned versions in requirements.txt were tested with Python 3.14.7.

~~~sh
python submission/check.py
python -m pip install -r requirements.txt
python submission/independent-optimal-control-check.py
~~~

The files in the submission/ directory reproduce the [revised primary materials](https://github.com/gawakkyu0603-bit/physics/tree/6a8218c3d427e023aabeff4ff041c9b087c4a40e/OpenRSI-Physics/physics-commons-pc676). The [first submission](https://github.com/gawakkyu0603-bit/physics/tree/919ca2c1c06c6f6abe1ea9ac99fca5c41972d029/OpenRSI-Physics/physics-commons-pc676) and [organizer’s revision request](https://github.com/OpenRSI-Foundation/physics-commons/issues/7#issuecomment-7388815149) preserve the review history. The original Issue date above is unchanged. The revised theorem takes the endpoints to be the extreme admissible positions, and the finite-switch infimum agrees with the attained BV minimum. See the [paper build instructions](paper/BUILD.md), [revised proof](submission/proof.md), and [source attribution](submission/README.md). Text and output data are CC BY 4.0. Code is Apache-2.0.

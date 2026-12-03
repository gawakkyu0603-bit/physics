# Minimum-work translation of a Brownian trap with unavailable center positions

**Yohtaro Soga · Independent researcher**  
Partial result for [Physics Commons PC-676](https://openrsi.foundation/openrsi-physics/#commons/p/PC-676).

Suppose a harmonic optical trap can be positioned on several bands or only at selected points. The initial and final centers are the minimum and maximum of the compact allowed set. In translated coordinates these endpoints are $0,L$ and $K\subseteq[0,L]$. Driving slowly can still require positive work. The limiting mean work is half the stiffness times the sum of the squared forbidden-gap lengths. At every positive finite duration one scalar equation constructs an attaining bounded-variation (BV) motion. Restricting to finitely many switches retains the same infimum by finite-staircase approximation; for infinitely many gaps exact finite-switch attainment is not asserted. It permits reversal and pauses when comparing the candidate against other protocols.

The model has one spatial dimension, constant stiffness and mobility, and an initially equilibrated overdamped particle. With inward accessible intervals at both ends of $[0,L]$ the finite-time minimum in a specified range depends only on the gap lengths and total accessible length. The general potential-family problem remains open.

- [Proof and worked examples](proof.md)
- [Prior results and literature search](literature.md) · [Research and validation log](log.md)
- [Solver, input format and reproduction instructions](computation.md) · [Reference output](results.txt)

Run `python check.py` in this directory with Python 3.11 or later. The standard-library solver handles finite unions of closed intervals, including isolated points; the proof includes arbitrary compact sets. For the independent timing and reversal comparisons, install NumPy and SciPy and run `python independent-optimal-control-check.py`. The work log gives the tested versions.

The author is credited as solver. OpenAI Codex assisted with research, proof development, programming, and independent internal review. The [CC BY 4.0 license](https://creativecommons.org/licenses/by/4.0/) applies to the text and data. The three Python programs use the [Apache License 2.0](LICENSE-APACHE-2.0.txt).

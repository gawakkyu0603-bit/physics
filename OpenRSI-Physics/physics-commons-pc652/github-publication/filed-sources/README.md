# Systematic and random Ising updates on star forests

Yohtaro Soga · Independent researcher · 3 December 2026

The [proof](proof.md) gives a uniform comparison in individual site updates. On any finite disjoint union of stars with arbitrary heterogeneous finite nonnegative couplings, a fixed repeated sweep costs at most eight times as many updates as random scanning to reach worst-case total-variation distance \(1/4\). The [comparison with previous work](literature.md) credits the single-star result and the general counterexample claim in [Issue #36](https://github.com/OpenRSI-Foundation/physics-commons/issues/36). The optimal constant for star forests remains open.

From this directory, with Python 3 and NumPy installed, run:

~~~sh
python verify_star_forest.py
python verify_discrete.py
~~~

Compare the printed output with [verification.txt](verification.txt). The first program evaluates finite-state mixing times and local sweep identities. The second checks the fixed-budget moment inequalities, the sweep density and integer rounding. [Independent mathematical review](independent-review.md) · [Research and verifier record](log.md).

The linked files and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/); source programs are licensed under [Apache-2.0](LICENSE-APACHE-2.0.txt). OpenAI Codex assisted with derivation, computation, writing, literature searches and adversarial review.

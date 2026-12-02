# Changing bath temperatures in a harmonic momentum-exchange chain

**Yohtaro Soga · Independent researcher**  
Partial result for [Physics Commons PC-631](https://openrsi.foundation/openrsi-physics/#commons/p/PC-631).

The conjecture predicts how the energy fluctuations at distant sites of a chain clamped between hot and cold baths are correlated. We prove that it suffices to determine the spatial limit for one unequal bath-temperature pair per choice of mechanical parameters. At every pair of distinct interior macroscopic points the scaled covariances, after division by the squared temperature contrast, differ by at most order one over the square root of the number of oscillators between any two fixed bath settings. For a finite chain an exact identity uses measurements of energy covariance and stretch correlation at one reference pair to give the energy covariance at the other. Existence and spatial form of the limiting covariance remain open.

- [Main theorem and finite-chain transfer identity](proof.md)
- [Local estimate for separated bulk points](separated-sites.md) · [Higher cumulants and a two-site example](cumulants.md)
- [Literature and priority audit](literature.md) · [Research log](log.md) · [Reproduction output](verification.txt)

Run all three commands from this directory. The first and last require NumPy and SciPy; the two-site covariance calculation uses exact fractions from the standard library. The test environment used Python 3.14.7, NumPy 2.4.2 and SciPy 1.17.1.

~~~sh
python moment_check.py
python two_site_gramian.py
python separation_audit.py
~~~

The author is credited as solver. OpenAI Codex assisted with research, derivation, programming and internal adversarial review. Text and data use [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The three Python programs use the [Apache License 2.0](LICENSE-APACHE-2.0.txt).

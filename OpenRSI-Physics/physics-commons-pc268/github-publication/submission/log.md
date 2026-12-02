# PC-268 work log and priority search

2 December 2026. Checked the public Physics Commons founding record PC-000268, whose verification field is `expert`. The task asks for the relative entropy of entanglement (REE) of general two-qubit inputs. Its current expert record lists known partial progress. The benchmark examined here, minimization at fixed negativity, constrains the state-by-state value. The paper's parameter ν is half the normalization N in the 2004 and 2008 sources.

## Related primary literature

- The Vienna problem and the 2005 collection specify the unresolved general forward formula. [IQOQI Problem 8](https://oqp.iqoqi.oeaw.ac.at/qubit-formula-for-relative-entropy-of-entanglement/) and [Krüger and Werner, 2005](https://arxiv.org/abs/quant-ph/0504166).
- Miranowicz and Grudka explicitly describe the Bell-diagonal lower envelope as a conjecture supported by a sample of 100,000 states. The source treats the Bell-diagonal value analytically. Their Fig. 1(b) and the paragraph after Eq. (15) distinguish this from proof of the global minimum. They refer back to the early version of the preprint subsequently expanded in 2008. [Miranowicz and Grudka, J. Opt. B 6 (2004), arXiv PDF p. 4](https://arxiv.org/pdf/quant-ph/0409153).
- Miranowicz, Ishizaka, Horst and Grudka study fixed-negativity extrema, including a rank-two Bell-diagonal stationarity calculation, Sec. VI.A, Eq. (47). Their Sec. III also gives known Horodecki-state expressions used in the verification. The checked extremality calculation is local. [Phys. Rev. A 78, 052308 (2008)](https://arxiv.org/pdf/quant-ph/0409009).
- The 2015 treatment uses the Bell-diagonal curve in comparisons and gives the curve explicitly in Appendix B.4. This prior use rules out claiming discovery of the curve itself. We found no derivation of a global bound in that section. [Miranowicz et al., Phys. Rev. A 92, 062314 (2015)](https://arxiv.org/pdf/1507.08587).
- The known closest-state inverse construction supplies independently known REE values on full-rank non-Bell-diagonal test states. It maps a boundary separable state to states minimized by it. [Miranowicz and Ishizaka, Sec. II](https://arxiv.org/pdf/0805.3134) and [Friedland and Gour](https://arxiv.org/pdf/1007.4544).
- Quantitative witness methods and analytic solutions for product numerical ranges of two-qubit circulant matrices both predate this argument. We specialize the product-vector calculation to the exponential of the partial transpose of a rank-one projector. The step comparing its largest product expectation to cosh(t/2) and the resulting REE inequality is important for the priority claim. [Gühne, Reimpell and Werner](https://arxiv.org/pdf/0802.1734) and [Jurkowski, Rutkowski and Chruściński](https://arxiv.org/pdf/1410.2732).
- The binary-measurement equality argument uses the Petz recovery map. [Petz](https://arxiv.org/pdf/quant-ph/0209053) and [Junge et al., introduction, Eq. (5)](https://arxiv.org/pdf/1509.07127).
- Section 1 of the proof places the witness calculation in the quantitative-witness approach of [Eisert, Brandão and Audenaert](https://arxiv.org/pdf/quant-ph/0607167). The separability steps use the two-qubit PPT criterion of [Horodecki, Horodecki and Horodecki](https://arxiv.org/abs/quant-ph/9605038).
- Other related questions distinguish constraints based on Bell nonlocality, partial-transpose distance, or subsystem energies from minimization of Umegaki REE at fixed negativity. [Horst et al., abstract](https://arxiv.org/abs/1301.2969), [Ganardi et al., introduction and Sec. IV](https://arxiv.org/pdf/2111.11887), [Laverick et al., abstract and introduction](https://arxiv.org/pdf/2603.16225).

Searched the web and arXiv-oriented literature index for English combinations of “relative entropy of entanglement”, “fixed negativity”, “minimum”, “lower envelope”, “Bell-diagonal extremality”, “conjecture”, “quantitative entanglement witnesses”, “negative eigenvector”, “product numerical range” and “partial transpose exponential”. Examined the papers above and relevant reference chains. An [OpenAlex forward-citation query for the 2004 and 2008 journal papers](https://api.openalex.org/works?filter=cites%3AW2143304131%7CW2151328270&per_page=200&select=id,display_name,doi,publication_year) returned 117 records, including one with a missing title. This was a bibliographic screen followed by selected paper checks, not full-text examination of every citing work. These searches did not locate a previous proof of the global inequality for all inputs, the converse identifying all entangled equality states, or the explicit strict Schmidt-weight refinement. Unindexed or differently worded results can exist.

## Derivation and validation

Initially examined the inverse closest-separable-state equations and local expansions near a smooth PPT boundary. The variance of a rank-one partial-transpose witness on the exposed separable face suggested a stronger global route. We measured this witness, used the classical exponential tilt, computed the maximum of its exponential over product vectors, and compared it with cosh(t/2). This avoided an optimization over unknown closest states. We then checked equality in each inequality and used binary measurement recovery to classify entangled saturators.

Python 3.14.7, NumPy 2.4.2 and SciPy 1.17.1. Run `python verify_envelope.py`. The 128 full-rank tests use seed 268 and the cited inverse formula to construct input states whose closest separable states are known. The scale of each perturbation is sampled between 5% and 95% of the value at which the input reaches the positivity boundary. The tests compare double-precision values.

```text
Product maxima checked: 49
Highest relative discrepancy: 4.440892099e-16
Saturating Bell mixtures checked: 25
Horodecki r=2/3, n, p, envelope, refined, exact: 0.2060113296 0.7236067977 0.1261819116 0.1513230750 0.2516291674
Known exact REE inputs: 128
Smallest exact-minus-refined gap (bits): 6.584920202e-05
Range of refinement gain (bits): 4.573275025e-05 0.01302643157
```

An internal reviewer tested whether the product-vector maximum could be replaced by the smaller expression cosh(t√pq). That shortcut fails for unbalanced Schmidt weights. Section 2 retains both branches of the exact maximum. An independently written 85-digit implementation (`python verify_horodecki.py`) compared the two lower bounds with the known relative entropy on 1,007 rank-two states, including weights within 10⁻¹⁰ of the endpoints. The example at equal mixing gives 0.03116599429 bits for the envelope, 0.04664348733 bits for the refined bound and 0.12255624892 bits for the exact value. The reviewer requested explicit attribution of the conjecture, the factor of two between negativity conventions and the scope of Eq. (35). These appear in the opening of the proof.

OpenRSI assigns PC-268 to expert review. The mathematical proof is in [proof.md](proof.md). Both sets of numerical checks can be repeated from the commands in [README.md](README.md).

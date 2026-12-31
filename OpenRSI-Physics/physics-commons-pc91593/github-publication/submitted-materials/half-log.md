# PC-91593. Strengthened one-shot bound

The standalone argument is in half.md. It applies to the product-basis input and output marginals in (1) and leaves the unrestricted question open. The source comparison is with [George, Berta and Tomamichel, arXiv:2612.34883](https://arxiv.org/abs/2612.34883) (GBT), [the original question](https://github.com/OpenRSI-Foundation/physics-commons/issues/15778), and the related sampling and coherent communication references cited in the proof.

## Record, 2026-12-31 UTC

- 14:53–14:59. Checked GBT's one-shot model and simulation criterion. The precise adaptive converse used here is Lemma 6.2, also applied at the start of §6.2 on p. 56. Theorems B.6 and B.7 evaluate the classical NS information quantity. A preliminary coherent reduction via a cut bound and separate rejection sampling gave a factor $(1-e^{-1})/2$.
- 14:59–15:02. Improved the subset estimate with a weighted harmonic bound on the compressed effect. Fitting the bound directly to the probability of hitting a set with $M$ proposals removes the separate rejection loss. The final factor $M/(2M-1)$ is a guaranteed ratio. This does not establish its optimality. Positivity of the fidelities in the logarithmic comparison is automatic, since both parties can replace their registers by maximally mixed states independently of the source. The resulting overlap is a positive multiple of $\operatorname{Tr}\rho_R^2$.
- 15:02–15:04. Checked exact list flows, all cuts in the finite test family, and the coherent index protocol. The tests include singular proposal effects and noncommuting pairs of effects.

## Reproduction

Run **python -I -B check-half.py** using Python 3 with only the standard library. The coherent test matrices act on the equal-label input space and give an orthogonal matrix of amplitudes. The proposal probabilities are the squared entries. For each subset the script checks positive semidefiniteness by principal minors, enumerates ordered lists, and computes a flow after combining lists with identical label supports. The latter preserves all cuts and feasible output distributions, since each aggregate assignment can be split in proportion to its original list masses. Cases labelled “unit-factor failures” refer to failure of the unscaled cut estimate for the fixed proposal. They are not separations of the two resource models. Finite tests supplement the proof.

```text
exact list flows 97
subset checks, singular D, noncommuting L and D, unit-factor failures (1154, 313, 840, 258)
coherent index checks 1365
```

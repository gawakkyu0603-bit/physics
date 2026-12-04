# OSTQD_TYPEIII_COMB (Lean 4.36.0 Formalization)

Machine-checked algebraic and finite-dimensional operator cores for:
*Infinite-Dimensional Type II/III Relative-CPL Rigidity, Multi-Step Process-Tensor Combs,
Covariant Operator-Valued Riesz Decompositions, and Large-$N_{\mathrm{BH}}$ Planar Yang–Mills–Yukawa Effective Thermal Baths*.

## Toolchain
- Lean: `leanprover/lean4:v4.36.0`
- Mathlib4: `v4.36.0` (`fc4f59e577feb1a4956671bc04ac18aaaf8cd842`)

## Modules (66 Audited Public Declarations, 0 `sorry`, 0 Custom Axioms)
1. `OSTQD_TYPEIII_COMB/InfiniteDimSpectralObstruction.lean` (25 declarations)
2. `OSTQD_TYPEIII_COMB/ModularCPLTradeoff.lean` (6 declarations)
3. `OSTQD_TYPEIII_COMB/MultiStepCombHierarchy.lean` (7 declarations)
4. `OSTQD_TYPEIII_COMB/CovariantRieszMatrix.lean` (12 declarations)
5. `OSTQD_TYPEIII_COMB/GFFCombClosedForm.lean` (16 declarations)
6. `OSTQD_TYPEIII_COMB/AxiomCheck.lean` (exhaustive `#print axioms` audit)

## Reproduction
```bash
lake exe cache get
lake build OSTQD_TYPEIII_COMB
lake env lean OSTQD_TYPEIII_COMB/AxiomCheck.lean
```

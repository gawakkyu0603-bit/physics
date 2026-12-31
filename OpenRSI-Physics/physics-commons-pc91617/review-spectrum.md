# Review of the prescribed-spectrum asymptotic

|File|SHA-256|
|---|---|
|[spectrum.md](spectrum.md)|8ECA9DB496093FE19AA08500BDC9D710BCCBFE6474AD6DF72D4972152457C0A6|
|[proof.md](proof.md)|37A3111E7EBB7FED9BC1C16F983AC75718DD9EA180C6B4F13EB82DE0F129706C|

**Assessment.** The two-sided estimate and its interpretation at fixed equality phases hold. The threshold in the lower bound is uniform but nonconstructive. The exact small-impurity cost table applies at fixed equality phases. Its radius of validity need not be uniform as phases approach intersections. The proof keeps these quantifiers separate.

## Scope and earlier results

I compared [Shen, #16058, §6 of the fixed proof](https://github.com/Brandon3555-ops/pc91617-four-bits/blob/b7597e3ec579a7669be24db66f3c74e44335de69/proof.md), [*Seven Bits*, Chinese §20](https://github.com/huangliangmengdie/seven-bits-mubs/blob/156ee2bb6664441c9cda2acfefb94ffc65d6c08e/Chinese/more.typ), and [Cao, #16068, §§4 and 6 of the fixed proof](https://github.com/gitchw/physics-commons-contributions/blob/bafeea1f4b1666c656efad54eb7bcb38b8837c93/pc91617/proof.md). The pure equality cases and the fact that any equality distribution has uniform support with product of sizes 16 are already covered by the first two sources. The third uses support leakage to derive the phase-only asymptotic. Its equation (11) already confines the three nonzero eigenvalues at equality to 2 and 3. The multiplicities follow from the trace and the support sizes listed there. The additional conclusion here concerns joint phase and prescribed-spectrum variation, including mixed-state costs even at exact phase equality. I found no prescribed-spectrum optimization of this kind in those passages.

## Verification

- The possible support sizes, up to order, are $(4,4,1,1)$, $(4,2,2,1)$, and $(2,2,2,2)$. Their counts are 96, 1728 and 1296. For each choice, relaxation to doubly stochastic overlaps is exact because the minimizing permutation is realized by a unitary, also with spectral multiplicities.
- For each setting the upper entropy estimate drops the lost inside entropy, bounds the outside entropy by two, and charges the split cost. The linear coefficient is at most $2+\log_2 e+2<6$. Zero outside probability needs no outside conditional distribution.
- In the lower estimate the inside distributions need not be jointly physical. Only the original distributions use the bound $\sum Q_2\ge4$ in the companion proof. I checked the pair assignments and that the proof uses the quadratic binary bound at both stages in these precise pairs. The real-correlation subtraction, the increasing branch of the eigenvalue comparison and the perspective argument permit zero probabilities and mixed states. On the probability simplex the derivative of the label term costs at most two in sum norm. Centering the other four partial derivatives by subtracting two bounds their contribution by another two. Interpolation in the interior followed by continuity covers the boundary. Renormalization thus costs $8L$, and reweighting by inside probabilities costs $2L$.
- A subsequence of minimizing density matrices and phases with $u\to0$ has an equality limit by the upper bound and compactness. The leakage minimum over finitely many choices is continuous, so every such subsequence has $L_*\to0$. On $0<L<2^{-10}/e$ the function $f(L)-10L$ increases. This proves the claimed uniform implication without requiring the spectrum to be simple or a fixed equality type.
- For a midpoint, both matching supports are precisely its two-vertex coordinate plane. This includes an edge whose own phase is free, because both outputs of that edge are selected. Traces of pairwise products of the three distinct support projections equal one, giving orthogonal residual lines. In the imaginary case the two sign-change directions are orthogonal by equal masses and crossing matchings. Ordered pairing with the three resulting spectra gives exactly the listed costs.

**Finite cross-check.** I enumerated all 3,120 support choices at each of five phase tuples. I formed $4G_E$ from the original columns, used traces of its first four powers and Newton identities to detect singularity, then checked those traces against the spectra in the table. These examples use Gaussian-integer entries, with all integer components of intermediate matrix powers exactly representable in binary64. The counts below refer to support choices.

|Phases|$(0,2,2,2)$|$(0,2,3,3)$|$(0,2,2,3)$|
|---|---:|---:|---:|
|$(1,1,1,1,1)$|4|12|0|
|$(i,i,i,i,i)$|0|0|2|
|$(1,i,i,1,1)$|0|4|0|
|$(i,1,i,1,i)$|1|0|0|
|$(1,i,i,i,i)$|0|0|0|

Coordinator note. The reviewed TeX had SHA-256 E4D310D0EE12BC4EE91AB1F118F6A30E3A7A11B94CFDA46741A1C3B08A2EAC73. A space was inserted after the colon in the definition of Q to avoid a drive-path false positive. The table lists the distributed version.

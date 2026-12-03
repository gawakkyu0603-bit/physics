# Relative entropy at fixed two-qubit negativity under regularization and measurement

**Yohtaro Soga · Independent researcher**

Consider a two-qubit state of fixed positive negativity. Its known single-copy minimum is attained by locally Bell-diagonal states. Could a different state reach it if the comparison is optimized jointly across many copies? The regularized minimum has exactly the same minimizing states. At zero negativity every separable state attains zero. A two-copy perturbation detects a positive gap even for states whose optimized one-copy measured divergence equals the minimum. For a joint state of many pairs, the sum of the marginal lower values is sharp and the finite equality cases admit an explicit construction. The accepted result in [Issue #4](https://github.com/OpenRSI-Foundation/physics-commons/issues/4#issuecomment-7379776037) concerns the original single-copy question.

[Finite correlated equality](finite-equality.md) · [Regularized equality and quantitative gap](regularized-equality.md) · [One-copy measured optimizer](measured-equality.md) · [Sources and prior-theorem derivation](literature.md)

## The lower bound for disjoint marginals

Let Ω be any joint density operator of m qubit pairs AᵢBᵢ. Entanglement is evaluated across the laboratories A₁⋯Aₘ : B₁⋯Bₘ. Write ρᵢ for the i-th two-qubit marginal and νᵢ=(‖ρᵢ^Γ‖₁−1)/2 ∈ [0,1/2]. Set f(ν)=1−h₂(1/2+ν) bits. Define R(Ω)=inf D₂(Ω‖τ) over positive τ with ‖τ^Γ‖₁≤1, where D₂ is the ordinary Umegaki trace formula with a possibly subnormalized reference. Then

    R(Ω) ≥ Σᵢ f(νᵢ).

The minimum over all joint inputs with these prescribed marginal negativities is exactly this sum. This applies also to the PPT-relative entropy and separable relative entropy E_R, and to the regularization of each of the three quantities. The state Ω can contain arbitrary correlations between pairs. No general statement about additivity of these measures on individual states is required.

## Proof via partial transpose of an exponential witness

Use natural logarithms through the proof. Each entangled two-qubit marginal has one negative eigenvalue −νᵢ of ρᵢ^Γ. Its unit eigenvector vᵢ supplies Wᵢ=(|vᵢ⟩⟨vᵢ|)^Γ with Tr ρᵢWᵢ=−νᵢ. Uniqueness follows because any two-dimensional subspace of two qubits contains a product vector, on which the partially transposed state has nonnegative expectation. A zero-negativity pair may simply be omitted, with parameter tᵢ=0.

For any finite nonnegative parameters tᵢ, measure the commuting Wᵢ. The measured distributions of Ω and τ need not factor. Classical relative entropy against a tilted version of the measured τ yields

    (ln 2) D₂(Ω‖τ) ≥ Σᵢ tᵢνᵢ − ln Tr[τ ⨂ᵢ exp(−tᵢWᵢ)].

This follows by normalization of the tilted law and nonnegativity of its classical divergence. For a subnormalized τ one may first apply data processing to τ/Tr τ, then subtract ln Tr τ. A vanishing denominator or missing support is handled by infinite divergence. Hölder duality under partial transposition bounds the last trace from above by ∏ᵢ ‖[exp(−tᵢWᵢ)]^Γ‖∞.

Here is the bound on one factor, including its strictness. Choose Schmidt coordinates v=√p|00⟩+√q|11⟩ with p≥q. Let z=p−q, h=2√(pq), s=t/2 and c=cosh s, so z²+h²=1. Up to local unitary conjugation, the partial transpose of X=exp(−tW) consists of two singletons cosh(sh) and the real block

    [[A, −sinh(sh)], [−sinh(sh), B]],   A=exp(−s(1+z)), B=exp(−s(1−z)).

The singletons are bounded by c. The block has positive trace, so its eigenvalue of greatest absolute magnitude is its largest eigenvalue. Both diagonals of cI minus the block are nonnegative. Its determinant is

    (cosh(2s)−cosh(2sh))/2 − (1+exp(−2s))(cosh(sz)−1).

Indeed 2c exp(−s)=1+exp(−2s). Termwise comparison of Taylor coefficients using (h²+z²)ʲ≥h²ʲ+z²ʲ for j≥1 gives cosh(2s)−cosh(2sh)≥cosh(2sz)−1. Thus the determinant is at least

    (cosh(sz)−1)(cosh(sz)−exp(−2s)) ≥ 0.

This proves ‖X^Γ‖∞≤cosh(t/2). For t>0 and p≠q both the block and the singletons have strictly smaller norm. Inserting this uniform estimate, each tν−ln cosh(t/2) optimizes at t=ln[(1+2ν)/(1−2ν)]. The resulting value is (ln 2)f(ν), with t→∞ at ν=1/2 and t=0 at ν=0. Nonmaximal Schmidt coefficients of *any* negative marginal eigenvector make the uniform bound strict at positive interior ν. An explicit strengthened bound follows by replacing cosh(s) by the maximum of cosh(sh) and (A+B+√((A−B)²+4sinh²(sh)))/2.

For attainability choose independently on each pair a rank-two Bell-diagonal state with probabilities 1/2+νᵢ and 1/2−νᵢ on the two Bell states Φ⁺,Φ⁻. Its negativity equals νᵢ. The comparison state that assigns 1/2 to each is the separable mixture of |00⟩ and |11⟩. On the tensor product, evaluation of the commuting divergence against the product of these trial states gives exactly Σᵢf(νᵢ). Every separable reference is a feasible Rains reference, so all three minima coincide. Applied to Ω raised to any tensor power, the lower estimate holds per copy. The same saturating product therefore establishes the regularized minima. No classification of all regularized minimizers is required.

## A stronger eigenvector-dependent version for separable references

Let h_sep(X) be the maximum of the expectation of X on a pure product vector. In a Schmidt frame the exponential X above has just one pair of negative off-diagonal entries. A phase change on a single qubit flips both signs, giving X entrywise nonnegative. For such an X the product support satisfies h_sep(X⊗Y)=h_sep(X)h_sep(Y) for arbitrary Y≥0, including regrouping the laboratories. This is the bipartite instance of Zhu–Chen–Hayashi's Theorem 5. To check it directly, expand laboratory vectors as Σᵢ|i⟩uᵢ and Σⱼ|j⟩vⱼ. By Cauchy–Schwarz for Y≥0 each matrix element of Y between their product components has absolute value at most h_sep(Y)‖uᵢ‖‖uₖ‖‖vⱼ‖‖vₗ‖. The nonnegative entries of X allow summation into its expectation on the normalized nonnegative vectors with components ‖uᵢ‖ and ‖vⱼ‖. Separate maximizing vectors give the reverse inequality. [Zhu, Chen and Hayashi, Theorem 5](https://arxiv.org/pdf/1002.2511)

Consequently the bound for E_R(Ω) permits replacing the full operator norm above by h_sep(X) site by site. In the accepted result, writing k=√pq and T=exp(tk), this equals max{cosh(tk),(T²−AB)/(2T−A−B)} at t>0. This latter formula is from the single-pair contribution. The grouped bipartite product norm, which permits entanglement inside each laboratory, is the extra issue addressed here. [Accepted single-pair result, §2](https://github.com/OpenRSI-Foundation/physics-commons/issues/4)

The sharper single-pair separable support also bounds the joint Rains problem by an independent published support-function route. Its derivation and priority are given in [the literature comparison](literature.md).

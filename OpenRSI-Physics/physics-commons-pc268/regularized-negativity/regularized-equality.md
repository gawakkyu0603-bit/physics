# A reusable two-copy witness characterizes all regularized single-pair minimizers

For a two-qubit density operator ρ of negativity 0<ν<1/2, its regularized Rains relative entropy equals f(ν)=1−h₂(1/2+ν) **if and only if both single-qubit marginals are maximally mixed**. The same criterion holds for regularized PPT-relative entropy and regularized separable relative entropy. Equivalently, the minimizing states are precisely the local-unitary images of Bell-diagonal states. At ν=0 all states with that negativity are separable. At ν=1/2 the only states are local-unitary images of a Bell state. The separate finite-system result describes arbitrary correlated minimizers at fixed lists of strictly interior marginal negativities. The proof below classifies all regularized minimizers for a *single pair repeated independently*.

Bell-diagonal inputs attain their fixed-negativity binary value at each tensor power by the usual commuting separable reference. If the negative partial-transpose eigenvector of ρ has unequal Schmidt coefficients, the strict spectral estimate in [the marginal theorem](proof.md) gives an explicit gap at a single site that repeats at every tensor power. It remains to treat maximally entangled negative eigenvectors.

## Reduction by local rotations and averaging

Take v=Φ⁺=(|00⟩+|11⟩)/√2, P=|s⟩⟨s| for the singlet s=(|01⟩−|10⟩)/√2, and W=(|v⟩⟨v|)^Γ=I/2−P. Let F=Tr ρP=1/2+ν and r=F/(1−F)>1. Write the real Pauli data of ρ as local Bloch vectors a⃗,b⃗ and a real 3×3 matrix C. Acting with 4ρ^Γ on v is equivalent, by column/row vectorization of the identity, to the Pauli matrix expansion

    (1+Tr C)I + Σₖ [aₖ+bₖ+iΣᵢⱼ Cᵢⱼ εᵢⱼₖ]σₖ .

The real and imaginary coefficients of the Pauli part must vanish. Thus b⃗=−a⃗ and C is symmetric. If a⃗=0 both marginals are maximally mixed, and diagonalizing the correlation matrix by local proper rotations gives a Bell-diagonal state. Otherwise apply a common rotation on the two physical qubits to align a⃗ with the positive z direction. Average over simultaneous physical z rotations. This average is a mixture of local unitaries. It preserves v under partial-transpose conjugation and preserves P, ν and the local Bloch vectors. Its output, denoted by ρ₀, has the form

    [[a, 0, 0, 0], [0,b,−j,0], [0,−j,c,0], [0,0,0,a]],
    b+c=1−2a,     j=a+ν,      d=(b−c)/2=|a⃗|/2>0.

The corner diagonals are equal because a⃗+b⃗=0, and j is real because C is symmetric. The spectral conditions are a≥0, b,c≥0 and bc≥j². Under this local unitary average the Rains quantity cannot increase: the average preserves positivity and the partial-transpose trace-norm constraint by convexity, and relative entropy obeys data processing. Apply the same channel independently to each copy, so it is enough to prove the gap for ρ₀.

## Variational witness and its first derivative

Use natural logarithms and the operator norm. For any positive definite Y on two pairs,

    2 ln(2) R∞(ρ₀) ≥ Φ(Y) := Tr (ρ₀⊗ρ₀) log Y − log ‖Y^Γ‖∞ .

Measure Y, apply the classical tilted-law bound for any positive PPT′ reference, and use partial transposition to control its moment. Repeating the *same* Y on k disjoint two-copy blocks gives k times this lower certificate for 2k copies. The subadditive Rains sequence has the same regularized limit along even powers. Thus a strict improvement of this objective over 2 ln(2) f(ν) gives a strict asymptotic gap.

Set T=I+(r−1)P and Y₀=T⊗T. The objective at Y₀ is exactly 2 ln(2)f(ν). Write t₀=(|01⟩+|10⟩)/√2, u=(|00⟩−|11⟩)/√2, K=|s⟩⟨t₀|, and ρ₂=ρ₀⊗ρ₀. The off-diagonal part of ρ₀ between the T eigenvalues r and 1 is d(K+K†). The diagonal part consists of F on s, J=(b+c)/2−j on t₀ and a on each corner. Differentiating the matrix log at a positive diagonal matrix multiplies each ij entry by the divided difference (ln xᵢ−ln xⱼ)/(xᵢ−xⱼ), with the diagonal continuation 1/xᵢ.

Let χ=ln(r)/(r−1), H=Dlog(T)[ρ₀]. Its singlet diagonal equals F/r=1−F, whereas its t₀ diagonal equals J=1−2a−F. The only off-block terms are χd(K+K†). Direct partial transposition gives H^Γv=0: its even corner block has diagonal a and off-diagonal −(F/r−J)/2=−a. Further, K^Γv=u/2 and (K†)^Γv=−u/2.

Compare Dlog(Y₀)[ρ₂] with H⊗H. Entries in which either factor is block diagonal agree, because the divided difference of log at λx,λy is its divided difference at x,y divided by λ. Four off-diagonal tensor terms remain. Their coefficients in Dlog(Y₀)[ρ₂], after dividing by d², are

| Terms | Eigenvalues at the two ends | Coefficient |
|---|---|---|
| K⊗K and K†⊗K† | r² and 1 | c₊=2 ln(r)/(r²−1) |
| K⊗K† and K†⊗K | r and r | c₋=1/r |

All four coefficients in H⊗H are χ². Since H^Γv=0, contraction between u⊗u and v⊗v leaves exactly d²(c₊−c₋)/2. Put G=|uu⟩⟨vv|+|vv⟩⟨uu|, abbreviating tensor products. Self-adjointness of Dlog(Y₀) under the trace inner product gives

    d/dε Tr ρ₂ log(Y₀−εG^Γ) at ε=0
       = −Tr[Dlog(Y₀)[ρ₂]]^ΓG
       = L := d²(1/r−2 ln(r)/(r²−1)) > 0 .

Positivity follows from sinh(ln r)>ln r for r>1.

## Explicit second-order bound and strictness

Let c₀=(r+1)/2 and q₀=(3−r)/2. T^Γ equals c₀ on v⊥ and q₀ on v, so the top eigenvalue in absolute value of Y₀^Γ is A=c₀². G couples only the particular maximizing direction uu to the lower direction vv with eigenvalue B=q₀². The gap Δ=A−B=2(r−1)>0. The perturbed 2×2 block has trace A+B>0; its positive extremal eigenvalue is A+(√(Δ²+4ε²)−Δ)/2≤A+ε²/Δ. The rest of the spectrum is unchanged. Hence the increase of log ‖Y^Γ‖∞ is at most ε²/(Δ A).

The Hilbert–Schmidt isometry of the partial transpose bounds ‖G^Γ‖∞≤‖G^Γ‖₂=√2. For |ε|≤1/(2√2), Y₀−εG^Γ has least eigenvalue at least 1/2. Twice differentiating the resolvent integral for log gives a second derivative norm at most 2‖G^Γ‖∞² ∫₀∞(1/2+s)⁻³ ds ≤8. Its Taylor remainder in the trace expectation is therefore at most 4ε² in absolute value. Combining these estimates,

    Φ(Y₀−εG^Γ)−Φ(Y₀) ≥ Lε−K₀ ε²,    K₀=4+1/(Δ A).

Take ε=L/(2K₀). Since |d|≤1/2, L≤1/4 and K₀≥4, this ε is at most 1/32. The resulting single-copy gap in bits is

    R∞(ρ) − f(ν) ≥ L²/[8 K₀ ln 2] > 0 .

This also lower bounds the two regularized relative entropies above R∞. The constants apply to the maximally entangled negative-vector case with a nonzero local Bloch vector; the nonmaximal-vector case uses the separate one-site spectral bound. A mixed Bell-diagonal state can have nonzero negativity and both local Bloch vectors zero, so the Bloch condition is necessary for strictness on this branch.

When a fixed globally correlated Ω has several designated pairs, this two-copy test can additionally be placed on two copies of *one marginal*, and the one-site witness can be placed on every other marginal of both copies. Log of this tensor product adds, so the global expectation uses only the indicated reduced states. The two copies of the tested marginal can be independently twirled, locally at both laboratories. It follows that every regularized global minimizer at prescribed interior negativities has Bell-diagonalizable one-pair reductions. Full equality classification for arbitrary correlated Ω after regularization is a separate matter.

[16-dimensional directional-derivative check](strictness.py) · [Numerical evidence](strictness-results.json)

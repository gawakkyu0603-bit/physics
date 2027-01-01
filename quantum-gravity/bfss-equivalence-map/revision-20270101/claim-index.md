# Paper 13 · Where to check the abstract

The page numbers refer to the start of each statement in the [1 January 2027 PDF](https://gawakkyu0603-bit.github.io/physics/downloads/editions-20270101/OSTQD-13.pdf). Tables 2 and 4 separate bare BFSS (I), a compression or regulator (II), auxiliary models (III) and abstract operator or code constructions (IV). A row with several tiers covers several subclaims. Only the indicated input justifies each conclusion.

| Claim or diagnostic | Statement and page | Tier and scope | Python module numbers |
|---|---|---|---|
| Singlet contrast, Takesaki obstruction and Petz bound | Theorem 1, p. 15 | II for the compressed example, IV for recovery with code and support assumptions | 01, 06 |
| Modular clocks and overlap maps | Proposition 1, p. 20 and Theorem 2, p. 23 | I for specified matrix inputs, III for controls, IV for the operator benchmark with its domain and transition hypotheses | 06 |
| Local graded generator, SU(5) obstruction and interval repair | Theorem 3, p. 26 | I, local core and interval conditions | 01 |
| Evaporation threshold and nonreversible example | Theorem 4, p. 31 | I conditional on the planar equation of state, IV for the Markov example | 01 |
| BPS floor, force constant, trapped bound and scalar relaxation | Theorem 5, p. 38 | I conditional on the state and domain, II for the regulator, III for auxiliary tests | 07 |
| Discrete convexity, moment and variational estimates | Theorem 6, p. 46, Observation 2, p. 48 and Theorem 7, p. 52 | I/II for the partition, II for the kernel calculations including 81 cells, IV for the moment lemma | 03 |
| Spectral inclusion criterion and graph norms | Theorems 8 and 9, pp. 55 and 57 | III/IV for the criterion, I/III for graph estimates and controls | 08 |
| Yukawa kernel, finite-rank Galois results, holonomy, symmetry classes and capacity | Theorem 10, p. 60 | I/III. The Weyl-group result covers N = 3, 4, 5. N = 2 is separate and N ≥ 6 remains open | 04, 08 |
| Pfaffian signs and transverse protection | Theorem 11, p. 70 and Proposition 4, p. 72 | I/II. Retain the frequency cutoff for sign witnesses | 02, 09 |
| Phase envelope, SU(16) exit and radius scaling | Theorem 12, p. 74 | I with the specified lattice or cutoff for the respective estimate | 02, 09 |
| Pair dissolution, transport counterexample and rotating balance | Theorems 13 and 14, pp. 79 and 82 | I/IV for the first pair, I/III/IV for rotating balance with stability and spectral assumptions | 10 |
| Fuzzy spectra, Gauss constraint, rotating solutions, unstable invariant mode and Connes distance | Theorem 15, p. 84 | I on the specified family. The mode threshold is local to that subspace | 10 |
| Berezin error, nonuniqueness and radial diffeomorphisms | Theorem 16, p. 88 | I for the stated representations | 10 |

## Physical scope and sensitivity

The dressing in Proposition 1 supplies a comparison problem. A microscopic identification would require constructing the observable algebra and state, fixing an identification of representations, and controlling the modular flows in that identification. The finite recovery estimate in Theorem 1 and the cocycle estimate in Theorem 2 give no error bound on that identification.

For Theorem 4, take the illustrative replacement of the planar prefactor N² by N^(2+δ), with δ constant and the same power-law scaling function. At fixed gauge coupling the free energy is then −C N^a T^p with C positive and a = (7−p)/3 + δ. Its second N derivative is −C a(a−1) N^(a−2) T^p. Near p = 4 the zero at a = 1 therefore moves to p = 4 + 3δ. The other zero at a = 0 is distinct. For a general additive correction R, the curvature changes by the second N derivative of R. Its sign is stable wherever the magnitude of that correction is smaller than the original nonzero curvature.

For a differentiable energy E(N,T) and emitted energy ε per brane, energy balance gives (∂E/∂T) dT = (ε − ∂E/∂N) dN. With dN negative and positive heat capacity, a smaller ε heats the system. At fixed T the perturbed isothermal threshold shifts by ∂(R − T∂R/∂T)/∂N. These sensitivity tests do not derive a planar thermal branch or emission rate from microscopic BFSS.

## Verification

The [formal map](../materials/lean4/FORMAL_TO_CLAIM_MAP.md) links the 340 Lean declarations to individual results and identifies the remaining analytic inputs. The [verification ledger](../materials/VERIFICATION.md) lists the nine script filenames, dependencies, outputs and checks. Module numbers above locate companion tests. The scripts test selected computations, with no inference of a general continuum result from finite tests.

In a clean checkout with the [pinned Python dependencies](../materials/requirements.txt) and Lean 4.36.0, run these commands from this directory.

~~~sh
cd ../materials
python3 -B -W error scripts/run_p13_verification.py
cd lean4
lake build OSTQD_P13 OSTQD_P13.AxiomsCheck
lake env lean audit_lean_kernel.lean
lake env lean OSTQD_P13/AxiomsCheck.lean
~~~

Use the [edition instructions](README.md) for the revised PDF. The older build ledger describes its own manuscript.

# OSTQD_BFSS_HOLONOMY_QRF (Lean 4.36.0 Formalization)

Machine-checked algebraic, operator-theoretic, spectral, and determinantal cores for:
*Multi-Probe Quantum Reference Frame Selection, $SU(N)$ Holonomy Projection,
$\mathrm{Spin}(9)$ Clifford Bethe–Salpeter Dynamics, and Obstructions to Naive Zero-Dimensional Reconstructions:
Scoped Theorems and Effective-Model Benchmarks Motivated by BFSS Matrix Quantum Mechanics*.

## Toolchain
- Lean: `leanprover/lean4:v4.36.0`
- Mathlib4: `v4.36.0` (`fc4f59e577feb1a4956671bc04ac18aaaf8cd842`)

## Modules (66 Audited Public Declarations, 0 `sorry`, 0 Custom Axioms)
1. `OSTQD_BFSS_HOLONOMY_QRF/MultiProbeCPLRigidity.lean` (20 declarations: physical-PVM $K=2$ identical-Kraus $U(d)/T^d$ & $O(d)/(\mathbb{Z}_2)^d$ moduli, $d=2$ exact Hessian $1-|\gamma|$ with $\mathrm{Re}(\gamma e^{-2i\varphi})$, universal $K\ge 3$ Kruskal broadcasting rigidity iff, universal $K\ge 3$ diagonal quadratic-form/Hessian vanishing of off-diagonal $G_{ab}$, $d=2, K=3$ closed-form $1-\frac{3}{4}\sin^2(2\theta)$, input-contracted output-amplitude $G$-equivariance, micro-shell refinement invariance, constant-POVM collapse)
2. `OSTQD_BFSS_HOLONOMY_QRF/NonAbelianIntertwinerNoGo.lean` (9 declarations: abstract Schur-commutant frame-free locally $SU(3)$-gauge-invariant / tensor-factor invisibility on $\mathcal{M}\otimes\mathcal{I}$ [distinct from shared-frame LOCC on physical $\mathbf{8}^{\otimes 3}$], exact complex $3\times 3$ matrix certification of Gell-Mann generators $T^A$ and structure constants $f_{ABC}, d_{ABC}$, norms $24$ and $40/3$, orthogonality, opposite $S_2$ parities, Gauss singlet invariance, and exact $512$-dimensional bilocal matrix identities $O_{TT}=-\frac{3}{2}I_2$, $O_{DD}=\mathrm{diag}(5/6,-1/2)$, and $O_{TD}=-\frac{\sqrt{5}}{2}\sigma_y$)
3. `OSTQD_BFSS_HOLONOMY_QRF/HolonomyPolyakov2PIAndValley.lean` (20 declarations: exact GWW ungapped thermal identities for $\omega\neq 0$, explicit $\omega=0$ jump discontinuity $1-2P_1$, confined intra-band vanishing, KMS relation, singlet positivity/negativity, finite-$\omega$ difference-quotient non-negativity across the $\omega=0$ jump, finite-$M$ tridiagonal Jacobi Schur complement & unit residue sum, exact traceless triangle-inequality $D=8$ and full $D=9$ bosonic YM + fundamental Dirac sea Simon valley bounds, 16-fermion-without-$W^I$ unboundedness vs BPS cancellation, and Type $\mathrm{II}_1$ finite-region clock trace integrals/sums)
4. `OSTQD_BFSS_HOLONOMY_QRF/Spin9CliffordBetheSalpeter.lean` (9 declarations: abstract characteristic-$0$ $D$-dimensional Clifford $p$-form ladder eigenvalue $(-1)^p(D-2p)$, $\mathrm{Spin}(9)$ odd-dimension non-vanishing, exact $D=8\to 9$ shifts $8\to 9$ / $0\to+1$ / $-2\to-3$ / $-8\to-7$, explicit $16\times 16$ $\mathrm{Spin}(9)$ Clifford realization over $\mathbb{Z}[i]$ certifying $\{\Gamma^I,\Gamma^J\}=2\delta^{IJ}I_{16}$ and $\Gamma^9=\Gamma^1\cdots\Gamma^8$, partial $X^9$ Ward-damping scalar decomposition with positive residual floor $\gamma_{\mathrm{BS}}^{\mathrm{scalar}}\ge\gamma_{1..8}>0$, and exact $D=8\to 9$ chirality-split attractive inter-band exciton kernel deepening $-2\to-3$)
5. `OSTQD_BFSS_HOLONOMY_QRF/IKKTObstructionAndCollapseExclusion.lean` (8 declarations: scoped finite-support target-space-reflection Determinantal Positive-Half-Line OS Obstruction Theorem with explicit $2\times 2$ OS Gram matrix $\det G=\mathrm{Cov}(F,\Theta_0 F)<0$ and reflection-symmetric PSD failure, exact product-probability-space $N=2$ Myers Polar IKKT block covariance derivation, normalized 0D static scalar-insertion single-contour commutativity obstruction against non-commuting Pauli operators, Fine's pointwise & measure bounds for all four $K_3\le 1$ sign combinations and $|\mathrm{CHSH}|\le 2$, covariant $A_0$-Riesz $1/(2\Delta)$ Sylvester existence/uniqueness & full unitary covariance, unitary-channel extremality, and exact global-Hamiltonian Milburn cluster-decomposition violation)
6. `OSTQD_BFSS_HOLONOMY_QRF/AxiomCheck.lean` (exhaustive `#print axioms` audit over all 66 public declarations)

## Reproduction
```bash
lake exe cache get
lake build OSTQD_BFSS_HOLONOMY_QRF
lake env lean OSTQD_BFSS_HOLONOMY_QRF/AxiomCheck.lean
```

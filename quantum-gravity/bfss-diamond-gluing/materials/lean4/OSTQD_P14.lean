module

public import OSTQD_P14.DiamondGluingAndQRF
public import OSTQD_P14.KMSSDPAndThermodynamics
public import OSTQD_P14.GaloisMourreAndCascade
public import OSTQD_P14.PfaffianOpenCapsAndPhase
public import OSTQD_P14.WeakPoincareA2AndFuzzyS3
public import OSTQD_P14.MicroscopicATGAndNoGo
public import OSTQD_P14.EpistemicConjecturesAndIntegrity

/-!
# OSTQD_P14

Root library entry point for the machine-checked auxiliary formalization library on
the single (0+1)D 16-supercharge SU(N) BFSS platform:
background-independent general finite K >= 3 multi-overlap causal diamond gluing,
nonperturbative KMS-SDP / spectral / Pfaffian / weak-Poincare / fuzzy-S^3 theorems,
and strict 4-tier epistemic separation (standard Lean foundations only; zero custom postulates).

Modules (152 audited public declarations = 109 theorems + 43 defs/types/instances):
1. `OSTQD_P14.DiamondGluingAndQRF` -- General K >= 3 bounded rational window two-norm /
   bimodule cyclic holonomy & squared L^2 bounds (plus genuine N x N matrix E_{11}
   normalized-HS non-submultiplicativity counterexample), timeless WDW/QRF cocycles & general-K
   telescoping finite-window projection-defect identity, Hodge Betti arithmetic & discrete
   C_K orthogonality vs unbreakable exterior Gauss & circulating-loop obstruction, Quantum
   Singleton firewall, Connes-Stormer Type III_1 open-interval additive-subgroup closure,
   modular-mixing trivial centralizer, Type I_infinity pseudo-continuous counterexample,
   closed-channel Feshbach pointwise delay-decrease counterexample (10/17 < 2),
   non-dissipative positive-definite metric unitary S-matrix counterexample, classical
   3-bit XOR mixed-state vs pure-isometric recovery separation, scalar trace-variance /
   d=2 sandwich equality / zero-holonomy window-loss witness, and all-d >= 2 sharp d/2
   asymptotic saturation for unrotated Petz composition.
2. `OSTQD_P14.KMSSDPAndThermodynamics` -- Austing-Wheater Carleman finite-N No-Go vs
   large-N recovery, Catalan truncated-sum bound S_K <= 2, Peierls-Bogoliubov Xi_PB(t) > 1,
   mixed-state convex chiral 240*lambda Yukawa lift & SUSY-CS LMI cone on the ungauged
   canonical Gibbs ensemble, exact 0F exclusion below t_*, 4/3 sharpened negative Yukawa
   floor, P-2 NLO first-law thermodynamic lock, exact fermion KMS-cone tanh scalar projection,
   gauged-singlet free-energy domination, dilation-cone homogeneity obstruction & high-Omega
   2-constraint analytical KKT branch, metastable Duhamel quasi-KMS / fixed-N tail +
   partition-barrier window, exact MeasureTheory Markov classical YM quartic inside-ball
   collapse at R_N=c*sqrt(N), arbitrary-E_0 fixed-N gapped quantum trace power-law No-Go
   + exact FTC integral Bregman identity and quadratic limit, labeled set-partition Bell
   bound (B_r <= r!, all b > 0) + spherical-average R_N = o(N) ball collapse, exact
   rational T=0 singlet KKT multipliers (Omega_crit^6 = 6739200/121 and detachment on 0 < a < 2/11),
   full D=9 16F SU(2)-singlet 5-moment cancellation & K separation (2160/77), and smooth
   strictly convex non-Laplace cumulant violation (kappa_4 + 2 kappa_2^2 < 0).
3. `OSTQD_P14.GaloisMourreAndCascade` -- Complete unconditional all-N >= 3 Galois closure
   (super-half primitivity, Goursat domination, 5-vector Schur 8/16 distinct squares,
   odd vanishing-order discriminant non-square, Hensel transversal lifting), singular
   gauge-orbit ESA codimension >= 16, two-scale BPS tube Mourre suppression, leading
   quadratic universal theta-cancellation vs full quartic r=n=3 Mourre sign-flip
   counterexample, exact N_perp=0 (76) vs N_perp=1 (16) D_4-Pieri target split & all-l_1
   2-step cascade obstruction on (2,2,2,0) (0/22) vs (2,2,1,+-1) (3/22) & unique 28_v witness
   (2,1,1,0), combinatorial planar Liouvillian LP dual ceiling, planar Leibniz factorial
   exclusion of P-3a(alpha), shifted band-shell pole-distance preservation vs unshifted
   sqrt(N) collapse, monotone determinate Jacobi monotonicity + linear return-path scalar
   core, dyadic annulus kernel sandwich + N^{5/8} exponent identities, and direct
   finite-dimensional tridiagonal Jacobi Krylov projection lower bound (arbitrary diagonal a_k)
   with non-even thermal GNS identity tanh^2 + sech^2 = 1.
4. `OSTQD_P14.PfaffianOpenCapsAndPhase` -- Continuum Fredholm UV telescoping O(m^{-8})
   for the imaginary Pfaffian phase, Lee-Yang 3-tier hierarchy, beyond-equator dual open
   caps theta_Herm(eta) < theta_sharp(eta), all-dimension SO(2m, C) sharp sech(eta) spectral
   lower bound & sign flip, non-series arctan 1-Lipschitz stability, hemisphere & hybrid
   open-cap variance reweighting, dynamical 9-bump SU(2) r=9 coefficient 5/2 at A_0=0,
   exact finite-N traceless GUE crossover N=19 (<1) vs N >= 20 (>1), high-T r=10 onset
   hierarchy 2/15 < 4/27 < 8/27 & Wick crossover 340, high-SNR P-1b variance-slope
   mutual exclusion & gray zone, one-sided P-1b variance bounds with centered-Gaussian
   counterexamples (v_N = N^{-1}, N^3), unwrapped real-phase winding-shift cos invariance
   vs. strict variance shift (motivating fixed measurable path-lifting conventions), and
   rational continuous-interval singular-value margin & exact Sylvester inertia (128,128)->(127,129)
   arithmetic for the zero-free SU(4) winding-number-1 closed loop.
5. `OSTQD_P14.WeakPoincareA2AndFuzzyS3` -- Full 9(N^2-1)D YM weak-Poincare exponent peak
   at N = 3 (baseline 19/73 and 1-power improved M-rate 19/72, N=2: 5/27) and 14/(9N) decay,
   classical all-m >= 1 Muckenhoupt A_2 ceiling constant positivity, exact 4D Muckenhoupt value 16/9 &
   superharmonic all-k >= 4 bound, true Euclidean R^27 tubular collar Hardy bound (both
   rescaled FGHHY alpha = 9 specialization delta_BO(9) = 9/2 and general real alpha > 1
   weighted AM-GM Hardy + Rockner-Wang delta_BO(alpha) = alpha/2 comparing rescaled FGHHY
   alpha = 9 against model comparison alpha = 3),
   complete all-n rotating fuzzy S^3_n spectrum (zero complex flutter, coupled (2,0;1,0)
   exact stability 1196/97, exact n >= 6 span{u} optimality, unconditional thermal-mass
   gyroscopic No-Go), off-shell static threshold & exact Omega-regulated trial-ensemble
   radial floor, Berezin critical radius, and microscopic single-step evaporation universal
   N^0 / c_eff=7-safe BKM speed, discrete IMSY heating threshold, and exact finite-N
   projected-core canonical Bregman KL jump (9/40 limit).
6. `OSTQD_P14.MicroscopicATGAndNoGo` -- Tier 1 genuine 2x2x2 W-state 3-tensor Strassen
   border-rank & Chevalley real-positivity / all-j prime-power congruence double No-Go,
   Tier 2 refined two-pillar microscopic arithmetic tensor geometry (ATG) conditional
   theorems (zero custom postulates), Tier 1 anisotropic weight w = x^2 + y^4 + z^4 non-A_2
   divergence counterexample, and Tier 1 R^4 weight w(x', t) = |x'|^2 + t^4 non-necessity
   algebraic core.
7. `OSTQD_P14.EpistemicConjecturesAndIntegrity` -- Tier 4 confidence-stratified physical
   conjectures (4 single cores + 4 strictly mutually exclusive branching pairs with separate
   explicit bareJFinite/bandJFinite Prop arguments in P3aAlphaHyp/P3aBetaHyp [stretched-exponential
   + local log-integrability formalized as one sufficient analytic route] and simultaneous
   16-branch + 4-core abstract reduced-predicate witness realizability, independent bare
   Strong P-1a dynamical moment-envelope conditional exclusion explicitly separating unlinked
   reduced-predicate coexistence on all 16 tuples from same-sequence/same-exponent linked
   equivalence `LinkedStrongP1aP3a b3 <-> b3 = false` yielding 8/16 surviving tuples, full
   4-core + 4-branch linked conjunction `LinkedBranchSystemCompatible` with equivalence and
   8/16 filter theorem (`#147`--`#148`), scaled geometric-factor lower-bound exclusion
   `strong_p1a_scaled_geometric_lower_bound_exclusion` (`#149`), fixed-positive-scale full
   conjunction equivalence and 8/16 filter (`ScaledLinkedStrongP1aP3a`,
   `ScaledLinkedBranchSystemCompatible`, `scaled_linked_branch_system_iff_and_full_filter`,
   `#150`--`#152`), direct
   Jacobi-projection bridge excluding superlinear b_n, direct Strong P-1a exponential-moment ratio
   test (a*C2)^2/4 < 1 without power-law b_n assumptions, spatial gluing & Petz recovery
   independence/closure on unified Delta_obs, intermediate gray-zone witnesses across all 4 pairs,
   and audited registered 56-node / 113-edge 7-label epistemic DAG non-contamination & cycle-free proof).
-/

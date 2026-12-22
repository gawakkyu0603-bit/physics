module

public import OSTQD_P13.MasterEquivalence
public import OSTQD_P13.Z2LocalLPAndEvaporation
public import OSTQD_P13.NonStar3K3AndStieltjes
public import OSTQD_P13.SpectrumMourreGaloisValley
public import OSTQD_P13.PfaffianLeeYangAndHaar
public import OSTQD_P13.DynamicEvapRotKMSFuzzyS3

/-!
# OSTQD_P13

Root library entry point for the machine-checked auxiliary formalization library of the
single-platform (0+1)D 16-supercharge SU(N) BFSS background-independent observer-separated
multi-overlap equivalence map, modular-time formulation, and non-perturbative KMS / spectral /
Pfaffian / dynamic evaporation obstructions.

Modules:
1. `OSTQD_P13.MasterEquivalence` -- Equivalence map, modular clocks, SU(2) singlet local algebra
   non-commutativity, M_2 non-Takesaki modular exit, two-observer Born discrepancy vs same-state
   flow invariance, flat vs non-flat SOT cocycle bounds, thermal bundle, and BKM thermodynamic length.
2. `OSTQD_P13.Z2LocalLPAndEvaporation` -- Bare Z_2-graded local Lumer-Phillips operator-norm
   theory (including SU(5) interleaved counterexample, interval-separation repair, all-N
   non-collinear -9/2 bound, and q -> 1^- optimality limits), three-way bare microcanonical
   evaporation trichotomy, and singlet ETH.
3. `OSTQD_P13.NonStar3K3AndStieltjes` -- Conditional and virial-free 16F SUSY-CS BPS floors,
   regulated Omega-virial energy partition, non-star 3K_3 AG(2,3) partition, all-N>=4
   Austing-Wheater d=3 discrete-convexity criterion, and exact rational Hermite / 2-point
   Gauss-Stieltjes bounds.
4. `OSTQD_P13.SpectrumMourreGaloisValley` -- Krein-Szego UV integrability and Borchers-Wiesbrock
   HSMI stability, cubic Graf geometry, YM hypoellipticity, su(2) principal-irrep all-N>=2 nonzero
   Yukawa spectrum, adjoint capacity PSD/SU(2) sharp 64 floor, W(D_{8d}) Galois / charpoly square
   obstruction / Mackey decomposition, and 2D valley BIC obstructions.
5. `OSTQD_P13.PfaffianLeeYangAndHaar` -- Corrected d<=5 vs d=6 Pfaffian algebra (including exact
   SU(2) d=6 M_cut=1 negative ratio), anti-reality traces, non-normal Fredholm phase envelope and
   r=0.9 spectrum-dependent counterexample, curved S^3_n supertraces, and 1-loop Haar convexity.
6. `OSTQD_P13.DynamicEvapRotKMSFuzzyS3` -- All-N hyperbolic squeezing, dynamic Kubo-Mori MLSI,
   two-term N^(1/5) pair-dissolution asymptotics, Herbst / Rockner-Wang decay, universal [H,J]=0
   rotating KMS greybody identities and S(a)=0 endpoint counterexample, fuzzy S^3_n / S^2_N Connes
   spectral distance positivity, Spin(4) Berezin rank-2 zero-symbol counterexample, and
   Banach-contraction + IFT global C^inf diffeomorphism on standard R^4_std.
-/

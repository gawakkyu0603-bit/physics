# Reproduction, independent review and the registered checker

**Yohtaro Soga · 3 December 2026 · PC-674**

## Finite verification

Run **python verify.py**. The standard-library program uses rational arithmetic to minimize squared pair separations directly in 2,268 cases. The largest tested value was $8311689/8318032<1$. It evaluates 1,089 transverse-projection identities and enumerates every pair of subsets for a four-category model, obtaining the exact signed-covariance average $-97/676$ and the strong-mixing coefficient $69/676$. Angular grids test the two arcsine calculations. Cases are deterministic illustrations of the proof. [Program](verify.py) · [Eight-line output](verification.txt)

An independent reviewer challenged each quantifier, including the distinction between deterministic and actual velocities, the passage to all initial offsets, compactness of the admissible velocity set and the presence of spectral mass on the temporal axis. Section 3 now states precisely how the Doppler resonance plane intersects that axis. The reviewer confirmed the proof and reran the principal checks. The separate geometric and angular calculation is also included. [Independent report](independent-review.md) · [Independent code](reviewer_check.py) · [Independent output](reviewer-verification.txt)

## Official formal target

The founding verification class is Lean. The single registered theorem asks for real constants $0<m<M$ and a probability measure on locally finite marked configurations. Almost sure admissibility includes nonemptiness, deterministic speed bounds, distinct velocities and separation at all real times. The law must preserve all translations, all determinant-one planar rotations and the entire free flow. Measurable events exactly invariant under all translations must have probability zero or one.

The marked counting-measure model used for the proof realizes the formal counting sigma-field on the admissible subspace. A spatially invariant indicator modulo null sets has an exactly invariant version there: average over growing squares and take a limsup. The symmetric-difference area divided by square area tends to zero for each shift, and Fubini identifies the averages with the original indicator almost surely along a countable sequence of sizes. Thus the use of spectral translation ergodicity matches the registered quantifier.

The unmodified official Linux verifier wrapper was run locally on the analytical materials and again on the public-candidate directory. It reported **valid=false, level=null, milestone=null, score=null**, with the message that **Solution.lean** was missing. The wrapper recorded **reward=0.0** and **valid=0**. It exited normally at the input-presence check. The analytical result gives conditions any solution must obey. It does not establish the positive existential theorem.

## Prior submissions

The initial public search on December 3, 2026 at 08:14:20 JST (December 2, 23:14:20 UTC) covered 84 Issues/pull requests and 126 comments. An additional paginated search at 17:25:25 JST (08:25:25 UTC) retrieved 102 open and closed Issues/pull requests and 154 comments. It tested the PC number with optional leading zeros, noncolliding, non-colliding, collision-free disks and freely moving disks and found no matching submission. Earlier free-gas limits and the original geometric theorems are discussed separately. [Issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) · [Literature comparison](literature.md)

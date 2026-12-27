# PC-91145 mathematical work record

All times are UTC on 2026-12-27. This is a record of results, inputs and reproducible checks.

## Prior work and scope

* 10:50–10:51. Read [the problem, issue 10150](https://github.com/OpenRSI-Foundation/physics-commons/issues/10150), the [fixed Zhang and Cui note](https://github.com/DelicateNorman/ice-line-resolution/blob/03ec2a445d3d047b6beb6c45f1358c667563a808/proof.md) and the [earlier submission 10638](https://github.com/OpenRSI-Foundation/physics-commons/issues/10638), posted at 10:48:25. Read its [fixed proof](https://github.com/sultan11th/physics-commons-research/blob/157dc01b187366a603adfce52c0e15c927683fc8/pc-91145/proof.md) and [README](https://github.com/sultan11th/physics-commons-research/blob/157dc01b187366a603adfce52c0e15c927683fc8/pc-91145/README.md). The problem and the earlier submission appeared in repository searches for “PC-91145” and “ice margins”. The earlier submission states the full leading law and leaves the next term open. The leading law and the polar exclusion have priority there. No organizer adjudication is assumed here.
* 10:51. Checked related work for context. [Walsh](https://arxiv.org/abs/1607.07769) discusses Legendre truncation and a dynamic ice line. [Nadeau, Walsh and Widiasih](https://arxiv.org/abs/2101.01707) treat separate margins. [Landgren and Nadeau](https://arxiv.org/abs/2008.08671) study partial ice coverage under approximated insolation. The formulations inspected give no next-order law for the last successful integer cutoff of this problem.
* 11:00. Compared the small-d illustration in the earlier [verification script](https://github.com/sultan11th/physics-commons-research/blob/157dc01b187366a603adfce52c0e15c927683fc8/pc-91145/verify.py) with the new balance equation. The script models the leading curvature numerically. The correction from differentiating the local single-edge term first enters at the next inverse-logarithmic order. The main proof §1 spells out the difference. This comparison is a reading of that script, with no claim of rerunning it.
* 11:00–11:01. Consulted [Marklof and Strömbergsson, especially §6](https://annals.math.princeton.edu/wp-content/uploads/annals-v172-n3-p12-p.pdf) on lattice counting under shears, and [Athreya and Masur, §6.1](https://www.math.tau.ac.il/~barakw/translation_surfaces/Athreya_Masur.pdf) on Siegel integration. The supplement gives direct proofs for the varying translation and the planar measure it uses.
* 11:05. Repeated both repository searches. Again found the problem and issue 10638. The [processing notice](https://github.com/OpenRSI-Foundation/physics-commons/issues/10638#issuecomment-8118559182) reports a list synchronization issue. The fixed prior version cited above is still the one linked. These searches are a dated comparison, with no claim of exhaustive priority worldwide.

## Mathematical milestones

* 10:51–10:54. Checked the global reduction for an arbitrary fixed positive lower multiple of the nominal resolution. Zhang and Cui §§6, 10–11, 14, 17 and 19–20 give respectively stability, continuum curvature, localization and physical sign conditions in the compact region. The polar inputs in submission 10638 are Propositions 10 and 11 and the first part of Proposition 12. The polar second derivative comparison uses Lemmas 4(b), 5 and 8 in that submission. Only the equatorial part of its Proposition 12 assumes a supercritical multiple. The unbounded-degree comparison in its Proposition 11 Case A needs a common majorant for the exponential and the first derivative tail. Section 2 gives that minor repair. These polar estimates remain cited inputs to the stronger result.
* 10:54–10:57. Derived the curvature cancellation, retained the half-degree shift in the short-interval Legendre approximation and obtained the quartic profile including the tilt. Proved the sharp uniform scale and all limit values by tuning the exact continuum period close to integers. The approximation to the center used for the amplitude is never substituted into the oscillatory phase.
* 10:58–11:03. Strengthened the angular estimates to errors smaller than the inverse of the typical index window. Controlled the parameter derivative by differentiating the logarithmic derivative equation with the regular endpoint condition. Rewrote the candidate indices as a translated planar lattice. The moving center generates a uniform translation in Farey coordinates. The small tail follows from the area and second factorial moment. The large tail comes from a single short primitive pair and the widths of the convex hull. Both constants are derived in the supplement.
* 11:03–11:05. Independently rechecked the offset inversion, the parameter scales, the factor of two for the primitive pair, the width integral and the full countable measurability argument. The uniform result and the distributional result concern different parameter regimes. No explicit smallness cutoff for d is claimed.

## Reproducible computations

Both scripts use the Python standard library. The recorded runs used Python 3.14.11.

* 10:58. `python -I check.py` passed. Exact rational integration verified 76 moment identities. The high-precision hypergeometric series for the continuum center and a direct recurrence for the finite edge derivatives were compared at four d values and three positions each. The largest N was 268070, hence the highest actual polynomial degree was 536140. The first normalized derivative errors divided by the center latitude were about 0.06476, 0.05801, 0.04503, 0.02643 across these four cases. The final lattice check uses a synthetic leading growth law for the balance to test the arithmetic construction alone.
* 11:05. `python -I typical.py` passed 2788 exact rational basis and shift tests. The small-tail coefficient from midpoint integration was 0.1200421755. Integrating the width from the three vertices using the independent reduced modular domain gave a large-tail coefficient 1.0128558601. An additional finite distribution check used 16000 draws each from the classical modular domain and from a synthetic moving-shear family reduced by the Euclidean algorithm. The largest difference between their seven empirical distribution values was 0.0053125. These computations check formulas and examples. The limit laws rest on the proofs.

## Version identifiers

* `proof.md` SHA256 `95DF96CAAA44AF3A5277FB557BC429E6A2FC57023D48CC72ECB5AA873F324F6E`
* `check.py` SHA256 `6C8C888FC1A14926E0B8149D01C270997ECA79A73F060EC125B43A3F3277499E`
* `typical.md` SHA256 `EE38B988A1B0B73D6EBD59A807617916D132A9DFB4B7EB4743DAA63A40B49E5D`
* `typical.py` SHA256 `0FEA2E84344B67AF70B37154EC2D35FA052DE0BCE0445529A311C5202F46BCE1`


## Refinements during review

The small window lies in a triangle of area at most one half. This forces hits to be collinear, which allows counting consecutive pairs. The second term at large losses comes from a short missing segment near the tip. The agent roles for the new calculations and their checks are recorded in audit.md. The original proof.md is solution.md here. For the related notes the only manuscript edits at assembly are adjustments to local links.

The saved output contains the runs of check.py, typical.py, tails.py and independent.py in that order. The first three use the standard library. The final numerical cross-check requires NumPy, SciPy with legendre_p_all and python-flint.

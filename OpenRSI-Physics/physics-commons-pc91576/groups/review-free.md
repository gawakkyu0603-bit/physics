# Review of the prime-power free-code transfer

**Reviewed version.** “Transferring six-coordinate free codes at all prime powers”, free.md, SHA-256 **D123B817BDC66A8ABD78F05AFB0A95820236740692A8A75F9216E7454B8A4326**. I found no mathematical gap. The transfer preserves the entire projection-length function for free submodules of six cyclic coordinates. The separate result for at most two generators of the code or its annihilator works for an arbitrary finite number of coordinates. These are restricted cases of [PC-91576](https://github.com/OpenRSI-Foundation/physics-commons/issues/15743).

## Determinant valuations

At the last rank-three step at most five earlier columns occur. Among three distinct pairs two share an index. The vector identity
$$
 (u_i\times u_j)\times(u_i\times u_k)
       =[ijk]\,u_i
$$
is integral, so pairing it with the third cross product gives the required product of two determinants even in characteristic two. It also identifies infinite valuations when a bracket repeats an index. In rank two the corresponding statement is the two-dimensional area identity. All the new forms span the covector space, since the earlier columns contain a basis.

Subtracting the prescribed valuations from the corresponding rows changes all basis valuations by the same *specified row sums* in the two systems. A minimizing basis has finite determinant. For every other row, the Cramer ratios have nonnegative valuation and identical valuations in source and target, with zero ratios allowed. At least one coefficient is a unit, since all prescribed normalized evaluations are units in the source. The forbidden target residues therefore form a finite union of proper linear hyperplanes. A residue extension larger than the number of forms at every step suffices, independently of the magnitudes of the valuations. The resulting column over the Laurent series field realizes the desired integer valuations. No algebraic closure of the Laurent series field or value-group extension is required.

When using complementary minors the zero-valuation pivot can first be permuted to the desired chart. The change to identity pivot has determinant valuation zero, and dualizing twice restores the indexed minors up to units. With a unit pivot, integrality of the other entries follows from single-column replacements. In particular one does not need an integral pivot of a prescribed form in the initial unrestricted valuation claim.

## Code profiles and checks

A dependence of a free generating family after reduction modulo $p$ lifts, upon multiplication by $p^{e-1}$, to a nonzero relation over the source ring. Hence a unit minor exists. The product of the finitely many required determinant polynomials is nonzero on some simultaneous lift of the fixed residues, since the allowed set in each entry is infinite. The Smith index of the enlarged column lattice is the minimum valuation of its maximal minors. Including $p^e$ times every column is equivalent to adjoining $p^e$ times the ambient basis only in the presence of a unit minor. This gives the penalty $e|I\setminus S|$ in (1). On the target side length after truncation agrees with vector-space dimension over the residue field.

For a nonfree code with at most two generators the proof explicitly adjoins $p^e I_k$ before transfer. This avoids a unit-minor assumption and still allows all maximal minors to be made nonzero. A minor with one ordinary column and $k-1$ initial columns forces integrality of the target entry. The projection formula using that enlarged list follows from the same Smith calculation. The annihilator identity is involutive with ambient lengths $e|S|$, which also hold for the grouped field dual.

The realizability of tropical lines and low-cardinality tropical planes has substantial precedent in [Speyer and Sturmfels](https://arxiv.org/abs/math/0304218) and [Herrmann, Jensen, Joswig and Sturmfels](https://emis.muni.cz/journals/EJC/Volume_16/PDF/v16i2r6.pdf). The present proof directly supplies integral valuations over a finite residue extension and applies them to projection lengths. The CSS entropy correspondence is background in [Song and Cao](https://arxiv.org/abs/2610.18905). This review makes no claim of priority for general tropical realizability.

I ran the free-code tests in check.py (4C7A8458…) for 40 matrices with 20 maximal minors and 64 subsets per matrix. I also independently computed the source projection sizes by enumerating every coefficient triple modulo $p^e$, encoding the six output coordinates in disjoint binary blocks and counting distinct masked words. All 2,560 direct counts agreed with (1), including the empty and full projections. These tests do not constitute a review of the separate nonfree exponent-two manuscript.

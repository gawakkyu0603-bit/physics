# Independent review of the common-parameter argument

I checked all-levels.md, SHA-256 64D035A9F6D3AC53A93FACEECB3E7800C8657F17E11EAD780DBF8AC2B5238A8A, against [PC-91642](https://github.com/OpenRSI-Foundation/physics-commons/issues/15978), the [boundary and jump formulas of #16181](https://github.com/gitchw/physics-commons-contributions/blob/1c6a0e9c23d0b71ccdef2a7217df2c314dc3e7dc/pc91642/proof.md) and [Gómez-Serrano, Park, Shi and Yao, Theorem 2.2](https://arxiv.org/pdf/1908.01722#page=9).

**Verdict.** I found no gap. The proof covers both positions of the value at infinity and requires neither the spread test nor the separate comparison of interior loops. It establishes the claim for a nonconstant intersection of the coordinate fields. The full algebraic-boundary question remains open by this argument.

## Crossing pairs and labels

A Möbius map of the target circle to the extended real axis followed by a real Möbius map gives the stated alternatives for $a=T(\infty)$. If $a$ is finite and nonreal, $T^*(\infty)=\bar a\ne a$. All $w$ labels over the chosen sector are then finite. A mixed crossing with zero limiting $w$ forces $T^*(0)=a$, so $T(0)=\bar a$, with the same **local degree** at zero. No equality of the two values at zero is needed.

For each pole on the selected normalization a local branch lifts an open sector at $a$. Removing the finite exceptional fibers does not disconnect the normalization. The route to a generic point of its oval can be projected and slightly extended to realize a transverse crossing of that particular pair. A matched pair from the complete inverse lists is necessarily on the selected component whenever it crosses the physical oval. The regularity of both inverse sheets there makes the local relation a unique smooth branch. This prevents interference from other components. Simultaneous pairs are disjoint. Because the local inverse branches satisfy $w_j(t)=\overline{z_i(\bar t)}$, the two positions relative to the physical contours are opposite.

## Signs and boundedness

An entering $z$ label acquires $+w_j$ on backward transport of the new current-side germ. Its partner acquires $-z_i$. For the reversed crossing both signs reverse. To use the two interior germs in (1), the label initially outside requires the positive Schwarz correction, giving the two coefficients in (3). Since $\operatorname{Res} z_i\,dw_j=-r_{ij}$, each residue increases by $\epsilon r_{ij}$. The initial identity $U_i+V_j=-\epsilon r_{ij}$ then gives $U_i'=-V_j$, $V_j'=-U_i$. In particular every interior residue stays zero. A finite starting label on the contour has a holomorphic extension on either side and no initial residue. A pole contributes $+M$ after normalizing by the common power degree.

Before the first crossing of two infinite labels the induction on mixed pairs uses only previous corrections of the given infinite label. The other label's transported function can grow like $s^{-1}$, but its product with the finite differential has order at least $-2+k/l>-2$. Thus the finite starting limit must be zero. At the very first mixed pair the boundedness assertion is stronger because earlier pairs were both finite. The coefficient at exponent $-\mu$ for $\mu>1$ is nonzero, and for $\mu<1$ the coefficient at $-1$ is $-M\mu$. Consequently the degree at zero is $k$. This argument also works in the absence of any infinite-infinite crossing, since the selected pair always crosses.

## Shared poles and conclusion

At the first hypothetical crossing of two infinite labels, a nonzero real residue is forced by the mixed-pair exchange. At infinity the two rational leading coefficients are conjugate, giving distinct unit slopes. Reflection therefore fixes each branch separately. In local notation $w=d z+b+c/z+O(z^{-2})$ the reflected inverse has the same slope and reciprocal coefficient $-\bar c$. Uniqueness gives $c=-\bar c$, confirming independently that the residue of $w\,dz$ is purely imaginary. No choice of root of the common parameter changes this conclusion.

Every initial pole must therefore be paired with a zero of equal order. Reflection and compactness force constant $zw$. Finally the conjugate-linear involution interchanges the two coordinate fields, and the real and imaginary combinations of any common function cannot both be constant unless the original function is constant. This proves the field criterion in both directions.

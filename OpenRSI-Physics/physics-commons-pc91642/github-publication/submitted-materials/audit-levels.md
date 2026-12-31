# Independent audit of rational levels and the common field

I checked vortex642a/all-levels.md, final SHA-256
`5CB913E2C03610A1CE661672F787B2AF11B1DBC78ED10698889394E13955752C`,
and its earlier version
`64D035A9F6D3AC53A93FACEECB3E7800C8657F17E11EAD780DBF8AC2B5238A8A`,
against [PC-91642](https://github.com/OpenRSI-Foundation/physics-commons/issues/15978), [the earlier Cauchy setup in #16181, Sections 2–3](https://github.com/gitchw/physics-commons-contributions/blob/1c6a0e9c23d0b71ccdef2a7217df2c314dc3e7dc/pc91642/proof.md) and [Gómez-Serrano, Park, Shi and Yao, Theorem 2.2](https://arxiv.org/pdf/1908.01722#page=9). I found no substantive gap. The nondisk angular-speed restriction applies to the stated simply connected smooth patch. With the given vorticity normalization, the velocity is $i\overline C/2$ and the resulting coefficient is $\lambda=1-2\Omega\in(0,1)$.

## Path and branch selection

The nonconstant rational function can be postcomposed as stated, including when its value at infinity is on the given circle. Clearing denominators of $T(z)=T^*(w)$ gives a genuine algebraic relation. The smooth oval selects one irreducible component even if the full correspondence is reducible.

For a pole of $z$ on that component, the initial germ is taken over a sector punctured at $a$. The final version explicitly omits $a,\bar a$ from the rest of the path as well as infinity and both lists of critical values. I verified this is the only change. It excludes intermediate poles on other sheets when $a$ is finite and unramified. Omitting finitely many fibers leaves the normalization connected and leaves generic oval points available, since $T$ cannot be constant on any arc. Away from the excluded values a pair of local inverse branches is a graph over $t$. A path to a generic oval point can thus be taken piecewise analytic with transverse crossings, with the last crossing using the selected pair. In particular the argument does not require a covering of the full real line by the given oval or an assumption excluding critical values on that line.

## Backward continuation and signs

At a regular real parameter, only the inverse labels on the actual contour or its reflection require updates. Each such arc locally covers an interval of the real parameter. The paired germs satisfy $w_j(t)=\overline{z_i(\bar t)}$, hence opposite interior statuses. Distinct simultaneous crossings use disjoint pairs by injectivity of complex conjugation and simplicity of the fibers. A crossing of another component of the real level contributes no jump.

Transport the current-side germs back to the starting sector along the reversed prefix. Upon extending the path through one crossing, the new current-side determination continued back to the old side differs from the former one by the interior-minus-exterior jump for entry and its negative for exit. The Schwarz germs at this crossing return to exactly the starting labels $w_j,z_i$ along that same reversed prefix. Existing corrections are unchanged. Iterating this local rule proves existence of the transported germs and their Laurent expansions in a common power parameter. No assumption that the Cauchy germs have finite global monodromy is made.

For entry of $z_i$, its old exterior determination needs $+w_j$ in (3) and the other determination is already interior. For exit the correction is $+z_i$ on the other side. Since $\operatorname{Res}z_i\,dw_j=-\operatorname{Res}w_j\,dz_i$, the two residues both change by $\epsilon r_{ij}$. Their sum before the change is $-\epsilon r_{ij}$, giving exactly $(-V_j,-U_i)$. The initial infinite-label residue is positive $M$, even after the common power substitution and division by its degree. This proves the interior-zero and real-residue invariants.

## Infinite labels and conclusion

Before a first infinite-infinite crossing the coefficient on a transported infinite label tends to zero by induction over mixed crossings. The other coefficient is at worst $O(s^{-1})$, so multiplying by the differential of a finite branch gives $O(s^{-2+k/l})\,ds=o(s^{-2})\,ds$. The leading term forces that finite limit to vanish. At the very first mixed crossing the two possible dominant terms for $\mu=l/k\ne1$ are $(\lambda+(1-\lambda)\mu)c\,w^{-\mu}$ and $-M\mu/w$, respectively. Neither coefficient can vanish. Thus $\mu=1$, fixing the degree at zero also for the reflected rational function. All subsequent mixed pairs in the initial segment have a nonzero residue from a simple zero times the differential of a simple pole. The exchange rule then forces an infinite label returning outside to have nonzero residue.

At a first infinite-infinite crossing both limits must lie over $a=\infty$. Local power coordinates give $k$ distinct unit-modulus slopes, so reflection fixes each branch individually. In a parameter on this branch the residue of $w\,dz$ is the conjugate of that of $z\,dw$ and hence purely imaginary. This contradicts the nonzero real residue required by the exchange equation. The chosen pole must therefore pair with a zero of matching order. The argument works at every pole, and reflection covers both coordinates. Compactness forces $zw$ constant and the real oval is a circle.

Finally the conjugate-linear involution preserves the field intersection. For any nonconstant member its two fixed real combinations cannot both be constant. Conversely reality of a rational function on the oval gives equality of the two meromorphic expressions by the identity theorem. This proves the common-field formulation including possible poles on the oval. The proof does not address trivial field intersections.

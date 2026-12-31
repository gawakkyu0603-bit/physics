# Independent review of the limit and rational-level arguments

| Manuscript | SHA-256 |
|---|---|
| limits.md | E912E06D65DA5FAF1BEB92EB938C6D0F57C91A34CB5F92DAC53BE9A7493C7AAF |
| rational.md | 6B163BC550BAC8E73477D0130F6884DE8E9DE0068902C525E444141A8A826A2F |

**Conclusion.** I found no gap in the combined argument. Its rational-level conclusion assumes $|R(\infty)|\ne r$. The component carrying the entire oval suffices throughout.

## Propagation of limits

The spread bound is precisely the strict positivity of the exponent $\mu_p+1-\mu_{\max}(b)$. After division by $dz$ this makes the continued reflected term tend to zero along each specified path. The bound can depend on the path. The equivalence relation asks for equality of limits along every common path, so no uniform estimate over all words in the generators is needed. Deleting the finitely many exceptional values for both lists is compatible with path lifting. It leaves the overlap of the thickened domains connected.

For a loop in the interior continuation domain the germ $f$ is unchanged. On the exterior it is $f-w$ that is unchanged. The corresponding limit coefficients are $\lambda$ and $\lambda-1$, both nonzero for a nondisk. Each family preserves the class of the distinguished label. Subdividing loops through the connected collar gives the full group. Transitivity of the connected normalization therefore forces a common finite limit, which must be zero by the existence of an exterior pole and the exterior eligibility criterion. This use of transitivity does not require two-transitivity.

## Rational local expansions

At each finite $b$ over $z=\infty$, comparison in a local coordinate at the rational target value gives $\mu=e_b(R^*)/k$. This works also at zero or infinity as target values, by using reciprocal coordinates where needed. If $\mu=1$, the equal degrees exhaust the zero and pole divisors by reflection and give a circle. Otherwise inversion of the local parameter at infinity gives a simple Laurent pole plus a bounded part. This gives the same unit $B$ for every divergent branch. The crossing contribution of the distinguished lift along the original exterior path is zero, since a lift crossing $L$ cannot end on that distinguished continuation. The leading term thus requires at least two divergent sheets. The normalized residue of $C(z)\,dz$ on that path is $-\mu M$. Comparing the remaining order-one terms excludes nonintegral $\mu$ and gives exactly $(1-\lambda)(1-\mu)a_{-1}=\mu M$.

## Interior loops

For integral $q>1$ the inverse graphs are meromorphic and the $q$ inverses at each pole have distinct leading coefficients in $s=z^{-1/q}$. Distinct poles contribute disjoint sets of those coefficients, all of the same modulus. Prepending an interior loop preserves the entire terminal germ of $f$, even if the accompanying $w$ determination changes. It need not preserve individual crossing numbers. The common unit in the inverse expansion gives a fixed ratio between the coefficients at exponents $-q$ and $-1$. This ratio is nonzero by the area comparison. In the revised manuscript the differential identity explicitly establishes meromorphicity in $s$ even if bounded inverse terms initially have Puiseux expansions. Thus the residue fixes $H_j$ independently of that loop.

As an independent calculation write $\alpha=c_i$ and let $\delta$ be the coefficient of $s^q$ in the unchanged $f$. Comparing the leading term and residue gives
$$
 \delta=\beta\left(\alpha c_j^{q-1}
                -\frac{\lambda(q-1)}q c_j^q\right).
$$
Comparing with $j=i$ and dividing by $\beta c_i^q$ leaves a unit complex number $u=c_j/c_i$ with $|1-tu|=1-t$, $t=\lambda(q-1)/q\in(0,1)$. Squaring forces $\operatorname{Re}u=1$. Hence every interior loop fixes the distinguished sheet.

The section extends through omitted base values by local power maps, since the selected preimage must have local degree one. Its open image is relatively closed off $L$ by compactness of the closed physical side and collar agreement. It fills the interior side and has no poles there. This is precisely the extreme case used from [#16181, §4](https://github.com/gitchw/physics-commons-contributions/blob/1c6a0e9c23d0b71ccdef2a7217df2c314dc3e7dc/pc91642/proof.md).

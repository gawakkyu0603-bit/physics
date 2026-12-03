# Independent review of the sharp two-exterior-ray threshold

3 December 2026. The reviewer did not write the manuscript, search code or certificates. The verdict covers parts (i)–(iii) of the local theorem and the vertex criticality of the witness. The unrestricted minimum remains open. I recommend qualifying the sentence about reality of an outsider by saying explicitly “in a vertex-critical set with at most two outsiders.” A noncritical KS configuration may be enlarged with arbitrary extra rays, including nonreal rays.

## Continuous projective geometry

If a ray belongs to no retained orthogonal basis, assigning it zero extends any coloring after its deletion. If it has exactly two orthogonal neighbors and belongs to a basis, those two neighbors are orthogonal, so their assigned sum is at most one in every coloring of the deletion. Assigning the complementary bit restores the unique incident basis and all incident pair constraints. It follows that an inclusion-minimal uncolorable set has degree at least three at each ray, and that each ray lies on a basis. These two conditions are necessary for the official pair-and-triple definition. A triple-only convention could change the argument.

With at most two exterior rays, each exterior ray in a vertex-critical set has at least two independent internal orthogonal neighbors. Their simultaneous perpendicular in \(\mathbb R^3\) is one projective point. In the complex Hermitian space the two constraints have real coefficients, and their joint kernel is the complex span of the same real vector. Thus continuum directions are exhausted by normals to two distinct internal directions. Each unnormalized normal has coordinates of absolute value at most eight, by the two-by-two determinant formula for entries of absolute value at most two. Primitive reduction preserves the bound.

I used that bound to perform an independent enumeration, without invoking the construction's cross-product routine. I scanned all primitive sign-normalized integer triples of height three to eight. From 1,968 projective candidates I retained those with at least two of the 49 internal rays in their exact integral perpendicular plane. This left 300. Imposing degree at least three and a neighbor pair with zero dot product excluded every lone outsider. Repeating those tests after inserting the other outsider when orthogonal gave 24 unordered pairs. I compared their projective directions (ratios to the first nonzero coordinate using rational arithmetic) with the independently generated 48 signed permutation images of the representative pair. The two sets coincided exactly. Requiring a triple in the full host only relaxes the necessary condition on a vertex of the unknown subconfiguration, so it cannot discard a feasible critical example.

## Independent check of the two lower-bound certificates

I reconstructed all orthogonal edges and triangles on the 51 directions directly from the supplied coordinates. I checked the finite certificate rows as ordinary assignments, then replaced the supplied recursive hitting-set verifier with a Boolean SAT encoding. This second calculation used CaDiCaL 1.9.5 (PySAT interface) and Sinz sequential counters. It uses neither the author's recursive hitting-set branching nor the Glucose solver/totalizer encoding used to find the cuts.

For each certificate row \((D,I)\) I verified that \(I\subseteq Q\setminus D\), that no orthogonal pair has both vertices in \(I\), and that every retained full basis meets \(I\) exactly once. If an uncolorable selected set \(S\) avoided \(D\), restricting this coloring would color \(S\), a contradiction. Introduce membership variables \(x_i\) and put the disjunction \(\bigvee_{i\in D}x_i\) into the test formula for every validated row.

- For the two-outsider threshold, force membership variables 50 and 51 and enforce \(\sum_{i=1}^{51}x_i\le33\). Use separate color variables \(c_i\), \(1\le i\le49\). For each internal edge add \(\neg x_i\lor\neg x_j\lor\neg c_i\lor\neg c_j\); for each internal triple add \(\neg x_i\lor\neg x_j\lor\neg x_k\lor c_i\lor c_j\lor c_k\). These clauses require exactly the colorability of the selected internal part. This requirement holds for every critical candidate because it is a proper subset. With the 153 certified cuts, the resulting 1,492-clause test was UNSAT.
- For the 30-ray claim, use the 129 validated cuts and \(\sum_{i=1}^{51}x_i\le30\), without forcing outsiders or demanding internal colorability. The resulting 1,380-clause test was UNSAT. A hypothetical uncolorable set with at most two outsiders has a critical subset with zero, one or two outsiders. In the zero case it embeds in the host already, the one case was excluded, and every two case embeds after one signed coordinate permutation. This justifies the conclusion about every orthogonal frame, including for noncritical original sets.

Both instances had 145 pairs and 27 triples on the host. The selector proof only needs the cuts as necessary conditions. Their exhaustiveness as a list of all possible colorable supersets is unnecessary.

## Witness, transformations and prior work

I separately solved the direct pair/triple formula for the 34-ray witness using the same independent solver. Its 80 pair clauses and 19 triple clauses were unsatisfiable. Each of the 34 one-vertex deletion formulas was satisfiable; I tested each returned bit assignment against the actual remaining pairs and triples. The witness had exactly the two declared exterior rays.

The internal primitive squared lengths are \(1,2,3,5,6,9\). Thus a squared overlap within the host cannot have a factor seven in its reduced denominator. I also enumerated all the internal squared overlaps and their reduced denominators were \(1,2,3,4,5,6,9,10,12,15,18,25,27,30,36,45,54,81\). The witness contains representatives \((1,0,0)\) and \((1,-3,-2)\) with overlap squared \(1/14\). This excludes a completely internal embedding after any common orthogonal or unitary change of frame. Criticality and part (i) then exclude every one-outsider frame. In this way the claimed minimum of two essential outsiders under frame change is attained.

The recorded official checker accepted the 34-ray construction at level A/L1 and did not flag a record improvement. It verifies the witness alone. The local lower bound uses the independent calculations above. I checked [Kernaghan's revised alphabet classification](https://arxiv.org/abs/2603.16988v10), [the 25-ray Yu–Oh extension result](https://arxiv.org/abs/2604.19947) and [the reported unrestricted 25-ray lower bound](https://arxiv.org/abs/2611.35799). These distinguish the present host-neighborhood statement from known global and restricted size results. In particular the 34-ray upper witness cannot be advertised as an improvement over the Conway–Kochen 31 rays. The present review certifies no claim that the abstract orthogonality graph is new.

## Inputs checked

| Input | SHA-256 |
|---|---|
| Working manuscript | ab9783cccef5befcb2570fa7470e3a55ee81fee54a01d83a47228b0876e0089b |
| 34-ray witness | bdb48b1a439efd86fb72d98977300bb75a5d112d94d7d43749bf426b6f801329 |
| 33-ray conditional exclusion | e036b5834827b85d4e15504b6737ca8594bf4b3ee4235aeeb6b7e76fad6838dd |
| 30-ray unconditional exclusion | 58db600eefbfc213c536412b8ba3fa2c289a5c431afc9df22bf931fbe69c8e70 |

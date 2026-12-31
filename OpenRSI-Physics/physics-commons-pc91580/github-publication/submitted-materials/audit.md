# Independent audit of PC-91580

**Finding.** The certificate establishes the global two-qubit bound in the prescribed frame. The alternate check below also identifies all 16 maximizing density matrices and all 16 maximizing dual vectors. Each maximizing state is a pure product, with a unique corresponding dual vector.

## Sources and conventions

I compared the [Physics Commons catalogue](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) entry with number 91580 and [issue 15749](https://github.com/OpenRSI-Foundation/physics-commons/issues/15749). In [Dutta and Tushar v5, p. 4](https://arxiv.org/pdf/2603.20792#page=4), (3) and (4) use exactly the same $Y$ sign, product frame and two-qubit factor $1/4$. Definition 3.1 uses the full $\ell_1$ distance. [Proposition 4.11](https://arxiv.org/pdf/2603.20792#page=7) gives a product example and [Corollary 4.14](https://arxiv.org/pdf/2603.20792#page=8) gives the separable maximum. The question in [Section 8.4(iv)](https://arxiv.org/pdf/2603.20792#page=17) includes entangled states. The [Lean4Human PR 3](https://github.com/lean4human/L4H-20261212-190629-E02B-EntangledQubitsExceedSeparableWignerDistance/pull/3) reports a witness for sufficiently large tensor powers of a two-qubit state. Its asymptotic argument gives no two-qubit violation.

Use $B_{4i+j}=A_i\otimes A_j$ with $i=2q+p$ for the first qubit and the same convention for $j$. Write $H_Q=\sum_{r\in Q}B_r$. In the dual variables $y=2x-\mathbf1$, the gap in units of $2C$ is
$$
\sum_r x_r\operatorname{tr}(\rho B_r)
-\max_{\tau\in\mathcal S}\sum_r x_r\operatorname{tr}(\tau B_r).
$$
The constant term cancels since $\sum_r B_r=4I$. The support-function identity for the norm and bilinear minimax apply on compact convex polytopes for fixed $\rho$. This covers mixed states.

I checked the symmetry restriction. Each even permutation of the four vertices of a regular tetrahedron is a rotation. Two odd permutations can be implemented by a single global complex conjugation, reversing both $Y$ axes, followed by local rotations. Swapping the factors transposes the grid. These operations preserve the spectra. The stabilizer rows are preserved because the rectangle rows permute and each permutation row keeps its parity. Permuting a single axis of the grid arbitrarily without its parity restriction would require a separate justification.

## What the independent verifier does

Run [audit.py](audit.py) with Python 3.10 or later in the same directory as [certificate.txt](certificate.txt). The command is `python -I -B audit.py`. The program uses only standard-library integer operations. It imports no part of the main verifier or generator. The certificate checked on 2026-12-31 has SHA-256

`33448b5cb821599f0956a05a92ed85a18f920348d5e4ecae917c02ec88545728`.

* It constructs the Pauli matrices and enumerates commuting pairs $P,Q$ of distinct nonidentity strings. The four matrices $(I\pm P)(I\pm Q)$ per pair give exactly 60 distinct quadrupled rank-one projectors. From these and the integer matrices $4B_r$, it computes the stabilizer rows $2\operatorname{tr}(\tau B_r)$ by traces. Only their labels are assigned using the shape conventions of the certificate.
* For each root $(X,Y)$ of sizes six and ten it takes the full orbit under the 576 grid maps. It checks disjointness by distinct orbit minima and counts a total of $\binom{16}{10}\binom{10}{6}=1\,681\,680$ pairs. Every prefix of an ordering with these sixth and tenth prefixes is among the 142 masks at that root. A comparison $i$ before $j$ implies $\mathbf1_Q(i)\ge\mathbf1_Q(j)$ for every prefix. Both branches are visited. Thus every total ordering has a leaf whose one fixed mixture works for all its prefixes, including any tie-breaking order.
* There are 3,087 root orbits, 5,891 comparisons, 8,978 leaves and 1,040,715 surviving mask occurrences. For each occurrence the verifier computes the rational number $\operatorname{tr}(\sigma H_Q)$ for that leaf's mixture $\sigma$. For each orbit $O$ of masks let $r_O=a/b$ be the **minimum** of all these scores in the orbit, with $b>0$. All 253 orbits occur.
* For one representative $Q$ per orbit it tests all nonempty principal minors of
$$
4b\big((\sqrt3+r_O)I-H_Q\big)
$$
by direct determinant expansion, a total of 3,795 minors. Their entries are in $\mathbb Z[\sqrt3,i]$. Reality is checked and the sign of $s+t\sqrt3$ follows by integer squaring when $s,t$ have opposite signs. All minors are nonnegative, hence the Hermitian matrix is positive semidefinite. This check uses neither a rounded spectral bound nor the shifted characteristic-polynomial test.

Thus each occurrence has $\lambda_{\max}(H_Q)\le\sqrt3+r_O\le\sqrt3+\operatorname{tr}(\sigma H_Q)$. The nested-prefix expansion of $x$ is a convex combination, including the empty and full prefixes. Using the same $\sigma$ throughout it bounds the displayed gap by $\sqrt3$. In particular no restriction of the original dual box to its binary corners has been assumed.

## A second equality check

At equality every prefix with positive coefficient must have singular slack in the preceding principal-minor test. The state must be supported on the top eigenspace for every such prefix, since the trace of a positive semidefinite slack against the state is zero. A direct count gives 912 masks.

| Least mask | Size | Orbit length | $r_O$ | Strictly improving row |
|---:|---:|---:|---:|---:|
|3|2|48|1|0|
|7|3|32|3/2|0|
|831|8|144|3|0|
|4590|8|48|3|3|
|4830|8|288|3|5|
|7918|10|16|4|none|
|13807|11|288|7/2|3|
|16383|14|48|3|0|

Move the smallest positive-coefficient prefix to its orbit representative $Q$. For each of its proper supersets $R$ among the 912 masks, test whether the sum of the two unscaled slacks
$$
(2\sqrt3+r_{O(Q)}+r_{O(R)})I-H_Q-H_R
$$
is singular. This is necessary for a common top eigenvector. Of 492 such comparisons, just $(831,53247)$ and $(4590,65518)$ pass. In each row of the table except 7918 the indicated stabilizer has expectation strictly exceeding $r_{O(Q)}$ at $Q$ and strictly exceeding $r_{O(R)}$ at every passing superset. The same stabilizer would yield a strictly smaller gap than $\sqrt3$ after summation, excluding the whole case.

Therefore the positive-coefficient prefix is unique and in orbit 7918. The coefficient is one. This forces $x=\mathbf1_T$ where $T$ consists of a cell $(a,b)$ together with the opposite three-by-three block. The 16 such masks exhaust the orbit. Their stabilizer support is four. Moreover
$$
H_T=2I+2(I-A_a)\otimes(I-A_b)
$$
has simple top eigenvalue $4+\sqrt3$. Its eigenstate is the product of the qubits with Bloch vectors antipodal to the frame vertices $a,b$. These states are distinct and attain the bound with $y=2\mathbf1_T-\mathbf1$. The one-to-one pairing gives the claimed dual uniqueness.

## Checks of the supplied verifier

I also reran [check.py](check.py) and reviewed its separate integer bisection, characteristic-polynomial shift, mask enumeration and compatibility recursion. The result was PASS with 2,512 masks at unrounded spectral thresholds, and chain counts $19,75,100,78,24$ after removing the special masks. The difference from 912 is expected. The second calculation here imposes the extra requirement that the minimum rational leaf score in the orbit reach that threshold.

As negative controls I modified copies of the certificate in memory only. Duplicating a root, comparing a site with itself and assigning a zero weight all caused rejection. Changing the first leaf's second weight from 1 to 10,000 passed the structural checks but produced a negative principal minor at mask 1. The delivered certificate was unchanged.

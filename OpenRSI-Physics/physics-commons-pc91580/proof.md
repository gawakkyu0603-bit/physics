# The two-qubit Wigner distance is maximized only by sixteen product states

**Theorem.** Use the fixed frame and the convex hull of all 60 pure stabilizer projectors in [Physics Commons PC-91580, issue 15749](https://github.com/OpenRSI-Foundation/physics-commons/issues/15749). For every two-qubit density matrix,
$$
 C(\rho)\le \frac{\sqrt3}{2}.
$$
Equality holds precisely at the 16 products of pure qubits whose individual Bloch vectors have all three coordinates of modulus $1/\sqrt3$ with negative sign product. In particular every entangled state satisfies the strict inequality.

This is a computer-assisted proof. The [certificate](certificate.txt) is plain text and the [verifier](check.py) uses only Python integers and the standard library. Its finite tasks and their mathematical justification are given below.

[Dutta and Tushar, v5](https://arxiv.org/abs/2603.20792v5), Proposition 4.11 and Corollary 4.14, give the product examples and the separable maximum. Their [section 8.4(iv), pages 17–18](https://arxiv.org/pdf/2603.20792#page=17) asks whether entanglement improves this value. The [tensor-power construction in Lean4Human PR 3](https://github.com/lean4human/L4H-20261212-190629-E02B-EntangledQubitsExceedSeparableWignerDistance/pull/3) concerns sufficiently many qubits. Here the upper bound and the classification of all maximizing density matrices concern exactly two.

## 1. A common stabilizer mixture for each ordering

Write the four frame vectors, in order, as
$$
 s_0=(1,1,1),\quad s_1=(-1,-1,1),\quad
 s_2=(1,-1,-1),\quad s_3=(-1,1,-1).
$$
These correspond to $(q,p)=(0,0),(0,1),(1,0),(1,1)$. Put $A_i=(I+s_i\cdot (X,Y,Z))/2$ and $B_{4i+j}=A_i\otimes A_j$. For $x\in[0,1]^{16}$ put
$$
 H(x)=\sum_{r=0}^{15} x_r B_r,\qquad
 h(x)=\max_{\tau\in\mathcal S}\operatorname{tr}(\tau H(x)).
$$
The dual formula for a **fixed** $\rho$ is
$$
 2 C(\rho)=\max_{x\in[0,1]^{16}}
       [\operatorname{tr}(\rho H(x))-h(x)].                         \tag{1}
$$
Indeed the $\ell_1$ norm is the support function of $[-1,1]^{16}$. Minimax for a bilinear function on two compact polytopes exchanges the minimization over stabilizer mixtures with this maximization. Substituting $y=2x-\mathbf1$ gives (1) because $\sum_r B_r=4I$ and the Wigner normalization is $1/4$.

Identify a subset $Q$ of the 16 sites with its indicator vector and write $H_Q=H(\mathbf1_Q)$ and $F(Q)=\lambda_{\max}(H_Q)$. Given any ordering of the sites, let $Q_k$ be its first $k$ sites, with $Q_0=\varnothing$. Our key finite assertion is

> For each ordering there is a **single** stabilizer mixture $\sigma$ such that
> $F(Q_k)-\operatorname{tr}(\sigma H_{Q_k})\le\sqrt3$
> for all $0\le k\le16$.

To see why this suffices, order the coordinates of $x$ nonincreasingly as $t_1,\ldots,t_{16}$, with $t_0=1,t_{17}=0$. Ties can be resolved arbitrarily. Then
$$
 x=\sum_{k=0}^{16}(t_k-t_{k+1})\mathbf1_{Q_k}.
$$
The coefficients are nonnegative and sum to one. Since $h(x)\ge\operatorname{tr}(\sigma H(x))$ for this same mixture, the bracket in (1) is at most
$$
 \sum_{k=0}^{16}(t_k-t_{k+1})\,
      [F(Q_k)-\operatorname{tr}(\sigma H_{Q_k})]\le\sqrt3.           \tag{2}
$$
This is how the certificate covers the full continuous box, including boundaries where several stabilizers tie. Checking each binary vertex separately with an unrelated mixture would not yield (2).

## 2. Stabilizer rows and symmetries of the fixed frame

Define $G_{\tau,r}=2\operatorname{tr}(\tau B_r)$. The following list specifies all rows and their zero-based indexing in the certificate.

* First come the 36 matrices with value two on a $2\times2$ rectangle, zero elsewhere. Order the two-element row set lexicographically, then the column set lexicographically.
* For each permutation $p$ of $0,1,2,3$ in lexicographic order put $P_{ij}=\mathbf1_{j=p(i)}$. Append $2P$ if $p$ is odd, and $J-2P$ if $p$ is even, where $J$ is the all-ones matrix.

Indeed a commuting Pauli pair whose generated stabilizer has a weight-one string gives a product of single-qubit Pauli eigenstates. Each single-site expectation of $A_i$ then selects two of the four sites, with value one there. The six eigenstates select the six pairs. Otherwise the two generators act on different nonidentity axes at each qubit and their product supplies the third correlation. Such a projector has the form
$$
 \frac14\left(I\otimes I+\sum_{a,b=1}^3 R_{ab}\sigma_a\otimes\sigma_b\right),
 \qquad (\sigma_1,\sigma_2,\sigma_3)=(X,Y,Z),
$$
where $R$ is a signed permutation matrix with determinant $-1$. This sign follows from $XY=iZ$ and the corresponding product on the permuted axes. Choosing the axis permutation and two eigenvalue signs gives all 24 such matrices. Its expectation of $A_i\otimes A_j$ is $(1+s_i^\mathsf{T}R s_j)/4$. The map $R$ either takes the tetrahedron to itself, inducing an odd permutation, or $-R$ takes it to itself, inducing an even one. Here the sign of a tetrahedron permutation equals the determinant of the orthogonal map, by oriented volume. The tetrahedral dot products $3,-1$ give exactly the two permutation rows above.

Use the group of transformations of the $4\times4$ grid consisting of row and column permutations of equal parity, with optional transpose. Its order is $24^2=576$. It preserves the row list as a set. It also preserves the spectrum of $H_Q$ on transforming $Q$. For even permutations the local orthogonal maps are rotations and are induced by single-qubit unitaries. For two odd permutations, first take global complex conjugation in the computational basis, which reflects both Bloch spheres in the $Y$ coordinate, and then apply local rotations. Transposition of the grid exchanges the qubits. This proves the symmetry statements within the prescribed frame.

## 3. Integer spectral bounds

Write $D=10^6$. For each subset $Q$ the verifier computes
$$
 U_Q=\left\lceil D(F(Q)-\sqrt3)\right\rceil.                       \tag{3}
$$
Only 253 orbit representatives require this computation. Each subset is stored as the integer $\sum_{r\in Q}2^r$. The verifier scans increasing integers and assigns each orbit exactly once.

For clarity, $4H_Q$ has Gaussian integer entries because its summands are $(2A_i)\otimes(2A_j)$. Compute the monic polynomial
$$
 p_Q(z)=\det(zI-4D H_Q)
$$
by summing its signed principal minors, each evaluated by the permutation formula. Its coefficients are real integers. For an integer $u$, all coefficients of
$$
 p_Q(z+4u+4D\sqrt3)
$$
are nonnegative if and only if $u\ge D(F(Q)-\sqrt3)$. If the bound holds the polynomial is a product of linear factors with nonnegative constant terms. Otherwise it has a strictly positive real root, impossible for a monic polynomial with nonnegative coefficients.

The test therefore permits integer bisection. The initial bracket $[-32D,32D]$ suffices since $\|B_r\|=(1+\sqrt3)^2/4$ and there are only 16 summands. The verifier checks the final test at both $u$ and $u-1$. The coefficients use pairs of integers for $\mathbb Z[\sqrt3]$, with an opposite-sign comparison reduced to comparing $a^2$ with $3b^2$. Thus even exact equality is detected.

## 4. A covering tree for all orderings

Let $X=Q_6$ and $Y=Q_{10}$. Up to the group in section 2, enumerate the least $X$ in each orbit of six-element sets, then the least $Y\supset X$ of size ten in each orbit under the subgroup fixing $X$. Every ordering is carried into one of these 3,087 cases. At its root every prefix lies in the family
$$
 \mathcal D(X,Y)=\{Q:Q\subseteq X\}
 \cup\{Q:X\subseteq Q\subseteq Y\}
 \cup\{Q:Y\subseteq Q\}.
$$
This family contains $64+16+64-2=142$ masks.

The text certificate uses preorder traversal with three types of lines.

* **R** followed by $X,Y$ starts a root. Its position and labels must match the verifier's own enumeration.
* **B** followed by $i,j$ compares distinct sites. The first subtree keeps precisely the current masks with $\mathbf1_Q(i)\ge\mathbf1_Q(j)$. The second keeps those satisfying the reverse inequality.
* **L** followed by pairs $(a,n_a)$ gives a mixture of the indexed stabilizer rows with positive integer weights. Let $M=\sum_a n_a$. For **every** surviving mask the verifier requires
$$
 D\sum_a n_a\sum_{r\in Q}G_{a,r}\ \ge\ 2 M U_Q .                  \tag{4}
$$

If site $i$ precedes $j$, all prefixes survive in the first child. If $j$ precedes $i$, all survive in the second. Inductively every ordering has a leaf containing all its prefixes. There is no requirement to match the number of orderings to the number of leaves. By (3) and (4), the mixture with weights $n_a/M$ satisfies the finite assertion in section 1. The verifier reads both children at each split, all roots and no surplus lines.

The run has 5,891 comparisons and 8,978 leaves, with maximum depth eight and 1,040,715 checks of (4). This proves the upper bound.

## 5. Exact equality cases

For $a,b\in\{0,1,2,3\}$ let $T_{ab}$ consist of $(a,b)$ together with the nine sites outside both row $a$ and column $b$. Then
$$
 H_{T_{ab}}=A_a\otimes A_b+(2I-A_a)\otimes(2I-A_b).
$$
The eigenvalues of each single-qubit operator $A_i$ are $(1\pm\sqrt3)/2$. The joint product basis gives eigenvalues $4+\sqrt3,4-\sqrt3,1,1$ for this mask. The simple top eigenvector uses the smaller eigenvalue of both single-qubit operators, so its Bloch vectors are $-s_a/\sqrt3$ and $-s_b/\sqrt3$. In the table of section 2 the maximum expectation on this mask is four. A rectangle inside the nine sites attains four, and every permutation overlaps the mask in at least two sites. Formula (1) therefore gives equality for the 16 stated products.

Conversely take an attaining state and an optimal $x$ in (1), which exists by compactness. Equality all the way through (2)–(4) forces every positive-coefficient prefix $Q$ to satisfy
$$
 \operatorname{tr}(\rho H_Q)=F(Q)=\sqrt3+U_Q/D .                 \tag{5}
$$
Consequently $\rho$ is supported on the top eigenspace of each such $H_Q$. If one of these masks is a $T_{ab}$ the state is already determined by simplicity.

To rule out all other cases, the verifier records the 2,512 masks with zero constant coefficient in the shifted polynomial at $u=U_Q$, exactly the masks satisfying the second equality of (5). Delete the 16 masks $T_{ab}$. Two remaining masks $Q,R$ can occur together in (5) only if
$$
 \det\left((4U_Q+4U_R+8D\sqrt3)I-4D(H_Q+H_R)\right)=0.          \tag{6}
$$
Indeed any common maximizing vector is in the kernel. This test uses the same characteristic polynomial routine with two masks.

Enumerate all nonempty strictly nested chains of remaining masks satisfying (6) for every pair. It suffices to take the smallest member up to symmetry. The verifier extends a chain by each proper superset of its last member still compatible with every earlier member. At lengths one through five the counts are respectively $19,75,100,78,24$, with no longer chain. For each enumerated chain the verifier finds a common row $a$ with
$$
 D\sum_{r\in Q}G_{a,r}>2U_Q
$$
for every member $Q$. Applied to the positive-coefficient prefixes this row makes the bound in (2) strict, a contradiction. This completes the classification for arbitrary density matrices.

There is also a unique optimal dual vector for each maximizing state. For its pair $a,b$, take a product $\tau_a\otimes\tau_b$ of single-qubit stabilizer mixtures with Bloch vectors $-s_a/3,-s_b/3$. Each mixture assigns equal weights to the three signed Pauli-axis states in the indicated octant. Then $\operatorname{tr}(\tau_a A_i)$ is zero at $i=a$ and $2/3$ otherwise. For the maximizing factor these values are $(1-\sqrt3)/2$ and $(1+1/\sqrt3)/2$ respectively. Hence every entry of $W_\rho-W_{\tau_a\otimes\tau_b}$ is nonzero and its positive set is precisely $T_{ab}$. The corresponding sign vector $y=2\mathbf1_{T_{ab}}-\mathbf1$ realizes the $\ell_1$ norm, which is $\sqrt3/2$ since the product mixture attains four on $H_{T_{ab}}$. Any optimal dual vector must attain this same norm against the fixed difference, so all 16 signs are forced. In particular these are exactly the 16 maximizing dual vectors in the original box.

## Reproduction

Place [check.py](check.py) and [certificate.txt](certificate.txt) together and run `python -I -B check.py` with Python 3.10 or newer and assertions enabled. Compare the [recorded output](check_output.txt). No optimizer is required. The optional [generator](generate.py) uses NumPy to search for weights and comparisons. Its floating-point search is outside the proof. The [work record](log.md) describes the search and checks.

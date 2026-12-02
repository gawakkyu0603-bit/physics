# A second proof in the real two-error class

Suppose $\mathcal E\subset M_n(\mathbb C)$ has a basis $A,B$ with real entries in common input and output orthonormal bases. Independent changes of input and output bases are allowed. If $n\ge6$, $\mathcal E$ has a two-dimensional correcting subspace that admits a real orthonormal basis in these input coordinates.

Let $S_0=I,\ S_1=A^{\mathsf T}A,\ S_2=B^{\mathsf T}B,\ S_3=(A^{\mathsf T}B+B^{\mathsf T}A)/2$ and $K=(A^{\mathsf T}B-B^{\mathsf T}A)/2$. The four $S_j$ are real symmetric and $K$ is real skew-symmetric. Consider the projective zero set
$$
 X=\{[z]\in\mathbb{CP}^{n-1}:z^{\mathsf T}S_jz=0,\ 0\le j\le3\}.
$$
For $n\ge6$, the intersection of at most four projective hypersurfaces in this space is nonempty and connected. For a short proof, apply the affine-cover vanishing argument in the main note with the quadratic Veronese embedding, $N=n-1,\ D=4$. Vanishing of relative $H^0,H^1$ identifies $H^0(X;\mathbb F_2)$ with $H^0(\mathbb{CP}^{n-1};\mathbb F_2)=\mathbb F_2$. Real coefficients preserve $X$ under coordinatewise conjugation. The continuous real function $z^*(\mathrm iK)z/(z^*z)$ changes sign under this involution, so connectedness forces a zero.

Normalize that $z$ to unit length and take $x=z,\ y=\bar z$. The equation $z^{\mathsf T}z=0$ gives $x\perp y$. For every $S_j$ the two equal diagonals are real and conjugate, and the off-diagonal is zero by the defining quadrics. For $\mathrm iK$ both diagonals are zero by the additional sign condition and its off-diagonal vanishes by alternation. The products defining Knill–Laflamme are complex linear combinations of these generators. Since $z^{\mathsf T}z=0$, the vectors $\sqrt2\operatorname{Re}z,\sqrt2\operatorname{Im}z$ are real orthonormal and span the same complex code. This argument avoids equivariant cohomology.

The cutoff is sharp within real error pairs, even allowing arbitrary complex codes. On $\mathbb R^5=\mathbb R\oplus\mathbb R\oplus\mathbb R\oplus\mathbb R^2$, use diagonal block pairs $(0,0),(1,0),(0,1),(I_2,I_2+J)$ with $J=\left(\begin{smallmatrix}0&-1\\1&0\end{smallmatrix}\right)$. The three symmetric product coordinates are respectively $(0,0,0),(1,0,0),(0,1,0),(1,2,1)$; their affine independence puts all four block projections in the product system. A hypothetical correcting two-plane must compress each of the three rank-one projections to zero, so it equals the final $\mathbb C^2$ block. On it $A^{\mathsf T}B=I_2+J$ is nonscalar. Duplicating the common-zero one-dimensional block yields a real $n=6$ example whose largest code is exactly two, since every block has dimension at most two. The construction differs in coordinates from the published complex diagonal example; over $\mathbb C$ its last block diagonalizes with a conjugate character pair.

For general complex $A,B$, the real symmetric/one-skew decomposition in this note can fail. The projective-product proof treats that case.

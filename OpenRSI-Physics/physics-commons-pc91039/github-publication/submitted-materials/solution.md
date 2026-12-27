# Two outlier clusters in thin rotating vortex arrays

**Yohtaro Soga** (Independent researcher)

## 1. Results and prior work

For [PC-91039, proposed by Xinglang Zhang and Zhiqing Cui in #9293](https://github.com/OpenRSI-Foundation/physics-commons/issues/9293), take distinct planar points satisfying
$$
 z_i=\frac1N\sum_{j\ne i}K(z_i-z_j),\qquad K(z)=z/|z|^2.
$$
Count solutions modulo orthogonal transformations and permutations, requiring $0<V<C$ for $V=\min_{|u|=1}\sum_i (u\cdot z_i)^2$. Assume $C>0$ with $3C/2$ nonintegral. Put $M=\lfloor 3C/2\rfloor$.

**Partial theorem.** For $M=0,1,2,3$ the eventual counts are respectively
$$
 0,\quad 1,\quad 4,\quad 9 .
$$
For every fixed $M$, the following lower bound holds for all sufficiently large $N$. Put $d_j=1+\lfloor j/2\rfloor$ for $j\ge0$. Then
$$
 A_N(C)\ \ge\
 \sum_{k=1}^{M}\left[
 \sum_{0\le j<k/2}d_j d_{k-j}
 +{\bf1}_{2\mid k}\binom{d_{\lfloor k/2\rfloor}+1}{2}
 \right] .
$$
This counts only solutions with reflection in the short axis. The right side is $M^4/192+O(M^3)$ as $M$ increases. The threshold in $N$ may depend on $C$.

[Zhang and Cui, *Counting thin vortex configurations*, #9293, fixed manuscript](https://github.com/DelicateNorman/thin-vortex-rows/blob/8068d26c87a83d46bb71d0fba1407477ae00cc6c/proof.tex), abbreviated ZC, give the first two windows and quantization. I use their row estimates. The new steps eliminate a forced row for multiple outliers, resolve the internal scale at each site, count all branches through three outliers, and produce a family at every higher level without assuming nondegeneracy. Stabilization for $M\ge4$ remains open.

Use these inputs from ZC §§1–5. On a subsequence of any bounded-$V$ sequence, in principal coordinates, $k$ points tend to the two sites $P_\pm=(0,\pm b)$, $b=\sqrt{2/3}$, with $k$ fixed. The remaining $m=N-k$ points $(x_i,y_i)$ satisfy
$$
 |x_i|\le\sqrt2,\quad\|y\|_2=O(N^{-1/2}),\quad
 x\ \text{has limiting empirical law}\ \mu(dt)=\pi^{-1}\sqrt{2-t^2}\,dt
$$
on $[-\sqrt2,\sqrt2]$. Thus $V\to 2k/3$, and if $k=0$ the sequence is eventually collinear. For a thin row write
$$
 (Af)_i=N^{-1}\sum_{j\ne i}\frac{f_i-f_j}{|z_i-z_j|^2},
 \qquad E(f)=f^T Af .
$$
ZC (5) gives $E(f)\ge (2-o(1))\|f\|_2^2$ for unit vectors asymptotically perpendicular to $1,x$ (vanishing norm of their orthogonal projection onto the span). This estimate needs only the row law and uniform thinness with the stated horizontal bound. A bound $\sqrt2+o(1)$ works by scaling the row down.

## 2. Eliminating the row

Use the increasing Hermite row $h$ of $m$ points normalized by $h_i=N^{-1}\sum_{j\ne i}(h_i-h_j)^{-1}$. As in ZC §§1–3 its limiting law is $\mu$ and $|h_i|\le\sqrt2$. Write the row as $(h+\xi,y)$, imposing $h^Ty=0$. Retain all horizontal equations and project the vertical row residual onto $h^\perp$. The positions $Z=(Z_1,\ldots,Z_k)$ of the outliers can for now vary independently in fixed small closed disks about their assigned sites, even coinciding. Only row equations are being solved.

Here are details of the modification of ZC §§6–7. On the gauge slice use
$$
 \|u\|_*^2=\|u\|_2^2+\frac1N\sum_{i<j}
 \frac{|u_i-u_j|^2}{(h_i-h_j)^2},\qquad u=(\xi,y).
$$
The bare row derivative is $D=\operatorname{diag}(I+A_h,I-A_h)$ where $A_h$ is the row operator at $(h,0)$. Its scalar spectrum for $A_h$ is $0,\ldots,m-1$ with $h$ the sole degree-one mode, by polynomial triangularity. The inverse on the slice from dual to primal norm has bound 3. The projected forcing $f$ from the outliers at the bare row has norm $O(N^{-1/2})$ in Euclidean and dual norms. The linear response $D^{-1}f$ has relative chord change
$$
 s(u)=\max_{i<j}|u_i-u_j|/|h_i-h_j|=o(1)
$$
uniformly. Indeed approximate $N$ times the original forcing to error $\eta$ by bounded-coefficient polynomials in $h$ of fixed degree, uniformly in $Z$. Projection subtracts a bounded multiple of $h$. The inverse preserves bounded coefficients on these projected polynomials, by the triangular formula of ZC §6, skipping the missing mode (solve downwards, then enforce orthogonality). The polynomial part after division by $N$ contributes $O_\eta(1/N)$ and the error contributes $O(\eta)$ by $s(u)\le\sqrt N\|u\|_*$.

After subtracting $Du-f$ from the projected equations the remainder vanishes at zero and has Lipschitz bound $O(\sigma+N^{-1})$ from primal to dual norm on small balls where $s\le\sigma<1/2$. This follows by pairing the differentiated row interactions with differences as in ZC (6). The external derivative contributes $O(k/N)$. Hence iteration with $D^{-1}$ contracts on a ball of radius $\epsilon/\sqrt N$ around the linear response for small fixed $\epsilon$ and large $N$. The center moves by $o(N^{-1/2})$, so the fixed point satisfies
$$
 s(u)=o(1),\qquad \|u\|_*+\|\partial_Zu\|_*=O(N^{-1/2}).
$$
Indeed the full projected row derivative has bounded inverse by the same estimate, and its forcing derivative in $Z$ is $O(N^{-1/2})$ in dual norm. This also proves smooth dependence. The construction commutes with horizontal and vertical sign changes, reversing the row order under horizontal sign change, and with relabeling outliers.

If now every outlier equation holds, the remaining vertical row residual is a multiple of $h$. The total torque of the residual is identically zero by pair antisymmetry and radial forces. Since $(h+\xi)^Th>0$, that multiple vanishes.

## 3. Exhaustion of all thin solutions

For an actual bounded-moment sequence the row slopes go uniformly to zero. To verify the extension of ZC §§8–9, in principal coordinates put $Y=Ny$. Then $\|Y\|_2=O(\sqrt N)$, $E(y)=O(N^{-1})$ by the vertical equations, and uniformly
$$
 (I-A)Y=g(x)+o(1),\qquad
 g(t)=-(k_+-k_-)b/(t^2+b^2)
$$
where $k_\pm$ denote site occupancies. This is again an even function. For fixed polynomials $p$ one has $Ap(x)=(\mathcal L p)(x)+o(1)$ uniformly, with the polynomial operator of ZC §5. Indeed the horizontal residual from the outliers is $O(N^{-1})$, and the normalized weight omitted in replacing horizontal squared gaps divided by squared distances by 1 in the Taylor remainder is at most $E(y)$. Choose $p$ even with $(I-\mathcal L)p$ within $\eta$ of $g$ uniformly, possible by the even polynomial spectrum. Set $r=Y-p(x)$. Then $\|(I-A)r\|_2/\sqrt N\le\eta+o(1)$. Its projection estimate for $r$ itself onto the constant and linear modes is $O(\eta)+o(1)$ in this normalized norm, by summation and $x^Ty=-\sum_j Z_{jx}Z_{jy}=o(1)$ and evenness. Since $(I-A)x=O(N^{-1})$ entrywise, the spectral bound on the perpendicular part gives $\|r\|_2/\sqrt N=O(\eta)+o(1)$ and $E(r)/N=O(\eta^2)+o(1)$. Thus every vertical chord fraction is at most $\|p'\|_\infty/N+\sqrt{E(r)/N}$. Let $\eta\to0$ after $N\to\infty$.

Order the row by $x$. The ordered abscissae differ from $h$ by $o(1)$ uniformly by convergence to the same strictly increasing continuous distribution function on the support, including the uniform endpoint bounds. Rotate by $O(1/N)$ to put the row in the gauge of §2, using $h^Tx\asymp N$ and $h^Ty=O(1)$. This preserves order and small slopes. Compare with the constructed row for precisely these rotated outliers. Along the straight interpolation the slopes remain uniformly small and the spectral bound applies. For the row differences $(u,v)$, $h^Tv=0$, and the constant projection of $v$ has norm $O(\|(u,v)\|_2/N)$ by subtracting the summed vertical equations (the projection preserves the sum and the external row derivative is $O(N^{-1})$). So
$$
 E(v)\ge 2\|v\|_2^2-o(\|(u,v)\|_2^2)
$$
uniformly on the segment, since every intermediate horizontal vector differs from $h$ by $o(\sqrt N)$ in norm. Pair the projected residual difference with $(u,-v)$. The mixed terms from row pairs cancel as in ZC §10, leaving a lower bound
$$
 \|u\|_2^2-\|v\|_2^2+(1-o(1))(E(u)+E(v))
 -O(N^{-1})\|(u,v)\|_2^2 .
$$
Its integral can vanish only for equal rows.

For the constructed solutions the principal long axis tends to horizontal, since the row has second moment of order $N$ horizontally and the total vertical moment is bounded. Thus equivalence can only align the two long directions up to sign and an $o(1)$ rotation. This identifies the row and outliers separately. After sign choices the small rotation preserves row ordering. It must be zero by the gauge condition and $h^Tx>0$. Only permutations and the two coordinate sign changes remain.

## 4. Resolving both sites

Set $\tau=\sqrt{2/N}$ and write $Z_i=P_\pm+\tau W_i$ according to the site. We prove that for actual thin solutions the $W_i$ are bounded and stay separated within each site. The limiting systems, one per site, are
$$
 D_0 W_i=\sum_{j\ne i}K(W_i-W_j),\qquad D_0=\operatorname{diag}(1,3), \tag{1}
$$
with sums only within that site.

First evaluate the row contribution at a field point $z$ in either disk. The bare row Cauchy transform $G_N=N^{-1}\sum_i(z-h_i)^{-1}$ satisfies
$$
 G_N^2-2zG_N+2m/N+G_N'/N=0
$$
by the Hermite differential equation. On slightly enlarged disjoint disks off the real axis $G_N$ converges uniformly to $G(z)=z-\sqrt{z^2-2}$ with the branch at infinity. The derivative stays bounded, so the separated roots give $G_N=G+O(N^{-1})$, also with one derivative by analyticity. The constructed row changes the force and its field derivative by $O(N^{-1})$ by §2 and Cauchy–Schwarz in the normalized sum. The derivative coming through the dependence of the row on $Z$ is likewise $O(N^{-1})$.

Write $B_i$ for the residual at outlier $i$ excluding its own site interactions. The other site costs $O(N^{-1})$ in value and derivative. Thus
$$
 B_i=Z_i-\overline{G(Z_i)}+O(N^{-1})\qquad\text{in }C^1,
$$
in complex notation. The main term vanishes at $P_\pm$ with real derivative $D_0/2$ as $G'(P_\pm)=1/2$. Sum the scalar products of $Z_i-P_\pm$ with $B_i$ over a site of size $j$. The internal pair forces give exactly $\binom j2/N$. By local positivity of the main derivative this controls the sum of squared distances from the site by $O(N^{-1})$, proving boundedness. The rescaled equations are
$$
 (2/\tau)B_i=\sum_{\ell\ne i}K(W_i-W_\ell)
$$
within each site, with left side converging to $D_0 W_i$ in $C^1$ on bounded sets. If some scaled points tend to the same limit, pair their equations with their displacements from that common limit and sum over the entire coincident group. External terms and left sides contribute $o(1)$ while internal terms give the positive number of pairs. This excludes collisions in the limit.

Conversely, any labeled pair of solutions of (1) with invertible Jacobians lifts to a unique nearby labeled solution for every sufficiently large $N$. Indeed the reduced residuals converge in $C^1$ near it, so iteration using the inverse limiting derivative is a contraction on a small fixed closed ball. The omitted row equation holds by torque. This correspondence respects both sign changes and permutations by uniqueness. The vertical moment in the gauge tends to $2k/3$ and equals $V+o(1)$, since the off-diagonal moment is bounded by §2 while the horizontal moment grows linearly.

## 5. Counts through three outliers

At size zero or one the site is empty or has a single point at zero. For any size $j\ge2$ a collinear solution has to be a horizontal or vertical row. Summation gives centering, and (1) makes the line an eigendirection. Strict convexity in the ordered chamber gives just one row in each direction. For a row with axial coefficient $\alpha$ and transverse coefficient $\beta$, the derivative splits into spectra
$$
 \alpha(1+\ell),\qquad \beta-\alpha\ell,\qquad 0\le\ell<j
$$
by the Hermite calculation of §2 after scaling. Both rows are simple through size three.

For a noncollinear triple let $X,Y$ be its coordinate columns. The weighted graph Laplacian with edge weights equal to reciprocal squared distances has eigenvectors $X,Y$ with eigenvalues 1 and 3, respectively. They are centered and orthogonal. After relabeling,
$$
 X_i=A\cos\theta_i,\qquad Y_i=B\sin\theta_i,\qquad
 \theta_i=\theta+2\pi i/3,\quad i=0,1,2,
$$
for positive $A,B$. From the two spectral projections the weight opposite $i$ is $(4/3)\cos^2\theta_i$. Multiplying by the squared opposite edge gives
$$
 4u_i[A^2(1-u_i)+B^2u_i]=1,\qquad u_i=\cos^2\theta_i.
$$
At least two $u_i$ coincide. The three doubled angles are equally spaced, so that the remaining cosine of the doubled angle is $1$ or $-1$. The latter would give $u_i=0$. Thus the three values are $1,1/4,1/4$, giving $B^2=1/4$ and $A^2=5/4$. This triangle and its horizontal sign reversal exhaust the possibilities, and both solve (1) by the same projection formula.

The triangle derivative has determinant $-90$. For verification use the points with coordinate vectors $(\sqrt5/4)(2,-1,-1)$ and $(\sqrt3/4)(0,1,-1)$. Add to the block diagonal $D_0$ the pair Laplacians with matrix weights
$$
 T(e)=2ee^T/|e|^4-I/|e|^2
$$
for each edge vector $e$. Conjugating by the coordinate scalings above gives the rational determinant calculation in check.py.

For one outlier there is one class. For two there are two classes with both at one site and one with split occupancy. For three, a single occupied site gives three classes, including the triangle modulo horizontal sign reversal. A pair at one site and singleton at the other give two more. These counts already identify the two site choices by vertical sign reversal. Compactness and local uniqueness in §4 exclude extra solutions along any subsequence, since there are only finitely many labeled limits at these sizes. The successive increments $1,3,5$ prove the first assertion.

## 6. A lower bound without simple roots

Fix the two occupancies. In each site of size $j$ choose an involution with $r$ transpositions for any $0\le r\le\lfloor j/2\rfloor$. Restrict the scaled variables to the fixed space of the combined involution and sign change of the horizontal coordinate. This prescribes $j-2r$ points on the vertical axis and $r$ pairs straddling it, since coincidences within a site are forbidden. Each such space contains collision-free points.

The limiting residual in §4 is the gradient of the sum of site potentials, each with indices in just one site,
$$
 \Phi(W)=\frac12\sum_i W_i^TD_0 W_i-\sum_{i<j}\log|W_i-W_j|.
$$
It diverges to positive infinity at infinity and at bounded collisions. The exact scaled residual is also a gradient. Substitute the smooth row of §2 and the scaled positions into
$$
 \frac{2}{\tau^2}\left(\frac12\sum_i|z_i|^2-\frac1N\sum_{i<j}\log|z_i-z_j|\right)
$$
with sums over the full array. Derivatives through the row vanish because its residual is perpendicular to the slice. The reduced potential is invariant under the combined symmetry.

After subtracting the within-site negative logarithms from both potentials the remaining gradients converge uniformly on every fixed ball, including the coincidence sets, by §4. Normalize the smooth parts at zero and integrate along segments to obtain uniform convergence of the potential differences there. In the fixed space take a compact sublevel of the limiting sum cut strictly above a collision-free test value. The exact potential has a minimum there, away from the sublevel boundary in the fixed space for all large $N$. Its gradient vanishes on the fixed space and hence everywhere at that point, since the gradient itself belongs to the fixed space. This gives a full solution, again with $V\to 2k/3$.

By §3 the two counts of straddling pairs, attached to their respective occupancies, distinguish these solutions up to site exchange. For unequal occupancies the numbers of choices multiply. Equal occupancies give unordered pairs with repetition. Summing yields the bound in §1, since any finite set of levels can be handled simultaneously. Using $d_j=j/2+O(1)$ gives $k^3/48+O(k^2)$ per level. Already at size four the horizontal row has a zero transverse eigenvalue. The existence argument bypasses this obstruction but gives no local multiplicity there.

OpenAI Codex assisted with analysis, searches, drafting, independent review and computation. All asymptotic claims are analytical. The auxiliary arithmetic can be reproduced with the Python standard library.

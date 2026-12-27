The author’s manuscript is distributed as `solution.md`. In this report `proof.md` denotes the manuscript at the indicated revision. Part III covers the version distributed here.

# Independent audit of PC-91118 and an extension to fixed radii

**Scope.** I reviewed `proof.md` at SHA-256 `c546ebda8ce56605721e23ac471346d21f1865a278b356c9076a3e014c780089`, concentrating on Sections 3–7. I find no defect affecting the lower count. The statement concerns the real form at a global minimum with fixed magnetic potential and one real phase direction removed, as in [Issue 9855](https://github.com/OpenRSI-Foundation/physics-commons/issues/9855). The proposed upper count is outside this argument.

Part I checks the submitted reasoning. Part II gives an additional argument extending the radius range to a small fixed constant, and hence the eigenvalue estimate $O_j(\kappa^{-3})$ at each fixed index. This extension is independent of the validity of the original upper radius cutoff.

## I. Audit of the manuscript

### Energy and current

The comparison on a disk in [the proposer's note, Sections 3–6](https://github.com/DelicateNorman/vortex-soft-count/blob/3f05f82f7c871f8392b6e9bbd19bbc978034d96b/proof.md) uses the minimum over both fields. This is the correct direction for a lower bound on a fixed-potential minimum. I checked the regime against [Sandier and Serfaty, Theorem 5](https://arxiv.org/pdf/1011.4617#page=19). The application of the magnetic Euler equation in that theorem is for a full minimizer on the disk. A square minimizer at a prescribed potential does not have to solve that equation. At core size $l=2\epsilon$, the two large-field conditions hold and the rescaled logarithm is $\log(1/(l\sqrt H))$. The field term after testing against the disk cutoff absorbs the $O(\sqrt H\log^2 H)$ loss within $O(H)$. The two core sizes differ by the factor two, giving exactly $3/(16\epsilon^2)$ times the integrated squared defect when the energies at the same field are subtracted.

For the local comparison on a disk of radius $s$, only the annuli of width $\epsilon$ incur extra error $O(\epsilon s)$ in the original energy units. The trial bound proportional to disk area is available by averaging the periodic energy over translations, even for a disk whose radius depends on $\epsilon$. Global minimality justifies this replacement. The commutator calculation in Section 2 has the correct sign because $\operatorname{Re}(\bar u D_i u)=-\epsilon\partial_i W/2$. The transfer from the mean bound on $q$ to that on $W$ uses $2q\le(-\epsilon^2\Delta+2)W$, the cutoff with two derivatives of size $O(\epsilon^{-2})$, and $W\ge0$. The identity comparing $q$ and $|j|^2$ requires no inverse of $u$.

### Independent signs for (5) and (6)

Use $D_i=\epsilon\partial_i-iA_i$, $G_i=D_i u$ and $T_{ik}=e\delta_{ik}-\operatorname{Re}(\bar G_iG_k)$. The equation $\sum D_i^2u=-Wu$ cancels the potential derivative in the divergence. Then

$$
 \epsilon\sum_i\partial_i T_{ik}
 =\operatorname{Re}\sum_i\bar G_i[D_k,D_i]u
 =-\epsilon\sum_i J_{ik}j_i .
$$

Here $[D_k,D_i]=-i\epsilon J_{ik}$ and $\operatorname{Re}(-i\bar G_i u)=-j_i$. Integrating against $Y_k$ gives (5). In particular $JY=\chi K_sK_sg$ gives a nonnegative left side. The derivative of the twice-convolved kernel costs $O(s^{-2})$ in $L^2$ by scaling in dimension two. The local $L^2$ norm costs $O((\epsilon s)^{1/2})$, so the exponent is $1/2-3(3/10)/2=1/20$. No derivative of the current is required.

There is a direct check of the mixed term using linearized current. For real compactly supported $h$, differentiating the first variation in the direction $ihu$ at a critical point gives the real polar form

$$
 Q_u(v,ihu)=\epsilon\int \delta j(v)\cdot\nabla h,\qquad
 \delta j(v)=\operatorname{Im}(\bar v Du+\bar u Dv).
$$

In this identity the dependence of $ihu$ on $u$ contributes a first variation and hence zero. For $X=J\nabla f$, let $v_0=X\cdot Du+ifu$. With $(\nabla X)_{ik}=\partial_k X_i$, the commutator term and $\nabla f$ cancel by $JX=-\nabla f$, giving

$$
 \delta j(v_0)=\epsilon\{(\nabla X)^t j+(X\cdot\nabla)j\}.
$$

Since $\operatorname{div}X=\operatorname{div}j=0$, integrating the second term against $\nabla h$ gives $\int ((\nabla X)j)\cdot\nabla h$. For a rotation, $\nabla X=\omega J+B$ and only $B+B^t$ survives. Thus the mixed term of $\epsilon^{-2}Q_u(\chi_z v_0-ihu)$ is precisely $-2\chi_z (S_zj)\cdot\nabla h$ under the integral. The pure phase term follows by the exact phase path. The pure rotation term follows from the triangular deformation in the polar frames. With $B=\gamma e_\theta\otimes e_r$, the square is $|B^t Du|^2=\gamma^2|e_\theta\cdot Du|^2$. In the centered gauge, $d(r^2\omega/2-f)=r^2 d\omega/2$, as needed for the compensating potential.

### The average and counting step

For $\nu=(\cos\theta,\sin\theta)$, $E_1\nu$ and $E_2\nu$ are a real orthonormal basis, hence the Fourier projection identity also holds for complex Fourier coefficients. The smoothness of $\varphi_a$ follows from the integrability of all polynomially weighted transforms. No rapid decrease in position is needed, since the shear localizes it. On the center integral the factors are $\chi(z)^2$ for the original rotation and $\chi(z)\zeta(z)=\chi(z)$ for the mixed term after replacing the gradient. The gradient error has norm $O(\sqrt{b_R}(s/R)\|g\|_2)$ by (7). The positive phase cost can be bounded by the full-plane integral of $|H_z|^2$, which has the exact normalization $b_R$ for each component. The estimate survives centers outside the cutoff support by extending the nonnegative upper bound there. Replacing $\chi(z)$ by $\chi(x)$ in the two remaining terms uses only the shear support $|x-z|\le R$. The error after division by $b_R$ is $O((R+s/R)\epsilon L)=O(\epsilon)$ uniformly in the stated range. In particular the center replacement does not restore the lost logarithm. Taylor expansion would even eliminate the linear term of the center replacement by the angular parity of the kernels, though this is unnecessary.

In Section 7 the squared error in the trial norm averages to $O(\epsilon L)=o(R^2)$, since $R^2\ge\sqrt\epsilon$. The modulus loss averages to $O(R^2\sqrt\epsilon)$. Nonnegativity of the Hessian on each trial then permits Markov's inequality on the restricted center set. A maximal separated packing has order at least $R^{-2}$, with disjoint trial supports even though the auxiliary fields were constructed globally. The separated span is real, and imposing one real orthogonality condition costs at most one dimension. This validates the lower count including residual zero modes.

### Checks

On 2026-12-27 at 06:48 UTC I reran `python -B check.py` in the supplied directory. All 9,408 integer Fourier checks passed. On the stationary interior patch the three quadrature orders gave direct and corrected costs $10.45981968864$, whereas reversing the mixed sign gave $11.20021878181$. These are diagnostics. The local identities above are direct computations. At 06:49 UTC I also tested the four-direction identities below for 1,000 angles and complex Fourier vectors with NumPy seed 118. The largest absolute residual was below $4.3\times10^{-14}$.

## II. Further argument extending the range of radii

This part describes an extension beyond the reviewed version. Keep its notation and (1)–(8), but take a small fixed $R_0>0$ and two smooth cutoffs $0\le\chi,\zeta\le1$ in the interior, with $\chi=1$ on a fixed square and $\zeta=1$ on the closed $2R_0$-neighborhood of $\operatorname{supp}\chi$. In (4), (8) and the Fourier definitions use $g=\zeta j$. The same estimates hold with this fixed cutoff. For a constant real traceless symmetric matrix $U=\sum_a c_a E_a$ write

$$
 \varphi_U=\sum c_a\varphi_a,\qquad L_U=\nabla\varphi_U=P(I-K_s)Ug .
$$

For a unit vector $\nu$, define $\tau=J\nu$, $U=\tau\otimes\nu+\nu\otimes\tau$. For any translate $\eta$ of $\chi$ by distance at most $R_0$, consider

$$
 \mathcal A(\nu,\eta)=\int\eta^2
 \left(|\tau\cdot Du|^2-2(Uj)\cdot L_U+|L_U|^2\right).
$$

I claim $|\mathcal A(\nu,\eta)|\le C\epsilon$ uniformly. This is a directional bound in place of exchanging the two cutoffs.

### Lower bound from rapid oscillations

For general compactly supported smooth real $f,h$ set $X=J\nabla f$, $B=\nabla X$, $C_X=\nabla((X\cdot\nabla)X)$. Let $\Phi_t$ be the area-preserving flow of $X$. The exact pullback identity is

$$
 \Phi_t^*A=A+dS_t,\qquad S_t=\int_0^t(A\cdot X-f)\circ\Phi_r\,dr
$$

by Cartan's formula and $JX=-\nabla f$. Transport the field by the factor $\exp(i(S_t+t h)/\epsilon)$ in the original coordinates. Its negative derivative times $\epsilon$ is $v=X\cdot Du+i(f-h)u$. The pulled-back kinetic vector is $(D\Phi_t)^{-t}(G+i t u\nabla h)$, where $G=Du$ and the superscript means inverse transpose. Expanding to order two gives

$$
 \epsilon^{-2} Q_u(v)=\int |B^tG|^2+
 2\operatorname{Re}\bar G\cdot(B^2-C_X/2)^tG
 -2((B+B^t)j)\cdot\nabla h+|u|^2|\nabla h|^2 .
$$

Indeed the inverse transpose has expansion $I-tB^t+t^2(B^2-C_X/2)^t+O(t^3)$ and the path acceleration drops out at a critical point.

For $T=\epsilon^{-1/10}$ use first $\rho=\cos$ and then $\rho=\sin$, setting

$$
 f=T^{-2}\eta\,\rho(T\nu\cdot x),\qquad h=-\eta\,\rho(T\nu\cdot x)\varphi_U .
$$

Writing $a(x)=\eta(x)\rho(T\nu\cdot x)$ gives $B=-a\,\tau\otimes\nu+O(T^{-1})$ uniformly. The leading matrix squares to zero. Furthermore $C_X=B^2+(X\cdot\nabla)B=O(T^{-1})$, since $X=T^{-1}\eta\rho'\tau+O(T^{-2})$ and $X\cdot\nu=O(T^{-2})$. Differentiating the $O(T^{-1})$ remainder in $B$ costs at most a factor $T$. The phase obeys $\|\nabla h+aL_U\|_2\le C T s\|g\|_2$. Insert these formulas, replace $|u|^2$ by its upper bound one, and add the two nonnegative form values. The identity $\cos^2+\sin^2=1$ yields

$$
 0\le\mathcal A(\nu,\eta)+C(T^{-1}+Ts)\epsilon L .
$$

All constants are uniform over the translates. Thus $\mathcal A\ge-C\epsilon$.

### Upper bound by four directions

For $\nu_j$ at angles $\arg\nu+j\pi/4$, $0\le j\le3$, the four $\tau_j$ satisfy $\sum_j\tau_j\otimes\tau_j=2I$. The coordinate vectors $c_j$ of $U_j$ in $(E_1,E_2)$ have successive angles differing by $\pi/2$, hence $\sum_j c_j\otimes c_j=2I$. Therefore

$$
 \sum_j\mathcal A(\nu_j,\eta)
 =2\left(\int\eta^2 q-2\sum_a\langle E_a(\eta g),\eta L_a\rangle
                   +\sum_a\|\eta L_a\|_2^2\right).
$$

Let $M_s=P(I-K_s)$. Its Fourier matrix is globally Lipschitz with constant $Cs$ when extended by zero at frequency zero. The derivative of the angular matrix is bounded by $C/|\xi|$ and $|1-\widehat K_0(s\xi)|\le Cs|\xi|$. The other derivative costs $Cs$. By convolution in frequency and Young's inequality,

$$
 \|[\eta,M_s]\|_{2\to2}\le Cs\int |\xi|\,|\widehat\eta(\xi)|\,d\xi\le C' s .
$$

The same estimate holds for $K_s$. Thus replacing $\eta L_a$ by $M_s E_a(\eta g)$ costs $O(s\epsilon L)$ in the sum. Applying (8) now bounds the sum by

$$
 2\int\eta^2(q-|j|^2)+2\|K_s(\eta g)\|_2^2+O(s\epsilon L)=O(\epsilon)
$$

by (3), (4), the commutator bound and the fact that $\zeta=1$ on the support of $\eta$. Since each of the other three terms is bounded below by $-C\epsilon$, this proves the claimed upper bound on the first term.

### Returning to rotations

Use the original trial $v_z$ with the modified correction $h_z=\chi(z)\sum_a \sigma_{z,a}\varphi_a$. As in Section 6, ignoring derivatives on the shear in $\nabla h_z$ costs $O(b_R(s/R)\epsilon L)$ in the integrated scaled form. Replace $|u|^2$ by one in the phase cost. In the remaining center integral take $x-z=r\nu$ at each $x$. The full main term is then bounded by

$$
 \int_0^R\!\int_0^{2\pi}\gamma_R(r)^2
 \mathcal A\big(\nu,\chi(\cdot-r\nu)\big)\, r\,d\theta\,dr
$$

with the two integrations understood as nested, $\nu=(\cos\theta,\sin\theta)$ and $\gamma_R$ the common radial shear. This is $O(b_R\epsilon)$ by the uniform directional estimate, including all $R\le R_0$. Because $R\ge\epsilon^{1/4}$, the derivative error also has that order. This proves (9) for $\epsilon^{1/4}\le R\le R_0$.

The norm estimates of Section 7 are unchanged, and the packing loses at most one dimension to the phase. Shrink the final radius cutoff by a fixed factor after obtaining the packing constant so the dimension loss is absorbed. This yields at least $aR^{-2}$ eigenvalues at most $C\epsilon^3/R^4$ throughout this extended range. In particular each fixed-index eigenvalue on the real phase complement is $O_j(\epsilon^3)$. This strengthens the lower-count construction while leaving the matching upper count unresolved.

## III. Review of the expanded manuscript

On 2026-12-27 at 06:54 UTC I checked revised Section 8 and the new introductory claim at SHA-256 `04456092725c7b3f4dc627cdb876d1cc9426bd17d6e8cf9cf861e9a5fedd749d`. The revised proof incorporates the extension above, with a different oscillation frequency and a direct cancellation of the two flow accelerations. I find both changes valid.

In detail, $T=s^{-1/2}$ makes $(T^{-1}+Ts)L=2\sqrt s L=o(1)$. With $X_\rho=T^{-1}\eta\rho'\tau+T^{-2}\rho J\nabla\eta$, summing $X_\rho\otimes X_\rho$ over sine and cosine removes both the mixed terms and the oscillations in the two diagonal terms. Because each field is divergence free, $\sum_\rho C_{X_\rho}$ is a gradient of a divergence of this nonoscillatory sum, and is indeed $O(T^{-2})$. The coefficient multiplying $C_{X_\rho}$ in (12) is the same for both tests, so cancellation occurs before estimation. The four-direction and commutator bounds in the revised text agree with Part II.

For $1\le m\le a\sqrt\kappa$, the proposed $R=\min(R_0,\sqrt{a/m})$ is at least $\epsilon^{1/4}$ for all large $\kappa$ and ensures $aR^{-2}\ge m$. Moreover $R^{-4}\le\max(R_0^{-4},a^{-2})m^2$. This verifies the stated uniform band $\lambda_m\le C'm^2\kappa^{-3}$. I found no required correction in the expanded argument.

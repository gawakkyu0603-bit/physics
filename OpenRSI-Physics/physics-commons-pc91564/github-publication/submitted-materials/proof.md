# Strict increase of transverse Stokes flux between shifted sinusoidal Navier walls

## Statement

Consider [Physics Commons PC-91564, proposal #15719](https://github.com/OpenRSI-Foundation/physics-commons/issues/15719). The channel is periodic of length $2\pi$, with $-h<y<h$. The unit-viscosity Stokes equations are
$$
 -\Delta(u,v)+\nabla p=(1,0),\qquad u_x+v_y=0 .
$$
Use periodic velocity and mean-zero periodic residual pressure. At $y=\pm h$ impose $v=0$ and $u=-b_\pm\partial_\nu u$ with the outward normal and
$$
 b_+=b(1-\varepsilon\cos(x+\theta)),\qquad
 b_-=b(1-\varepsilon\cos x).
$$

**Theorem.** For every $h,b>0$, $0<\varepsilon<1$ and $0<\theta<\pi$, the flux $Q=\int_{-h}^h u\,dy$ satisfies $Q'(\theta)>0$. In particular $Q$ is strictly increasing on the closed interval $[0,\pi]$.

The Fourier reduction and elimination are from [Zhang and Cui, fixed manuscript, §§1 and 6](https://github.com/DelicateNorman/stokes-slip-phase/blob/1897425b3aa6158482c710b4b5899cc21b3a833f/proof.md). They prove a strict minimum at alignment and monotonicity for weaker modulation or larger gaps. The difficulty is the oscillating sign of higher harmonics in the derivative. We group them by means of a determinant identity. The resulting sequences are positive mixtures of Gaussians in the Fourier index, for which the sign follows from a product on the circle.

## 1. The half-line operator

We give details of the reduction to specify the normalizations. Reflection $(x,y)\mapsto(-x-\theta,-y)$, with velocity composed with the reflection and pressure additionally negated, preserves the problem. Uniqueness follows by the energy identity for the difference, with dissipation
$\int|\nabla(u,v)|^2+\sum_\pm\int |u|^2/b_\pm$.
Thus both mean wall velocities are equal. Averaging the horizontal equation shows that $-\partial_\nu u$ has mean $h$ on each wall. Incompressibility and the impermeable boundaries make $Q$ independent of $x$. With $W$ the common mean wall velocity divided by $bh$,
$$
                   Q=2h^3/3+2bh^2 W .
$$

Let $q_n$ be the two wall coefficients of $-\partial_\nu u/h$ at frequency $e^{inx}$, upper wall first, so $q_0=e=(1,1)^{\mathsf T}$. At mode $n\ge1$ the outward derivative of the tangential velocity is $\Lambda_n$ times its wall trace. On symmetric and antisymmetric wall data the eigenvalues are respectively
$$
 L_n=\frac{2n\sinh^2 t}{\sinh t\cosh t-t},\qquad
 H_n=\frac{2n\cosh^2 t}{\sinh t\cosh t+t},\qquad t=nh .
$$
Indeed write the velocity mode as $(\psi',-in\psi)$, where $(\partial_{yy}-n^2)^2\psi=0$ and $\psi(\pm h)=0$. The respective solutions up to scale are $y\cosh(ny)-h\coth(t)\sinh(ny)$ and $y\sinh(ny)-h\tanh(t)\cosh(ny)$. Taking $\psi''(h)/\psi'(h)$ gives the stated values. Both are positive.

Set $z=\varepsilon/2$ and $U=\operatorname{diag}(e^{i\theta},1)$. The slip condition gives
$$
 (I+\Lambda_n^{-1}/b)q_n=z(Uq_{n-1}+U^*q_{n+1}).
$$
Replace $q_n$ by $U^n Y_n$, so $Y_0=e$. On the positive integers let $\mathcal A$ have diagonal blocks $I+V_n$ and both nearest-neighbor blocks $-zI$, where
$$
 V_n=\begin{pmatrix}
 a_n&-c_n e^{-in\theta}\\ -c_n e^{in\theta}&a_n
 \end{pmatrix},
 \qquad a_n-c_n=\frac1{bL_n},\quad a_n+c_n=\frac1{bH_n}.
$$
Then $\mathcal A Y=s$, where $s$ has first block $ze$ and all other blocks zero. The two components of $Y_n$ are conjugates, by uniqueness under conjugation and exchange. Write $Y_n=(u_n,\bar u_n)^{\mathsf T}$ with $u_0=1$. The mean slip law gives
$$
                 W=1-z e^*Y_1=1-\langle s,\mathcal A^{-1}s\rangle .       \tag{1}
$$
Here $u_n$ denotes an amplitude of the transformed shear. The reality of $e^*Y_1$ removes the real part in (1).

The blocks $V_n$ are positive definite and bounded. The free operator $\mathcal A_0$ obtained by setting them to zero satisfies $\mathcal A_0\ge(1-2z)I>0$. The solution has exponentially decreasing amplitudes, for example by iterating the recurrence with the inverses of $I+V_n$, whose norms are at most one. This also gives the smooth Fourier solution of the original problem by the stream functions above, conjugation at negative frequencies, and the mean equation, as in the pinned reduction. Indeed the derivatives at $h$ of the two displayed stream functions are $(\sinh t\cosh t-t)/\sinh t$ and $(\sinh t\cosh t+t)/\cosh t$, both asymptotic to $e^t/2$. After normalization, all fixed-order derivatives on the strip grow at most polynomially in $n$. The pressure modes follow from the horizontal equation, with the vertical equation ensured by biharmonicity.

To differentiate (1), note that with $x=2nh$,
$$
 c_n=\frac hb\left(\operatorname{csch}x\coth x
                     -\frac{\operatorname{csch}x}{x}\right)>0 .            \tag{2}
$$
The sign follows from $x\cosh x>\sinh x$. Thus $n c_n$ decays exponentially for fixed $h,b$, and differentiation is valid in operator norm. It gives
$$
 \frac{W'}2=\frac12\langle Y,\mathcal A' Y\rangle
            =\sum_{n\ge1}n c_n\Im(e^{in\theta}u_n^2).                     \tag{3}
$$

## 2. Removing the phases from the squared amplitudes

Let $\mathcal A_{\ge n}$ denote compression to sites $n,n+1,\ldots$ and put
$$
 R_n=z(\mathcal A_{\ge n}^{-1})_{nn}
     =\begin{pmatrix}p_n&w_n\\ \bar w_n&p_n\end{pmatrix},
 \qquad \delta_n=\det R_n,\qquad P_n=\prod_{j=1}^n\delta_j,\qquad P_0=1 .
$$
These Hermitian matrices have equal diagonals by conjugation and exchange. Compression and elimination give
$$
 Y_n=R_nY_{n-1},\qquad
 R_n=z(I+V_n-zR_{n+1})^{-1}.                                           \tag{4}
$$
Let $\rho=(1-\sqrt{1-4z^2})/(2z)<1$. On the free half-line $R_n=\rho I$ by the decaying scalar solution of the recurrence. Order reversal under positive inversion gives $0<R_n\le\rho I$, hence $0<\delta_n\le\rho^2$ and $|u_n|\le\rho^n$. Set
$$
                  l_n=\Re(u_n\bar u_{n-1})>0 ,
$$
since $2l_n=Y_{n-1}^*R_nY_{n-1}$ and the matrices are invertible.

Put $f_n=c_nP_n$. Taking the off-diagonal of (4) by the two-by-two inverse formula and iterating gives
$$
 w_r=\frac{\delta_r}{z}(c_r e^{-ir\theta}+z w_{r+1})
     =\frac{1}{zP_{r-1}}\sum_{j\ge r} f_j e^{-ij\theta}.                  \tag{5}
$$
The remainder tends to zero by the bound on $\delta_n$. The key algebraic identity follows from $u_n=p_nu_{n-1}+w_n\bar u_{n-1}$,
$$
 u_n^2=\delta_n u_{n-1}^2+2w_n l_n,\qquad
 u_n^2=P_n\left(1+2\sum_{i=1}^n\frac{w_i l_i}{P_i}\right).
$$
Insert this in (3), then use (5). The double sum on $n,j\ge i$ contains
$n f_n f_j\sin((n-j)\theta)$. Pairing the terms with indices $(n,j)$ and $(j,n)$ and writing $k=n-j>0$ yields
$$
 \boxed{\displaystyle
 \frac{W'}2=
   \sum_{k\ge1} k f_k\sin(k\theta)
   +2\sum_{i\ge1}\frac{l_i}{zP_{i-1}P_i}
       \sum_{j\ge i} f_j\sum_{k\ge1} k f_{j+k}\sin(k\theta).}             \tag{6}
$$
The sequences in (6) are evaluated at the given phase. No phase derivative of these sequences is taken. All regroupings are absolutely convergent. Indeed for $n,j\ge i$, $P_n/P_i\le\rho^{2(n-i)}$ and $P_j/P_{i-1}\le\rho^{2(j-i+1)}$, while $l_i\le\rho^{2i-1}$ and $c_n$ is bounded.

We will show that every sine sum in (6) is strictly positive. This is a property of the dependence of $f_n$ on the integer $n$ with the phase held fixed.

## 3. Positive Gaussian mixtures

Call a sequence $(g_n)_{n\ge0}$ a Gaussian mixture if
$$
                    g_n=\int_{[0,1]} r^{n^2}\,d\mu(r)                   \tag{7}
$$
for a finite positive measure, with $0^0=1$. We record some elementary closure properties.

1. Positive sums and products are mixtures. Sums add the representing measures, and products push the product measure forward by $(r,s)\mapsto rs$.
2. Pointwise limits finite at every index including zero are mixtures. Indeed the masses are bounded by convergence at zero, so a subsequence converges weakly on the compact interval. Each test function $r^{n^2}$ is continuous.
3. For $a>0$, $e^{-an}$ is a mixture by the Gaussian integral
$$
           e^{-an}=\frac{a}{2\sqrt\pi}\int_0^\infty
             s^{-3/2}e^{-a^2/(4s)} e^{-sn^2}\,ds .
$$
For instance, substituting $v=a/(2\sqrt s)$ reduces this to the integral of $\exp(-v^2-d^2/v^2)$ with $d=an/2$. Its derivative in $d>0$ is minus twice itself by $v\mapsto d/v$, and the value at zero is $\sqrt\pi/2$.
4. Every translate $(g_{j+n})_{n\ge0}$ for integer $j\ge0$ is a mixture. For $0<r<1$ use $r^{(j+n)^2}=r^{j^2}r^{n^2}(r^{2j})^n$ and the preceding properties. The endpoint cases are immediate. Approximate the measure by finite atomic measures and use closure under limits.

### The three scalar multipliers

Extend $a_n\pm c_n$ and $c_n$ to index zero by continuity of the scalar formulas, only for use in this section. They are all Gaussian mixtures. Indeed, with $t=nh$, the partial fractions are
$$
 \begin{aligned}
 \frac b h (a_n-c_n)
 &=\frac{\coth t}{2t}-\frac{\operatorname{csch}^2 t}{2}
   =2\sum_{m=1}^\infty\frac{(m\pi)^2}{(t^2+(m\pi)^2)^2},\\
 \frac b h (a_n+c_n)
 &=\frac{\tanh t}{2t}+\frac{\operatorname{sech}^2 t}{2}
   =2\sum_{m=1}^\infty\frac{((m-\tfrac12)\pi)^2}
                          {(t^2+((m-\tfrac12)\pi)^2)^2}.
 \end{aligned}                                                         \tag{8}
$$
For completeness the Fourier cosine series of $\cosh(tx)$ on $[0,1]$ evaluated at $x=1$ gives $t\coth t=1+2\sum_{m\ge1}t^2/(t^2+(m\pi)^2)$ by integration, with absolute convergence. The identity $\tanh t=2\coth(2t)-\coth t$ gives the corresponding expansion of $t\tanh t$ with the half-integer frequencies and zero constant term. Differentiation in $t^2$ gives (8). Each summand is a mixture since $(s+\alpha)^{-2}=\int_0^\infty v e^{-(s+\alpha)v}\,dv$ for $\alpha>0$ and $s\ge0$.

For $c_n$ itself one needs a separate argument. Integrating the partial fractions for $\coth x-1/x$ from zero gives
$$
 F(s)=\frac{\sqrt s}{\sinh\sqrt s}
     =\prod_{m=1}^\infty(1+s/(m\pi)^2)^{-1},\qquad
 c_n=-\frac{2h}b F'(4h^2n^2).
$$
The last identity is (2). Each factor is a positive Laplace transform in $s$, as is the negative of its derivative. The negative derivative of every finite product is therefore a positive Laplace transform. Local uniform convergence of the logarithmic derivative and the product, including at zero, gives the result by property 2. In particular $c_0=h/(3b)$ is finite.

## 4. A determinant ratio for all the transfer factors

We now prove that **$(P_n)_{n\ge0}$ is a Gaussian mixture for every fixed real phase**. The diagonal entries of the physical potential decay only as $1/n$, so separate unnormalized infinite determinants would require care. First replace $V_j$ by $V_j^{(\eta)}=e^{-\eta j}V_j$ for some $\eta>0$. Use the corresponding transfers and products $P_n^{(\eta)}$.

For a tail starting at $n+1$, truncate it to $m$ sites. Denote the compressed matrix by $\mathcal A^{(\eta)}_{[n+1,n+m]}$ and the free $m$-site matrix by $B_m$. Write
$$
 \mathcal D_m(n)=\frac{\det \mathcal A^{(\eta)}_{[n+1,n+m]}}{\det B_m}.
$$
We show for each $m$ that $\mathcal D_m(n)$ is a mixture in $n\ge0$. Conjugate the tail at every site by the same diagonal unitary to remove the common phase $n\theta$. The free matrix is unchanged, and the eigenvectors of the potential at relative site $j$ now depend only on $j\theta$. Its eigenvalues are
$$
                    v_{j,\pm}(n)=e^{-\eta(n+j)}(a_{n+j}\pm c_{n+j}),
                     \qquad 1\le j\le m .
$$
Each of these sequences is a mixture by §3. Let $T_m$ be the free inverse $B_m^{-1}$ in this orthonormal site eigenbasis, independent of $n$. Number the eigenvalues by an index $\sigma=(j,\pm)$. Expanding in principal minors gives
$$
 \mathcal D_m(n)=\det(I+T_m\operatorname{diag}(v_\sigma(n)))
       =\sum_{S}\det T_m[S,S]\prod_{\sigma\in S}v_\sigma(n).
$$
Every coefficient is nonnegative because $T_m$ is positive definite. This establishes the mixture claim for the finite ratio.

The limit $\mathcal D(n)=\lim_{m\to\infty}\mathcal D_m(n)$ exists and is finite. The free inverse is bounded by $(1-2z)^{-1}I$. Thus the determinants are bounded above by
$$
 \exp\left((1-2z)^{-1}\sum_{j\ge1}2a_{n+j}e^{-\eta(n+j)}\right)
$$
by $\det(I+K)\le e^{\operatorname{tr}K}$ applied to the positive matrix with the square roots of the potential on both sides of $T_m$. They are at least one and nondecreasing with $m$. In fact the compression of $B_{m+1}^{-1}$ to the old sites dominates $B_m^{-1}$ by Schur complementation. Thus every old principal minor is nondecreasing, with further nonnegative terms from the new site. The local basis can be chosen consistently for all $m$. Hence $\mathcal D(n)$ is a mixture by the limit property.

For the first $n$ transfers computed on a chain ending at $M>n$, successive Schur complements telescope to
$$
 \prod_{j=1}^n\det R_j^{(\eta,M)}
 =z^{2n}\frac{\det \mathcal A^{(\eta)}_{[n+1,M]}}
                 {\det \mathcal A^{(\eta)}_{[1,M]}}
 =z^{2n}\frac{\det B_{M-n}}{\det B_M}
           \frac{\mathcal D_{M-n}(n)}{\mathcal D_M(0)} .                  \tag{9}
$$
The finite transfers converge at each fixed site to the half-line transfers. This follows by the Neumann series after factoring the block diagonal, since the remaining neighbor operator has norm at most $2z<1$, and each fixed power at a fixed site eventually agrees with the half-line value. In the free case the same limit makes the first two factors on the right of (9) equal in the limit to $\rho^{2n}$. Consequently
$$
               P_n^{(\eta)}=\rho^{2n}\mathcal D(n)/\mathcal D(0).
$$
This is a mixture by §3. Finally $V_j\to0$ in norm as $j\to\infty$, so $\sup_{j\ge1}\|V_j^{(\eta)}-V_j\|\to0$ as $\eta\downarrow0$. The inverse bound $(1-2z)^{-1}$ and the resolvent identity give convergence of the transfers, and hence of their finite products. Thus $P_n$ is a mixture, including $P_0=1$, proving the claim.

## 5. Sine sign and conclusion

For $0<r<1$ the series
$$
                   \sum_{k\ge1} k r^{k^2}\sin(k\theta)
$$
is strictly positive on $0<\theta<\pi$. Here is a short product proof. On the punctured complex plane the locally uniformly convergent product
$$
       G(w)=\prod_{m\ge1}(1+r^{2m-1}w)(1+r^{2m-1}/w)
$$
satisfies $G(r^2 w)=G(w)/(rw)$. Thus its Laurent coefficients obey $g_{k+1}=r^{2k+1}g_k$ and $g_k=g_0r^{k^2}$ for all integers. The constant coefficient is positive, for instance by evaluating the series at $w=1$. At $w=e^{i\theta}$ each paired factor is $1+2r^{2m-1}\cos\theta+r^{4m-2}>0$. The logarithmic derivative in $\theta$ is a convergent sum of strictly negative terms. Differentiation of the Laurent series proves the sign.

By §§3–4, $f_n=c_nP_n$ and each translate $f_{j+k}$ are mixtures. Moreover $f_{j+1}>0$ and $f_n\le C\rho^{2n}$, so each representing measure has positive mass in $(0,1)$ and no atom at one. The bound $\sum_{k\ge1} k f_{j+k}<\infty$ allows integration of the sine series term by term. Every inner sine sum of (6), including the first one with $j=0$, is therefore strictly positive. All prefactors are positive, proving $W'(\theta)>0$ and $Q'(\theta)=2bh^2W'(\theta)>0$. Continuity gives the asserted strict ordering including the endpoints.

The argument applies to the finite-gap transverse model of the question. It does not require a small-amplitude expansion, a thin-channel approximation or any numerical sign test.



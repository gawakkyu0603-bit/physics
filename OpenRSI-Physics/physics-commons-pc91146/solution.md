# Two-sided bounds on single-photon counting error under unknown static detuning

**Yohtaro Soga**  
Independent researcher

## Result and reading order

For [PC-91146, proposal #10140](https://github.com/OpenRSI-Foundation/physics-commons/issues/10140) write $Q(\gamma)=\mathcal E(\gamma)/(\gamma\log(1/\gamma))$. We obtain
$$
 0.1182441220 < \liminf_{\gamma\downarrow0} Q(\gamma)
 \le \limsup_{\gamma\downarrow0} Q(\gamma) < 0.299 .
$$
The existence of a common limit and its sharp value remain open. Part I gives the unrestricted lower bound. Part II shows analytically how a change of pulse can beat the optimized hyperbolic secant family. Part III develops a criterion for an explicit sweep. Part IV applies it to two polynomials of degree seven, giving the strongest upper bound. Parts III and IV use interval arithmetic. The parts retain their own section and equation numbers.


# Part I. A stronger unrestricted lower bound for single-photon generation

For [PC-91146](https://github.com/OpenRSI-Foundation/physics-commons/issues/10140), with the exact definitions of the drive, detuning band, no-photon propagator and count error in [Zhang and Cui, §§1–4](https://github.com/DelicateNorman/one-photon-band/blob/c11022e3ec9f119cd34a196a478d3e5c1db57c72/proof.md), the following holds.
$$
 \boxed{\displaystyle
 \liminf_{\gamma\downarrow0}\frac{\mathcal E(\gamma)}{\gamma\log(1/\gamma)}
 \ \ge\ \frac{1+1/\sqrt2}{4\sqrt2}\,\frac2\pi\arctan(1/\sqrt2)
       =0.1182441220\ldots .}
$$
This improves the proposal's lower bound of approximately $0.013304$. The argument allows arbitrary finite durations, arbitrary dark intervals and every measurable complex drive of magnitude at most $1/2$. The exact coefficient remains open.

We use the harmonic measure observation in Zhang and Cui §8. There are two changes to the real-detuning estimate. First, a backward no-emission row can be spliced to a forward column with asymptotically unit cost factor. Second, comparing two Bloch vectors directly gives a quadratic inequality for the attenuation at a complex detuning.

## 1. Splicing two trajectories

Write $K(t,s)$ for the no-emission propagator at zero detuning, $g=(1,0)^t$, $e=(0,1)^t$ and
$$
 u=K(t,0)g,\qquad R=g^\dagger K(T,t),\qquad
 Z=\|u\|^2,\quad H=\|R\|^2,\quad p=|u_e|^2/Z,\quad q=|Re|^2/H.
$$
Both norms are positive by invertibility. The propagator is a contraction and
$$
 -dZ=\gamma Zp\,dt,\qquad dH=\gamma Hq\,dt .
$$
Let $\varepsilon=\sup_{|\delta|\le1} F_\delta$ be the count error, $\varepsilon_0=|Ru|^2$ the missed-photon probability at resonance and $\varepsilon_2$ the probability there of two or more photons. Put $P=1-Z$, $Q=1-H$. The exact count formula gives
$$
 \varepsilon_2=\int_0^T(1-|Rg|^2)\,dP
       =\int_0^T Q\,dP+\int_0^T\gamma Zp Hq\,dt,\qquad
 \varepsilon_0+\varepsilon_2\le\varepsilon .
$$
In particular $P(t)Q(t)\le\varepsilon$ by monotonicity. Splitting at any $s$ and integrating by parts gives
$$
 \int_0^s(1-|Rg|^2)\,dP+\int_s^T(1-|g^\dagger u|^2)\,dH
       =\varepsilon_2+P(s)Q(s).                                     \tag{1}
$$
The first term uses a forward first-emission density, while the second uses the reversed density.

For $\varepsilon\to0$ there is a cut $s$ with $P(s),Q(s)=o(1)$ and $P(s)Q(s)=o(\varepsilon)$ uniformly in the drive. If $P(T)\le\varepsilon^{1/3}$ take $s=T$. Otherwise integrate over the times where $\varepsilon^{2/3}\le P\le\varepsilon^{1/3}$. There
$$
 \int P Q\,d\log P=\int Q\,dP\le\varepsilon .
$$
The logarithmic length is $\tfrac13\log(1/\varepsilon)$, so the product somewhere is at most $3\varepsilon/\log(1/\varepsilon)$. Also $Q(s)\le\varepsilon/P(s)\le\varepsilon^{1/3}$. The case $\varepsilon=0$ is excluded independently by §2 below.

Use $\psi=u/\sqrt Z$ until $s$ and $\psi=R^\dagger/\sqrt H$ afterwards. Let
$$
 W^2=\int_0^T |\psi_g\psi_e|^2\,dt
          =\int_0^s p(1-p)\,dt+\int_s^T q(1-q)\,dt.
$$
We claim
$$
                      \gamma W^2\le(1+o(1))\varepsilon .            \tag{2}
$$
Indeed, splitting the inner product $g^\dagger\psi$ by $R^\dagger R+(I-R^\dagger R)$ on the first interval gives
$\sqrt{1-p}\le\sqrt{\varepsilon_0/Z}+\sqrt{1-|Rg|^2}$ by Cauchy–Schwarz. On the second interval splitting by $uu^\dagger+(I-uu^\dagger)$ gives
$\sqrt{1-q}\le\sqrt{\varepsilon_0/H}+\sqrt{1-|g^\dagger u|^2}$.
The left sides together have squared norm $\gamma W^2$ for the measures $dP/Z$ and $dH/H$ on their respective intervals. The first terms on the right have combined squared norm at most
$$
 \varepsilon_0\left(\frac{P(s)}{Z(s)^2}+\frac{Q(s)}{H(s)^2}\right)
 =o(\varepsilon).
$$
By (1) the second terms have combined squared norm at most
$(\varepsilon_2+P(s)Q(s))/\min(Z(s),H(s))\le(1+o(1))\varepsilon$.
The triangle inequality proves (2).

## 2. Imaginary detuning

Let $A(\delta)=g^\dagger K_\delta(T,0)g$ with the physical initial condition. Fix
$$
 \eta=\sqrt2,\qquad a=1/\sqrt2,\qquad
 y=\eta-\gamma/2,\qquad \omega_y=\frac2\pi\arctan(1/y).
$$
At $\delta=-iy$ the excited amplitude has damping $\eta$. Write $\phi$ for the normalized forward state at that detuning. For a unit spinor $\chi$ use the unit Bloch vector
$$
 B(\chi)=\left(2\operatorname{Re}(\chi_e\overline{\chi_g}),
               2\operatorname{Im}(\chi_e\overline{\chi_g}),
               |\chi_g|^2-|\chi_e|^2\right).
$$
Put $m=B(\phi)$, $k=(0,0,1)$, $z=m\cdot k$. The equation is
$$
 m'=\Omega\times m+\eta(k-zm),\qquad
 \Omega=(-2\operatorname{Im}v,2\operatorname{Re}v,0),\qquad|\Omega|\le1 .
$$
In particular $z\ge a$ for the entire pulse. Indeed $z'\ge-\sqrt{1-z^2}+\eta(1-z^2)$, which is nonnegative at and just below $a$, and $z(0)=1$. This also applies to measurable controls by absolute continuity. The squared norm of the unnormalized column has logarithmic derivative $-\eta(1-z)$. Therefore
$$
 -\log|A(-iy)|^2=\eta\int_0^T (1-z)\,dt+\log\frac2{1+z(T)}.        \tag{3}
$$
In particular $A(-iy)\ne0$. Since $A$ is entire by its integral series and bounded by one in the lower half-plane by contraction, $\varepsilon>0$ and
$$
                 \omega_y\log(1/\varepsilon)\le-\log |A(-iy)|^2.   \tag{4}
$$
For (4) one may apply the disk submean inequality to $\log(|A|^2+\rho)$ after mapping the center to $-iy$, pass to the boundary using bounded convergence at $\rho>0$, then let $\rho$ decrease to zero. The real-band bound is $|A|^2\le\varepsilon$ and the band has harmonic measure $\omega_y$.

## 3. A quadratic comparison with a total derivative

Let $n=B(\psi)$ for the spliced trajectory in §1, $x=n\cdot k$ and $c=n\cdot m$. On the two intervals its equation is
$$
 n'=\Omega\times n+\sigma(k-xn),\qquad
 \sigma=\gamma/2\ \text{before the cut},\qquad
 \sigma=-\gamma/2\ \text{after it}.
$$
Indeed $R^\dagger$ solves the adjoint equation with the same skew-Hermitian drive and the opposite damping. Thus
$$
 c'=\eta(x-zc)+\sigma(z-xc).                                      \tag{5}
$$
In this scalar product the Hamiltonian cancels exactly.

For all unit vectors $m,n$ with $z\ge a$,
$$
           1-x^2+2a c(x-zc)\ge(1+a)(1-z).                        \tag{6}
$$
To check this let $s_z=\sqrt{1-z^2}$ and work in the plane of $m,k$, with first basis vector $m$ and second along $k-zm$. On that plane the quadratic form $x^2-2a c(x-zc)$ has matrix
$$
 \begin{pmatrix}z^2&(z-a)s_z\\(z-a)s_z&s_z^2\end{pmatrix}.
$$
It vanishes on the orthogonal complement. Its trace is one and its determinant is $a(2z-a)(1-z^2)$. For $D=(1+a)(1-z)\in[0,1/2]$, the determinant minus $D(1-D)$ is exactly $2a(1-z)(z-a)^2$. Thus its larger eigenvalue is at most $1-D$. The case $z=1$ follows by continuity. This proves (6).

The damping correction from (5) is integrable with a bound independent of the duration. In fact
$$
 |z-xc|\le 1-x^2+\sqrt{1-x^2}\sqrt{1-z^2}
        \le\tfrac32(1-x^2)+(1-z).
$$
Insert (5) into (6) and integrate separately on the two intervals. The derivative $(a/\eta)(c^2)'$ contributes at most $2a/\eta$ since $0\le c^2\le1$. As $\int_0^T(1-x^2)\,dt=4W^2$, this gives
$$
 (1+a-O(\gamma))\int_0^T(1-z)\,dt
             \le (1+O(\gamma))4W^2+2a/\eta .                       \tag{7}
$$
No term proportional to $\gamma T$ occurs.

Take drives within $\gamma$ of the infimum and put $L=\log(1/\gamma)$. By the sweep upper bound in Zhang and Cui §§10–15, $\varepsilon=O(\gamma L)$, so $\log(1/\varepsilon)\ge L-O(\log L)$. Combining (2)–(4) and (7) and dividing by $L$ proves the claimed lower bound.

The constant in (6) cannot be increased within this particular comparison. At $z=a$ the matrix is half the identity on the plane. This observation concerns an instantaneous inequality. It leaves open how the demand for inversion throughout the band constrains the time spent near equality.


# Part II. A sweep beating the optimized hyperbolic secant coefficient

## 1. Result and pulse

Use the setting of [PC-91146](https://github.com/OpenRSI-Foundation/physics-commons/issues/10140) and the count probabilities of [Zhang and Cui, §§1–4](https://github.com/DelicateNorman/one-photon-band/blob/c11022e3ec9f119cd34a196a478d3e5c1db57c72/proof.md), abbreviated ZC. Their §§10–15 give an upper bound $(\sqrt2+1)/(2\pi)$ and establish its optimality in a two-parameter family. We prove the strict improvement
$$
 \limsup_{\gamma\downarrow0}\frac{\mathcal E(\gamma)}{\gamma\log(1/\gamma)}
                   <\frac{\sqrt2+1}{2\pi}.                         \tag{1}
$$
The construction below gives a family of bounds expressed through definite integrals and an asymptotic expansion of those bounds. It leaves the optimal unrestricted coefficient open.

Write $B=\sqrt2$. Choose a sufficiently small **fixed** $c>0$ and put
$$
 \begin{aligned}
 \beta&=B(1+c)+c^{3/2},\\
 A(z)&=\sqrt{1-z^2}(1+c z^2),\qquad h(z)=1+5c(1-z^2),\\
 D(z)&=A(z)^2+(\delta+\beta z)^2,\qquad
 g(z)=\frac{h(z)\sqrt{D(z)}}{1-z^2}.
 \end{aligned}                                                       \tag{2}
$$
The parameter $z$ runs from $-1$ to $1$. In physical time $dt/dz=\tau h(z)/(1-z^2)$ and the drive is $v(t)=A(z)e^{i\varphi(t)}/2$ with $\dot\varphi=\beta z$. For $0<c<1/2$ the maximum amplitude $A=1$ occurs at zero, since $(1-u)(1+cu)^2$ decreases for $0\le u\le1$. The actual pulse only uses $|\operatorname{arctanh}z|\le L=\log(1/\gamma)$ and starts at time zero. Its duration is finite and $O(\tau L)$. As usual a diagonal phase change yields detuning $\delta+\beta z$ and, after a constant phase change, a real symmetric Hamiltonian with off-diagonal $A(z)/2$ in the coherent problem. Its gap is $\sqrt D$.

We establish exponential accuracy of inversion using the action coordinate
$$
                       F(z)=\int_0^z g(u)\,du.
$$
On $(-1,1)$ take the positive square root. This maps the interval increasingly onto $\mathbb R$. The two endpoint residues determine the available strip near infinity. An additional obstruction is a simple zero of $D$ in the upper half-plane. Our choice of $h$ cancels its first-order variation in the relevant Laurent coefficient.

## 2. Zeros and action

All estimates of this section are uniform in $|\delta|\le1$. The subscript zero denotes $c=0$. Then
$$
 D_0(z)=(z+B\delta)^2+1-\delta^2.
$$
For any fixed sufficiently large radius $R$, for all sufficiently small $c>0$, the disk $|z|<R$ contains exactly two zeros of $D$ by Rouché's theorem on its boundary. Also $h$ has no zero there. The two zeros are nonreal and conjugate. Indeed on the real diameter $D''=2+O_R(c)$ and the minimum is attained at $z=-B\delta+O_R(c)$. Its value is
$$
 1-\delta^2+8c\delta^2(1-\delta^2)+2B c^{3/2}\delta^2+O_R(c^2)>0.
$$
Here the shift away from $-B\delta$ costs $O_R(c^2)$ by Taylor's theorem. The $c^{3/2}$ in $\beta$ keeps the zeros separated even at the band edge. Denote the unique upper zero by $z_0$.

Continue $F$ in the open upper half disk from just above the physical interval, avoiding $z_0$. There are at most two values at each point. A circuit around $z_0$ changes the primitive to $2F_*-F$, where $F_*$ is its limiting value at $z_0$. Indeed the integrand has a simple square-root zero there. Two circuits restore the primitive, and the punctured upper half disk has fundamental group generated by that circuit.

Put $\mu=\operatorname{Im}F_*$ and
$$
 A_+=\frac\pi2(\beta+\delta),\qquad A_-=\frac\pi2(\beta-\delta).
$$
On the real boundary to the right of $1$ and to the left of $-1$ the continuations directly above the axis have imaginary parts $A_+$ and $A_-$ respectively, by the residues at the endpoints. On each of these external intervals $\sqrt D$ is positive for this direct continuation.

On the large circle use the branch of $\sqrt D$ positive at $R$ and let
$$
 \sigma=\left[z^{-1}\right]\frac{h(z)\sqrt{D(z)}}{z^2-1},            \tag{3}
$$
the coefficient on the annulus about that circle. This is well defined because it surrounds exactly two zeros. All Laurent coefficients are real by conjugation. The integral of $g$ along the upper semicircle from $R$ to $-R$ has imaginary part $-\pi\sigma$ since all other powers integrate to real numbers. Arrival at $-R$ is on the second sheet, as the circuit closed just above the real axis encloses one zero. Consequently
$$
             A_+-\pi\sigma=2\mu-A_-,
             \qquad 2\mu=\pi(\beta-\sigma).                        \tag{4}
$$

The first variation of $\sigma$ vanishes for the entire band. To see this take $\sqrt{D_0}$ asymptotic to $z$ at infinity. At $c=0$ the coefficient is one. The derivative in (3) is the $z^{-1}$ coefficient of
$$
 -5\sqrt{D_0}-\frac{z^2}{\sqrt{D_0}}
      +\frac{B z(\delta+B z)}{(z^2-1)\sqrt{D_0}}.
$$
The three contributions are $-5(1-\delta^2)/2$, $-(5\delta^2-1)/2$, and $2$. Their sum is zero. The expansion on the fixed circle has uniform remainder $O_R(c^{3/2})$. Thus
$$
 \sigma=1+O(c^{3/2}),\quad
 m_c:=\min_{|\delta|\le1}\min(\mu,A_+,A_-)
   =\tfrac\pi2(B-1+B c)+O(c^{3/2}).                               \tag{5}
$$
The minimum exists by continuity on the compact band. One may compute (3) using any circle surrounding the central pair and both poles but no other zeros, for example a fixed circle of radius $4$ for sufficiently small $c$.


## 3. Lifting the strip

We prove that the inverse $z=z(w)$ of the real action, $w=F(z)$, extends holomorphically to $|\operatorname{Im}w|<m_c$, for all sufficiently small fixed $c>0$. For uniformity the radius $R$ in §2 will be chosen large first, then $c$ small.

Near the endpoints $F$ has the forms
$$
 -\tfrac12(\beta+\delta)\log(1-z)+H_+(z),\qquad
 \tfrac12(\beta-\delta)\log(1+z)+H_-(z),
$$
respectively. Here $H_\pm$ are holomorphic and uniformly bounded on fixed small endpoint disks, real on their real diameters. Indeed the physical gap there is bounded away from zero uniformly even at $c=0$, and the integral from zero to the endpoint neighborhood along the physical interval stays bounded. Exponentiating and using a local inverse at the simple zero of the exponential gives analytic inversion whenever $|\operatorname{Re}w|>X_0$ on the corresponding side, with fixed $X_0$ independent of small $c,\delta$. The analytic inverse is a convergent function of $e^{-2w/(\beta+\delta)}$ at the right and $e^{2w/(\beta-\delta)}$ at the left. Such neighborhoods can be chosen uniformly by the inverse function theorem with compact parameters. In particular $|1\mp z(w)|$ decays exponentially there as $\pm\operatorname{Re}w\to\infty$.

For $|\operatorname{Re}w|\le X_0+1$ we first choose $R$ so that **both** continued values of $F$ on the upper semicircle have absolute real part larger than $X_0+2$. Here is a justification of uniformity. At $c=0$ the direct continuations to $R$ and $-R$ have real parts $-\log R+O(1)$ and $\log R+O(1)$ respectively, by integrating $g_0$ on the exterior real intervals, with the endpoint logarithms handled as above. The constants are uniform since the real square root there is nonnegative and bounded on fixed bounded intervals, including where it may vanish at a double root. For fixed $R$ these real parts persist to within $o(1)$ uniformly for small positive $c$ by continuity of the nonnegative real square root. For the branch reached directly at $R$, $g_0(z)=-1/z+O(R^{-2})$ on the circle, so its real primitive varies by $O(1/R)$ along the semicircle. For the branch reached directly at $-R$ the sign reverses, with the same bound. At fixed $R$ these estimates persist to within $o(1)$ by uniform convergence on the circle. This proves the assertion, with no appeal to an expansion at infinity for $c>0$.

From each real action $x$ with $|x|\le X_0+1$, lift the vertical path $w=x+it$ by
$$
                         \frac{dz}{dt}=\frac{i}{g(z)} .
$$
Initially the lift points into the upper half-plane. As long as $0<t<m_c$ it cannot hit $z_0$ by (4), nor the outer semicircle by the choice of $R$. It cannot hit $\pm1$ since the real part of the primitive diverges there on either sheet.

It also cannot leave through the real diameter. On $(-1,1)$ the two imaginary parts are $0$ and $2\mu$. On the exterior intervals the direct sheet has imaginary part $A_+$ or $A_-$. These three positive values all exceed $t$. The other sheet on each exterior interval has $g>0$, because the direct continuation there has $g<0$ and $h>0$ on the diameter. Thus the vertical lift points strictly upwards at such a contact, which precludes first arrival from above.

This proves continuation along the vertical segment. More explicitly, any finite endpoint of a maximal path has a subsequence converging in the closed half disk with a choice of sheet. At an ordinary point the local analytic inverse continues the lift by uniqueness, and the other possibilities were just excluded. Dependence on the initial real point and uniqueness of the local inverses give a holomorphic inverse throughout the upper strip. One can cover each lifted segment by finitely many inverse charts, which also continue every sufficiently close segment. These charts agree with the endpoint inverses on the overlaps. Reflection gives the lower strip. The same argument gives continuous dependence on $\delta$ locally for fixed $c$, since the derivative along a compact lifted segment stays nonzero and the coefficients are continuous in $\delta$.

## 4. Exponential coherent error

After the diagonal phase rotation the Hamiltonian has a real instantaneous eigenbasis. Write $\Delta=\delta+\beta z$. Up to sign the angular coupling between its two eigenvectors in action time is
$$
 k(w)=\frac{\Delta A'-A\Delta'}{2D\,g}\bigg|_{z=z(w)},             \tag{6}
$$
where the primes on the right are in $z$. This follows by differentiating half the polar angle of $(\Delta,A)$. The basis vector starting in the ground level at the left endpoint tends to the excited level at the right, since $\Delta$ changes sign and $A>0$ in the interior. The action variable makes the eigenphase difference $\tau w$ up to an additive constant.

The function in (6) is holomorphic on the strip. All square roots continue from the real line since $1-z(w)^2$ and $D(z(w))$ have no zeros there. The lift also avoids zeros of $h$. On any smaller closed strip $|\operatorname{Im}w|\le m<m_c$ we have
$$
                     |k(w)|\le C_m e^{-b_m|\operatorname{Re}w|}   \tag{7}
$$
for $b_m>0$ uniformly in $|\delta|\le1$. Indeed $1/g$ vanishes linearly at the endpoints, whereas $A'$ has at most inverse square-root growth. The endpoint inverses and compactness away from them prove (7).

Here are details of how this analytic property controls the coherent scattering error. Remove the two dynamical phases. The basis coefficients then solve a system with zero diagonal and off-diagonal entries $\pm k(w)e^{\pm i\tau w}$ on the real line. Because $k$ is integrable, the transfer from $-\infty$ to $+\infty$ exists and has an absolutely convergent iterated integral expansion. In either off-diagonal entry the terms have odd length $n$ with integrands, up to a constant of modulus one,
$$
 \prod_{j=1}^n k(w_j)\,
 \exp\big(\pm i\tau(w_1-w_2+\cdots+w_n)\big),
                  \qquad w_1<\cdots<w_n.
$$
Shift all $w_j$ by the same imaginary increment $\pm im$, with the sign chosen to give $e^{-\tau m}$. This is justified by fixing the positive gaps $w_{j+1}-w_j$, shifting the first variable by Cauchy's theorem using (7), and then integrating the gaps. Absolute convergence on the two lines follows from (7). The alternating coefficients sum to one, so the $n$th term is bounded by
$$
             e^{-\tau m}\frac{1}{n!}
                  \left(\int_{\mathbb R}|k(x\pm im)|\,dx\right)^n.
$$
Summing yields coherent unwanted amplitude $O_m(e^{-\tau m})$. This argument uses only the analytic strip and the exact coherent equation.

Taking the physical input at $z=-\tanh L$ and testing its residual ground component at $z=\tanh L$ changes the amplitude bound by $O(e^{-L})$. Indeed each endpoint eigenvector differs from the corresponding pure level by $O(e^{-L})$, and each discarded integral of $|k|\,dw$ is $O(e^{-L})$ by (6) integrated in $z$. This comparison takes place after removal of the dynamical phases, which preserve the magnitudes of the eigenstate entries.


## 5. Counting and comparison of constants

Fix $0<m<m_c$ and set $\tau=L/(2m)$. Section 4 bounds the coherent unwanted amplitude by $O(\sqrt\gamma)$ uniformly in the band. Write $p(t)$ for the excited population in the coherent evolution from the finite initial time. By Duhamel's formula and contraction, the no-emission propagator differs from the coherent unitary on every subinterval by operator norm at most $\gamma T/2=O(\gamma L^2)$. In particular the actual missed-photon term is $O(\gamma)=o(\gamma L)$.

The final ground row of the coherent propagator differs by $O(\sqrt\gamma)$ from a phase times the initial excited row. Propagating that row back to time $t$ and using equality of the moduli of the off-diagonal entries of a two by two unitary gives
$$
 |a(T,t)|^2=p(t)+O(\sqrt\gamma+\gamma T),\qquad
 |b(t,0)|^2=p(t)+O(\gamma T).
$$
As $\gamma T(\sqrt\gamma+\gamma T)=o(\gamma L)$, the exact count functional in ZC (2) yields
$$
             F_\delta=\gamma\int_0^T p(t)(1-p(t))\,dt+o(\gamma L).
$$

For the integrated cost one may use the instantaneous eigenvector as in ZC §§13–14. For clarity, the unwanted instantaneous amplitude on the entire truncated interval is $O(1/\tau+e^{-L})$. Its initial value is $O(e^{-L})$, and the integral of its derivative has the form $\int k(w)e^{\pm i\tau w}u(w)\,dw$ with $|u|\le1$ and $|u'|\le |k|$. One integration by parts proves the bound by (7) and the analogous integrability of $k'$ from the Cauchy estimate on a smaller strip. Hence the absolute coherence $\sqrt{p(1-p)}$ differs from $A/(2\sqrt D)$ by $O(1/\tau+e^{-L})$ uniformly. In the variable $s=\operatorname{arctanh}z$, $dt=\tau h\,ds$ and $A/(2\sqrt D)=O(\operatorname{sech}s)$ uniformly. On squaring and integrating in $s$, the error is $O(1/\tau+L/\tau^2)=o(1)$, and the discarded tails also give $o(1)$. Thus
$$
 \begin{aligned}
 F_\delta&=\gamma\tau I_c(\delta)+o(\gamma L),\\
 I_c(\delta)&=\frac14\int_{-1}^1
              \frac{h(z)(1+c z^2)^2}{D(z)}\,dz .
 \end{aligned}                                                       \tag{8}
$$

The integral is even in $\delta$, and the maximum remains at $|\delta|=1$ for small $c$. Indeed at $c=0$ ZC §14 gives
$$
       I_0(\delta)=\tfrac12\int_0^1
                    \frac{dt}{1+(1-\delta^2)t^2},
$$
strictly increasing for $0<\delta\le1$ with strictly positive derivative at one. The integrals and their first derivatives in $\delta$ converge uniformly to these at $c=0$, by the strictly positive gap on the physical interval. This proves the claim using a fixed small neighborhood of each endpoint and compactness elsewhere.

At $\delta=1$ the unperturbed denominator is $(z+B)^2$. Differentiation under the integral at zero, putting $w=z+B$, gives
$$
 \begin{aligned}
 I_c(1)&=\tfrac12+c\,I_*+O(c^{3/2}),\\
 I_*&=\int_{B-1}^{B+1}
  \left(-\tfrac14-\frac B{2w}+\frac{17}{4w^2}
                         -\frac{3B}{2w^3}\right)dw
       =2-B\log(1+B).
 \end{aligned}                                                       \tag{9}
$$
For example the derivative of $D$ at zero is $2z^2(1-z^2)+2Bz(1+Bz)$, and that of the numerator in (8) is $5-3z^2$.

Taking the limsup with $c,m$ fixed, then letting $m\uparrow m_c$, gives the family of bounds
$$
 \limsup_{\gamma\downarrow0}\frac{\mathcal E(\gamma)}{\gamma L}
   \le \frac{I_c(1)}{2m_c}
   =\frac{\tfrac12+(2-B\log(1+B))c+O(c^{3/2})}
                {\pi(B-1+B c)+O(c^{3/2})}.                        \tag{10}
$$
Here $I_*<B/[2(B-1)]$, for instance by $\log(1+B)>B/(1+B)$. Thus the right derivative of the bound at zero is strictly negative. At zero its value is $(\sqrt2+1)/(2\pi)$, which proves (1). No uniformity in a simultaneous limit of $c$ and $\gamma$ is needed.


# Part III. An explicit sweep with coefficient below 0.323844

This supplement to [the analytic upper bound](upper.md) gives a specific choice of parameters for [PC-91146](https://github.com/OpenRSI-Foundation/physics-commons/issues/10140). We use a finite interval calculation on the coefficients of the sweep. The adiabatic limit and the reduction to the original photon counts remain analytic.

## 1. Parameters and criteria

Use the drive and the definitions $A,h,D,g,F$ from §1 of the analytic upper bound, allowing independent parameters in the amplitude, time change and phase. Take
$$
 a=\frac4{25},\qquad b=\frac{32}{25},\qquad \beta=\frac{173}{100},
 \qquad A(z)=\sqrt{1-z^2}(1+a z^2),\qquad h(z)=1+b(1-z^2).
$$
Thus $dt/dz=\tau h(z)/(1-z^2)$, $v=A(z)e^{i\varphi}/2$, $\dot\varphi=\beta z$ for $|\operatorname{arctanh}z|\le L=\log(1/\gamma)$, with the pulse beginning at time zero. Again $A\le1$ on the physical interval because $a<1/2$. Write
$$
 \begin{aligned}
 D(z)&=(1-z^2)(1+a z^2)^2+(\delta+\beta z)^2,\qquad
 g=\frac{h\sqrt D}{1-z^2},\qquad F(z)=\int_0^z g(w)\,dw,\\
 W(z)&=\frac{D(z)}{z^2}=(\beta+\delta/z)^2-(1-z^{-2})(1+a z^2)^2,\\
 H(z)&=\frac{h(z)\sqrt{W(z)}}{1-z^{-2}},\qquad R=33/25.
 \end{aligned}
$$
Use the positive square root for $D$ on the real diameter, and the principal square root of $W$ on the annulus below. On the upper arc starting at $R$ these continue so that $H=-zg$.

The interval calculation in §3 proves the following inequalities uniformly in $|\delta|\le1$.

* $h$ has no zero in the closed disk of radius $R$, $D>0$ on its real diameter and $\operatorname{Re}W>1/8$ throughout $1.30\le|z|\le1.34$.
* The average $\sigma$ of $H$ on the circle of radius $R$ satisfies $1.017<\sigma<1.0225$. It is real by conjugation.
* With $P_\delta(t)=\operatorname{Re}H(Re^{i\pi t})$, the function
$$
      M_\delta(t)=\frac{\sigma+\delta}{2}
                       -\int_0^t P_\delta(u)\,du,\qquad 0\le t\le1,       \tag{1}
$$
has exactly one zero, and that zero is transverse.
* The integrated cost is bounded by
$$
       I(\delta)=\int_{-1}^1 \frac{h(x)(1+a x^2)^2}{4D(x)}\,dx
                 <0.7198 .                                            \tag{2}
$$

Since $W$ stays in the right half-plane on the circle, the winding number of $D=z^2 W$ there is two. The two interior zeros are therefore a simple conjugate pair by real positivity. The discussion of the action in §2 of the analytic upper bound through (4) applies exactly. In particular $F$ has two sheets in the open upper half disk. At the single branch point $z_0$ there its imaginary part is
$$
 \mu=\tfrac\pi2(\beta-\sigma),\qquad
 0< m_*:=\tfrac\pi2(\beta-1.0225)<\mu<A_\pm:=\tfrac\pi2(\beta\pm\delta).
$$
Here the circle mean of $H$ is precisely the Laurent coefficient used in that argument. On the upper arc traversed from $R$, $\operatorname{Im}F-\mu=\pi M_\delta(t)$ because $dF/dt=-i\pi H$. On the opposite sheet $\operatorname{Im}F$ changes to $2\mu-\operatorname{Im}F$.

## 2. Lifting by a level curve

We show that the real inverse of $F$ extends holomorphically to $|\operatorname{Im}w|<m_*$. This supplies the replacement for the small-perturbation argument in §3 of the analytic upper bound.

Over the open upper half disk take the two-sheeted surface branched at $z_0$. It is topologically a disk, as one sees by conformally mapping the base to a disk with $z_0$ at its center and taking a square root there. The two sheets extend regularly over the boundary, with $F$ logarithmic at the two lifts of each of $1,-1$. The primitive is single valued on the surface since the differential is holomorphic there. Consider the level set $\operatorname{Im}F=\mu$.

1. In the interior only the branch point is critical. In a local coordinate $u$ with $z-z_0=u^2$, the differential has a zero of order two. Thus six smooth half-arcs of this level issue from that point, by taking an analytic cube root of $F-F(z_0)$ locally.
2. There are exactly six boundary ends. There is one transverse crossing on each lift of the outer semicircle by (1). On the real diameter the possible constant imaginary parts are $0,2\mu$ on the physical interval and $A_\pm,2\mu-A_\pm$ on the exterior intervals. None equals $\mu$. At each of the four logarithmic boundary points there is one end, since the adjacent constants strictly straddle $\mu$. In detail on a small semicircle centered at such a point, the imaginary part is a real nonzero residue times the polar angle plus a constant and an error $O(r)$ with angular derivative $O(r)$ at radius $r$. Thus there is exactly one transverse intersection there.
3. All six critical half-arcs must end at these six boundary ends. Indeed, cut out small coordinate neighborhoods of the critical point and the logarithmic boundary points. The regular level set on the remaining compact surface is a compact one-dimensional manifold with boundary. A connection from one critical arm back to another would form a simple closed level curve on the original disk. This is impossible by the maximum principle on its interior and nonconstancy of $F$. Hence the six arms use all six ends.

In particular an arm joins the branch point to an outer-arc crossing. Its image under the sheet interchange is the distinct arm going to the other lift of that crossing. Their interiors cannot intersect by regularity and distinct ends. Therefore projection gives a simple slit from $z_0$ to the outer arc. On the upper half disk cut along this slit take the branch directly continued from $(-1,1)$. Both sides of the slit have imaginary part $\mu$. On the outer arc this branch has imaginary part at least $\mu$ by the unique crossing, since it starts from $A_+$ on the right and $A_-$ on the left. The exterior real intervals have the same constants $A_\pm$.

Starting from a real action value, lift a vertical segment by $dz/dt=i/g(z)$. The boundary comparisons exclude escape anywhere for $0<t<m_*$, including the physical interval where $\operatorname{Im}F=0$. At either pole the real part diverges. The remaining interior is regular. The local inverse argument of §3 of the analytic upper bound therefore gives the full strip by reflection. Endpoint decay and uniformity in the compact detuning interval follow exactly as there. For local parameter continuity, one only needs to continue the inverse along a fixed compact lifted segment where the derivative is nonzero. No continuity in a choice of slits is required.

Sections 4–5 of the analytic upper bound now apply up to the integrated cost formula (8), since they require only this inverse strip, the positive physical gap, the endpoint decay and the stated time change. Specifically for any fixed $0<m<m_*$ take $\tau=L/(2m)$. The coherent unwanted amplitude is $O(e^{-\tau m}+e^{-L})$ uniformly, and the exact count error is $\gamma\tau I(\delta)+o(\gamma L)$. Taking the limsup first and then $m\uparrow m_*$ proves
$$
 \boxed{\displaystyle
  \limsup_{\gamma\downarrow0}\frac{\mathcal E(\gamma)}{\gamma L}
       \le\frac{0.7198}{\pi(1.73-1.0225)}<0.323844.}                 \tag{3}
$$
The decimal input constants in this expression are exact rationals.

## 3. Interval certificate

Run `python -B certify.py` with assertions enabled and python-flint 0.9.0 installed. The [program](certify.py) uses Arb and Acb enclosures at 100 bits. Here are the details needed to audit the finite inequalities.

**Geometry.** The two roots of $h$ lie outside the closed disk since $b(R^2-1)<1$. The physical diameter $[-1,1]$ has strictly positive $D$ directly. On $1\le x\le R$ and its reflection, a lower bound is
$(\beta x-1)^2-(x^2-1)(1+a x^2)^2$, checked positive on 64 intervals. On the specified annulus, $256$ angular intervals in the upper half and $64$ intervals of $\delta\in[0,1]$ suffice for the real-part test. Conjugation and $W_{-\delta}(-z)=W_\delta(z)$ cover the rest.

**Mean.** Put $\rho=203/200$ and $N=1024$. On the two circles $R/\rho,R\rho$ we have $|H|\le100$, directly from $|h|<5$, $|1-z^{-2}|>0.4$ and $|W|<10$. Thus the absolute Laurent coefficients of $H(Rz)$ are bounded by $100\rho^{-|k|}$ by Cauchy's formula. The $N$-point circular mean keeps just the multiples of $N$, so the absolute quadrature error is at most $200/(\rho^N-1)$. The program takes the real part and uses reflection to halve the number of evaluations. Also
$$
 \partial_\delta^2 H=-\frac{h(1+a z^2)^2}{z^2 W^{3/2}},
 \qquad |\partial_\delta^2 H|<120\quad (|z|=R)
$$
using $|h|\le1+b(1+R^2)$, $|1+a z^2|\le1+aR^2$ and $|W|>1/8$. For a uniform grid of $M=384$ intervals on $[0,1]$, the error of linear interpolation of the exact mean is at most $120/(8M^2)$. The program expands the grid values by the sum of the two errors. The mean is even in $\delta$.

**Crossing.** On each of $128$ intervals in $[-1,1]$ for $\delta$, enclose $P_\delta$ on each subinterval of $[0,1/2]$ of length $1/1600$. Take the longest terminal block on which the lower bounds are all positive, verified to be nonempty. Up to the start of this block, the partial integrals at every node are bounded above by sums of the interval suprema times the mesh size. The program checks that each of these upper sums is below $(1.017+\delta)/2$. The same linear majorant between consecutive nodes works also at every interior point. This proves $M_\delta>0$ throughout the initial portion, followed by strict decrease to the midpoint. Now $P_\delta(1-t)=P_{-\delta}(t)$ and $\int_0^1 P_\delta=\sigma$, hence $M_\delta(1-t)=-M_{-\delta}(t)$. This proves the claimed single transverse crossing.

**Cost.** For the integrand $f(x,\delta)$ of (2), direct interval differentiation on a $64$ by $32$ partition of $[-1,1]\times[0,1]$ proves $|f_{xx}|<500$ and $|f_{\delta\delta}|<40$. With $n=2048$ equal cells in $x$ the composite midpoint error is at most $500/(3n^2)$ on the length-two interval. The same grid in $\delta$ as for the mean costs at most $80/(8M^2)$ by interpolation since $|I''|\le80$. Adding both errors at the nodes gives (2). Evenness covers negative detunings.


# Part IV. A polynomial sweep with upper coefficient below 0.299

This note applies the slit construction of [the explicit sweep](certified.md) to another pulse for [PC-91146](https://github.com/OpenRSI-Foundation/physics-commons/issues/10140). It strengthens the previous upper bound. The asymptotic argument uses [the analytic sweep proof](upper.md) and remains uniform over the full detuning interval. The [companion interval checker](polynomial.py) verifies sufficient conditions at one set of rational parameters.

## 1. Pulse and bound

Let $P$ and $J$ be the polynomials whose coefficients, **in increasing order** and multiplied by $100000$, are as follows.
$$
 \begin{aligned}
 P:\ &100000,\ 13337,\ -58638,\ -9031,\ -14399,\ -17463,\ 853,\ -6855,\\
 J:\ &100000,\ 291515,\ 3104,\ 99299,\ 24893,\ -85978,\ 33922,\ 750 .
 \end{aligned}
$$
Put
$$
 A(z)=\sqrt{1-z^2}\,P(z^2),\qquad
 h(z)=J(1-z^2),\qquad \beta=2.28917,\qquad R=1.07 .
$$
All decimals specifying constants in this note are exact rationals. Let $L=\log(1/\gamma)$, and for fixed $0<m<\pi(\beta-1.216)/2$ put $\tau=L/(2m)$. Sweep $z$ from $-\tanh L$ to $\tanh L$ starting at time zero, using
$$
 \frac{dt}{dz}=\frac{\tau h(z)}{1-z^2},\qquad
 v(t)=\tfrac12 A(z)e^{i\varphi(t)},\qquad \dot\varphi(t)=\beta z .
$$
The drive vanishes outside this time interval. Its initial phase can be zero. The checker verifies $0<P(u)\le1+u/5$ on $[0,1]$, which gives $0\le A\le1$ there in the physical variable $z$ since $(1-u)(1+u/5)^2\le1$. The clock $h$ is positive there and the duration is $O(\tau L)$.

Use
$$
 \begin{aligned}
 D(z)&=(1-z^2)P(z^2)^2+(\delta+\beta z)^2,\qquad g(z)=\frac{h(z)\sqrt{D(z)}}{1-z^2},\\
 W(z)&=D(z)/z^2=(\beta+\delta/z)^2-(1-z^{-2})P(z^2)^2,\qquad
 H(z)=\frac{h(z)\sqrt{W(z)}}{1-z^{-2}}.
 \end{aligned}
$$
The square root of $D$ is positive on the physical interval. The square root of $W$ is principal on the annulus below. Define $P_\delta(t)=\operatorname{Re}H(Re^{i\pi t})$ for $0\le t\le1$ and $\sigma=\int_0^1 P_\delta(t)\,dt$. This is the circular mean by conjugation. We verify, for all $|\delta|\le1$,

* $h$ has no zeros on $|z|\le R$, $D>0$ on the real diameter and $\operatorname{Re}W>0$ on the closed annulus $1.067\le |z|\le1.073$.
* $1<\sigma<1.216$ and $(\sigma+\delta)/2-\int_0^t P_\delta(u)\,du$ has exactly one zero on $[0,1]$, with strictly negative derivative there.
* The integrated cost satisfies
$$
          I(\delta)=\int_{-1}^1\frac{h(x)P(x^2)^2}{4D(x)}\,dx<1.008 .
$$

These are the hypotheses used in §§1–2 of [the explicit sweep](certified.md). In detail, $D$ winds twice on the circle, so there is exactly one simple zero in the upper half disk. The endpoint logarithms of the primitive of $g$ have the same coefficients as before since $J(0)=1$. Its critical height $\pi(\beta-\sigma)/2$ is strictly below both exterior boundary heights and strictly above $m$. The six-arm argument gives a slit to the outer arc, and the inverse of the primitive exists on a strip wider than $m$. The coupling in (6) of [the analytic sweep proof](upper.md) has the same exponential endpoint decay because $P,h$ are polynomials, $h(\pm1)=1$ and $\beta>1$. The argument of §§4–5 there, through its formula (8), gives the count error $\gamma\tau I(\delta)+o(\gamma L)$ uniformly. Letting $m$ increase to $\pi(\beta-1.216)/2$ after taking the limsup proves
$$
 \boxed{\displaystyle
  \limsup_{\gamma\downarrow0}\frac{\mathcal E(\gamma)}{\gamma\log(1/\gamma)}
       \le \frac{1.008}{\pi(2.28917-1.216)}
       =0.29897999876\ldots<0.299.}
$$

## 2. Finite checks

Run `python -B polynomial.py` with assertions enabled and python-flint 0.9.0. The program uses 100-bit ball arithmetic. Here are the details of the checks.

**Clock and amplitude.** The lists A and B in the code contain the scaled coefficients of $P$ and $J$. Form the polynomial $C(X)=100000J(1-R^2 X)$ of degree $k$ with coefficients $c_j$. At each reduction the program checks $|c_0|>|c_k|$ and replaces $C(X)$ by
$$
                  c_0 C(X)-c_k X^k C(1/X).
$$
This removes the leading coefficient. The final constant is nonzero by the last strict inequality. Working backwards, a boundary zero of $C$ would give one of the reduced polynomial because the coefficients are real. In the absence of boundary zeros the original and reduced polynomials have the same number of interior zeros by Rouché's theorem, using $|C(X)|=|C(1/X)|$ on $|X|=1$. Hence $h$ has no zeros in the closed disk. The physical inequalities for $P,J$ use 128 equal intervals in $u\in[0,1]$, bounding $(P(u)-1)/u$ by its polynomial extension. For the real diameter outside $[-1,1]$ we check
$$
                  (\beta x-1)^2-(x^2-1)P(x^2)^2>0
                    \qquad (1\le x\le R)
$$
on 128 more intervals.

**Annulus.** Cover the upper annulus by 1024 equal angular sectors, starting each with the full radial range. On each box test $\operatorname{Re}W>0$, $|W|>0.025$ and $|H|<2000$ on all 64 equal subintervals of $\delta\in[0,1]$. Failed boxes are subdivided in both coordinates, retesting the four children. Conjugation and the simultaneous change $(z,\delta)\mapsto(-z,-\delta)$ cover the remaining angles and detunings.

We use the same boxes to bound the second detuning derivative of the mean. The identity
$$
                  \partial_\delta^2 H
                  =-\frac{h(z)P(z^2)^2}{z^2 W(z)^{3/2}}
$$
follows by differentiating the principal square root. A leaf returns the maximum upper bound on the absolute value over its detuning subintervals times its angular width in units of $\pi$. At a split, sum the two angular contributions for each radial half and take the larger of the two sums. This bounds the angular integral uniformly for each **fixed radius** in the parent box. Summing the initial sectors gives an upper bound $C_2<80$ for $|\partial_\delta^2\sigma|$.

**Mean.** On the circles of radii $R\rho$ and $R/\rho$ for $\rho=501/500$ the preceding modulus bound applies. As in §3 of [the explicit sweep](certified.md), a circular mean with $N=8192$ points therefore has error at most $4000/(\rho^N-1)$. Use the $M+1$ nodes $i/M$ in detuning, $M=256$. The linear interpolation error between exact node values is at most $C_2/(8M^2)$. The sum of these errors is less than $0.000464$. The program validates the two strict bounds for $\sigma$ at each node with the full error allowance, and stores the resulting lower bound at that node. The lesser of adjacent stored lower bounds then applies on their entire intervening cell. Use evenness for negative detuning.

**Crossing.** The program uses cells $[j/M,(j+1)/M]$ for $-M\le j<M$. The preceding lower bound on $\sigma$ in each such cell is substituted in the crossing test of [the explicit sweep](certified.md), §3. On $[0,1/2]$ of the arc parameter we take cells of length $1/16384$ for $j<-232$ and $1/4096$ otherwise. There is a terminal interval of strict positivity of $P_\delta$ ending at $1/2$. Before it, the piecewise linear majorant formed by accumulating interval upper bounds on $P_\delta$ stays strictly below $(\sigma+\delta)/2$ at every node, hence also between them. The second half follows by reflection and reversing the detuning. These tests prove uniqueness and transversality.

**Cost.** On a $128$ by $64$ partition in $x\in[-1,1]$, $\delta\in[0,1]$, the cost integrand $f$ has $|f_{xx}|<1000$ and $|f_{\delta\delta}|<100$. The routine for evaluating a polynomial and its first two derivatives uses the differentiated Horner recurrence. The remaining formulas follow by the chain rule for $P(x^2)^2$ and $J(1-x^2)$ and two quotient derivatives. The composite midpoint rule with $n=2048$ cells on the length-two interval and linear interpolation in detuning together cost at most $1000/(3n^2)+200/(8M^2)<0.000461$. The bound on $I$ includes this error. Evenness covers the other half of the band.

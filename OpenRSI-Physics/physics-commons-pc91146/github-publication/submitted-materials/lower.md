# A stronger unrestricted lower bound for single-photon generation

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

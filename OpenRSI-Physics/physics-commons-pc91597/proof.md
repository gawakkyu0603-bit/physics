# The full phase profile of the hidden zonal shear

## 1. Result and attribution

[Gitchw's solution of PC-91597, issue 15974](https://github.com/OpenRSI-Foundation/physics-commons/issues/15974) proved nonconvergence, determined the upper limit $K$, and proved strict separation from $K$ at a second phase. We use that [pinned proof](https://github.com/gitchw/physics-commons-contributions/blob/451c3867b2ec761375307c9c4d6ebcc3fd0ca12d/pc91597/proof.md), denoted by G, including its compactness and finite-polynomial inverse results. The original model and spectral inversion are due to [Zhang and Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/15798). Here we determine the limit at **every** phase, the exact lower limit and both extremizing phases. All statements allow the original errors in both channels.

Use G's notation
$$
 R(\delta)=\delta^{-p}(\log(1/\delta))^\beta M(\delta),\quad
 L=-\log\sigma,\quad \rho=\sigma^\omega,\quad z_0=-\rho,\quad
 k=1+\omega,\quad \Lambda=kL,\quad p=\omega/k,\quad
 e_N=N^{-7}(\rho\sigma)^N .
$$
Use the same $d_0>0$ (zero winding) and $K>0$ as G §§5–7. Write $g(z)$ for the positive Green function of $\sigma<|z|<1$ with pole $z_0$, zero boundary values and singular part $-\log|z-z_0|$. There is a unique critical point $r_c$ of $g$ on the positive real interval $(\sigma,1)$.

**Theorem.** There is a continuous positive function $V$ of period $\Lambda$ such that
$$
             \frac{R(d_0 e^x e_N)}K\ \longrightarrow\ V(x)            \tag{1}
$$
uniformly on compact real $x$-intervals. It is strictly monotone between its two extrema per period. Its maximum is $V(0)=1$. Its minimum occurs at
$$
        x_c=k\log r_c-g(r_c)\pmod{\Lambda},\qquad
        V(x_c)=\exp[-g(r_c)/k].
$$
In particular
$$
 \boxed{\displaystyle
      \liminf_{\delta\downarrow0} R(\delta)
                       =K\exp[-g(r_c)/(1+\omega)].}                 \tag{2}
$$
The [certified ratio](certificate.md) of the lower limit to the upper one is about $0.8152200573$. The representative $e^{x_c}$ in $(\rho\sigma,1)$ is about $0.0255648235$. Formula (11) below gives the whole curve. The same limits hold with the second moment channel required to vanish exactly.

## 2. The sharp limiting problem

We specify the inputs from G. Write $dm=d\theta/(2\pi)$ and let $\Pi_o,\Pi_i$ be the densities of harmonic measure at $z_0$ on the outer and inner circles with respect to $dm$, of masses $m=1-\omega$ and $\omega$. Use $H^2$ on the annulus to mean analytic functions with square-summable Laurent boundary lists on both circles. They have strong radial $L^2$ traces, denoted by subscripts $o,i$. We impose real symmetry $H(\bar z)=\overline{H(z)}$ throughout.

In G §§3–5 the size scale is $S_N=N^{-9/2}\rho^N$. Write $c>0$ for the constant in G (5), $B_o,B_i$ for the two weights of G §5, and set
$$
 b(G_1)^2=\int B_o |(G_1)_o|^2\,dm,\qquad
 i(G_1)=\|B_i(G_1)_i\|_\infty .
$$
Here $G_1$ denotes the analytic coefficient after removing the double zero $(z-z_0)^2$ from the normalized limit. The inner weight is smooth and strictly positive. The outer one is bounded below and has singularities of orders $4,3$ at $1,-1$. For errors $d_N e_N$, $d_N\to d>0$, the following are the precise facts we need.

* For any admissible profiles the ratios of their objective values to $S_N$ are bounded. Each subsequential limit $a$ is represented by a $G_1\in H^2$ with
$$
             G_1(z_0)=ca^2,\qquad b(G_1)\le a,\qquad i(G_1)\le d .    \tag{3}
$$
This is G (6)–(8) including the sharp factor of two for the real inner data. G §5 constructs $G_*$ at $d=d_0$ with all equalities, $a=a_0$ and
$$
 B_o |(G_*)_o|^2=a_0^2\Pi_o/m,\quad B_i |(G_*)_i|=d_0,\quad
 G_*(z_0)=ca_0^2,\quad K=\Lambda^\beta d_0^{-p}a_0 .
$$
It is zero-free in the ring and equals $(1-z)^2(1+z)^{3/2}$ times a continuous nonvanishing analytic factor up to the boundary.
* Put $D_0=T E(W)$ as in G §6. This is analytic past the closed ring with zeros only at $1,-1,\sigma,-\sigma$ of respective orders $6,6,1,3$. For any fixed real Laurent polynomial $P$ divisible by $(z-z_0)^2$, put $G_P=D_0P/(z-z_0)^2$. When $G_P(z_0)>0$, the construction of G §§4,6 gives profiles in the prescribed Lipschitz class with $D_2=0$ identically, objective divided by $S_N$ tending to $\lambda_P b(G_P)$ and first channel error divided by $e_N$ of upper limit at most $\lambda_P i(G_P)$, where
$$
                       \lambda_P=G_P(z_0)/(c\,b(G_P)^2).             \tag{4}
$$
In particular the finite inverse and the correction of the three nonlinear moments do not require $P$ to approximate the zero-winding extremal. For any such polynomial, G (12)–(14) hold on each fixed finite set of modes. In G (19) the two free lower jets have diagonal $D_0(z_0)\ne0$, and at (4) the derivative of the scalar last equation is $-G_P(z_0)\ne0$. Thus the same simple-root argument applies.

For $D=d/d_0$ define
$$
   U(D)=\max\left\{h(z_0): h\in H^2,\quad
       \int |h_o|^2\,\frac{\Pi_o}{m}\,dm\le h(z_0),\quad
       \|h_i\|_\infty\le D\right\}.                                \tag{5}
$$
This is exactly the relaxation of (3) with $G_1=G_* h$ and $a=a_0\sqrt{h(z_0)}$. For the division step $G_1/G_*$ has $L^2$ boundary quotients by (3). To justify membership in $H^2$, multiply the quotient by
$$
        \left(\frac{1-z}{1-rz}\right)^2
        \left(\frac{1+z}{1+rz}\right)^{3/2},\qquad r\uparrow1 ,
$$
with branches from the disk. For fixed $r$ the product belongs to $H^2$ by the given factorization. Its trace norms are bounded uniformly since each ratio has modulus at most $2/(1+r)$ on the closed disk. Pass to Laurent coefficients and use Fatou's lemma. The converse follows by multiplication by $G_*$.

Positive constant tests give $U(D)>0$. The outer trace norm is bounded by a constant times $\sqrt{h(z_0)}$, the inner norm by $D$, and evaluation is bounded by a constant times the sum of the norms by the two-circle Cauchy formula. Thus $U$ is finite. Weak compactness of bounded trace pairs, closure of the Laurent coefficient relations, continuity of the evaluation in the weak topology and weak lower semicontinuity give attainment. Convex combinations show $U$ is concave in $D$, hence continuous on $(0,\infty)$.

Every optimizer has equality in the outer constraint. Otherwise multiply it by $\exp(\tau(\sigma^2/z-z))$ for small $\tau>0$. The inner modulus stays unchanged and the value at $z_0$ increases, preserving the strict inequality by continuity. Strict convexity of the squared outer norm now gives uniqueness, since two different optimizers would have a midpoint with strict inequality. Equality of outer traces implies equality of Laurent coefficients.

## 3. Recovery with no continuity assumption on the traces

Here is the extension of G's approximation to arbitrary $G_1$ with finite norms in (3). We can approximate it locally uniformly by $G_P$ as above with
$$
             b(G_P-G_1)\to0,\qquad
             \limsup i(G_P)\le i(G_1).                             \tag{6}
$$
For $0<r<1$ multiply $G_1$ by
$$
         A_r(z)=\prod_{\xi=z,-z,\sigma/z,-\sigma/z}
                            \left(\frac{1-\xi}{1-r\xi}\right)^6 .
$$
The ratio bound above gives the inner estimate as $r\uparrow1$ and dominated convergence gives the weighted outer convergence. For each fixed $r$, $Y=A_r G_1/D_0$ belongs to $H^2$, with bounded inner trace. Indeed the possible boundary poles of $1/D_0$ have been canceled. Take its angular Fejér means $Y_j$, real Laurent polynomials converging locally uniformly and in both $L^2$ traces. This suffices on the outer circle since $B_o |(D_0)_o|^2$ is bounded. On the inner circle let $w=B_i |(D_0)_i|$, continuous even at its zeros, and use the positive Fejér kernel $K_j$. Then
$$
 w(t)|(Y_j)_i(t)|
 \le \|w Y_i\|_\infty+
       \|Y_i\|_\infty \int K_j(t-s)|w(t)-w(s)|\,dm(s).
$$
The last term tends uniformly to zero by uniform continuity at fixed $r$. Taking $P=(z-z_0)^2Y_j$, first letting $j$ grow then $r\uparrow1$, proves (6).

**Filling an outer norm deficit.** In fact every real-symmetric $G_1$ satisfying (3) is realizable as a locally uniform coefficient limit, with size ratio $a$ and second channel exactly zero. If $a=0$, the outer condition forces $G_1=0$ and one can use zero profiles. Otherwise write $G_1=G_*h$. Mix $h$ with a constant $t$ in $(0,\min(1,D))$, with arbitrarily small positive mixing weight. This gives strict room in both constraints by convexity. Denote the mixed coefficient by $G'$ and put $a'^2=G'(z_0)/c$. Then $b(G')<a'$ and $i(G')<d$.

For a sufficiently close fixed approximant $G_P$ from (6), replace it by
$$
     G_{P,j}(z)=G_P(z)+
       \frac{\sqrt{a'^2-b(G_P)^2}}{b(D_0)}D_0(z)z^j,\qquad j\to+\infty .
$$
This is still of the permitted polynomial form. The added term tends to zero locally uniformly and uniformly on the inner circle. Its squared outer norm is exactly the deficit, and the cross term tends to zero by the Riemann–Lebesgue lemma. Thus in the successive limits $j\to\infty$ and then $G_P\to G'$ we get outer norm $a'$, jet coefficient $c a'^2$, and strict room at $d$. In particular the correction factor (4) tends to one. For each sufficiently good fixed polynomial the physical profiles supplied by (4) meet the budget $d_N e_N$ for every sufficiently large $N$. Their normalized analytic functions from G §3 converge locally to $(z-z_0)^2\lambda_{P,j}G_{P,j}$ by G (12) and the convergence of the correction parameters. Let the mixing weight go to zero and take a diagonal sequence on a compact exhaustion. This proves realization of the original $G_1$ with the required objectives and exact second channel.

In particular recovery of the optimizer, combined with (3), gives
$$
                M(d_N e_N)/S_N\longrightarrow a_0\sqrt{U(D)} .
$$
The scaling in G §7 now gives (1) with
$$
                          V(\log D)=D^{-p}\sqrt{U(D)}.             \tag{7}
$$
The proof holds for every sequence $d_N\to d>0$, hence convergence is uniform on compact phase intervals by subsequence extraction. It also gives the same conclusion for the restricted exact second channel. Multiplication $h\mapsto-\rho z h$ is a bijection of the feasible sets at $D$ and $\rho\sigma D$, multiplying the objective by $\rho^2$. This proves periodicity in (7).

## 4. A meromorphic function giving the extremals

Put
$$
                      Z(z)=-2z\,\partial_z g(z).
$$
Here $\partial_z=(\partial_x-i\partial_y)/2$ in Cartesian coordinates. This function is meromorphic with one simple pole at $z_0$ of residue $z_0$. It extends across the boundary circles by harmonic reflection. Its values there are
$$
                      Z_o=\Pi_o,\qquad Z_i=-\Pi_i .
$$
Indeed in log-polar coordinates its real part is $-\partial_{\log|z|}g$ and its imaginary part is $\partial_{\arg z} g$. The boundary values follow by the normal derivative formula for harmonic measure with pole strength $-\log|z-z_0|$, using the angular probability measure on each circle.

Both boundary densities have their strict minimum at angle zero. For $0\le t_1<t_2\le\pi$ reflect in the diameter of angle $(t_1+t_2)/2$. On the half-ring containing $z_0$, subtract the reflected Green function from $g$. The difference has zero boundary values and a positive pole, so it is strictly positive. Comparing on the ray at $t_2$ shows $g(r e^{it_2})>g(r e^{it_1})$ in the interior, with the natural interpretation at the pole. The Hopf boundary lemma on both circular arcs gives the same strict ordering for the densities. Conjugation symmetry handles the other half of each circle.

On the positive ray, angular minimality and harmonicity imply $\partial^2_{\log r}g(r)\le0$. Thus $Z(r)$ is increasing there, strictly by real analyticity and its distinct endpoint values. Write
$$
       t_-=-\Pi_o(0),\qquad t_+=\Pi_i(0),\qquad I=(t_-,t_+).
$$
For each $t\in I$, $Z+t$ has one simple zero $r(t)\in(\sigma,1)$ and no others. Indeed its boundary values have opposite strict signs, so the total change of argument on the two circles is zero and the argument principle gives one zero counted with multiplicity. Real monotonicity locates it, with $r(t)\downarrow\sigma$ as $t\uparrow t_+$ and $r(t)\uparrow1$ as $t\downarrow t_-$. It depends smoothly on $t$ by simplicity. In particular $r_c=r(0)$ is the claimed critical point.

For $t\in I$ define
$$
 \begin{split}
 R_t(\theta)&=1+t/\Pi_o(\theta),\qquad C_t=(m+t)/m,\\
 l_t&=\tfrac12\int\log R_t\,dm,\qquad
 u_t=\tfrac12\int\Pi_o\log R_t\,dm .
 \end{split}
$$
At $t=t_-$ the logarithmic integrals are taken by a one-sided limit. They are finite since a nonconstant real analytic boundary density has only finite-order contact with its minimum, and convergence follows by monotone convergence of the logarithmic difference. Also $0<m+t<1$ throughout the closed parameter interval because both densities are nonconstant and positive.

## 5. Two branches and one period

For $\epsilon=0,1$ put
$$
 X_\epsilon(t)=u_t-\log C_t+k l_t+
                 \epsilon\big(k\log r(t)-g(r(t))\big).              \tag{8}
$$
We show that at $x=X_\epsilon(t)$ the optimizer has no zero in the ring if $\epsilon=0$, and exactly one simple zero $r(t)$ if $\epsilon=1$.

Take $D=e^x$ and set
$$
            B=D^p\exp\big((u_t-\epsilon g(r(t))-\log C_t)/k\big).
$$
Let $v$ be the harmonic extension of the two boundary values
$$
               v_o=\log B+\tfrac12\log R_t,\qquad v_i=\log D ,
$$
minus $\epsilon$ times the Green function with pole $r(t)$. By symmetry of Green functions,
$$
              \exp(v(z_0))= B^m D^\omega e^{u_t-\epsilon g(r(t))}
                               =B^2 C_t .                         \tag{9}
$$
There is a single-valued analytic function $h$ with log modulus $v$ and $h(z_0)>0$. Indeed the logarithmic pole of $v$ when present gives a simple zero. The conjugate period divided by $2\pi$ on a counterclockwise circle near the inner boundary is
$$
       (\log B+l_t-\log D)/L+\epsilon\log r(t)/L .
$$
The first term is the slope of the circular mean of the harmonic extension. For the second, the inward radial derivative in $\log|z|$ of the Green function, averaged on the inner boundary, is the inner harmonic measure of its pole, $-\log r(t)/L$. This proves the sign. The displayed period vanishes by (8), and a small circle about the possible zero contributes an integer. Thus exponentiation of the harmonic conjugate is single-valued. The phase normalization gives real symmetry. For the open parameter interval the boundary data are smooth and the resulting function has continuous nonvanishing boundary values, by the Fourier series of the harmonic extension on collars. Equation (9) gives $h(z_0)=\int |h_o|^2\Pi_o\,dm/m$ and $|h_i|=D$.

To verify optimality take any competitor $f$ in (5), and put $Y=f(z_0)/h(z_0)\ge0$. The only possible extra pole of $f/h$ is canceled by $Z+t$. Applying the residue theorem to $(Z+t)f/(zh)$ gives
$$
       Y=\int(\Pi_o+t)f_o/h_o\,dm
              +\int(\Pi_i-t) f_i/h_i\,dm .                        \tag{10}
$$
This is justified first on interior contours close to the two boundaries, then by strong radial traces. The inner term has modulus at most $\omega-t$. By Cauchy–Schwarz the outer one has modulus at most
$$
   \sqrt{(m+t)\int(\Pi_o+t)|f_o/h_o|^2\,dm}
       \le \sqrt{(m+t)m f(z_0)/B^2}=(m+t)\sqrt Y .
$$
It follows that $Y\le(m+t)\sqrt Y+1-(m+t)$, which excludes $Y>1$. Hence $h$ is the unique optimizer.

Equations (7) and (9) now give the promised parametrization
$$
 \boxed{\displaystyle
         \log V(X_\epsilon(t))
              =\frac{u_t-\tfrac m2\log C_t-\epsilon g(r(t))}{k}.}    \tag{11}
$$

**Coverage and monotonicity.** The two open branches have no coincidences modulo $\Lambda$ except identical parameters on the same branch. In fact changing the phase by an integer period multiplies the optimizer by a power of $-\rho z$ or its inverse. This cannot change whether it has a zero, and the squared outer modulus changes only by a constant factor. Proportionality of $1+t/\Pi_o$ for two parameters then forces equality of the parameters because $\Pi_o$ is nonconstant.

Set $J_t=\int 1/(\Pi_o+t)\,dm$. Direct differentiation gives
$$
       X_0'(t)=\frac{k-t}{2}\left(J_t-\frac1{m+t}\right)>0
$$
by strict Jensen. Write $x_\pm=X_0(t_\pm)$ by continuity. The width $x_+-x_-$ is at most $\Lambda$ by injectivity modulo the period. It is strictly smaller because the other open branch is injective and disjoint modulo the period. By (8) the endpoints of the other branch in order are $x_-$ and $x_+-\Lambda$. Thus $X_1$ decreases strictly by continuous injectivity. The two closed branches cover a period, with (11) at their endpoints by continuity.

Finally $d g(r(t))/dt=t\,d\log r(t)/dt$ by $Z(r(t))=-t$. Therefore for either branch
$$
        \frac d{dt}\log V(X_\epsilon(t))
                =-\frac{t}{k(k-t)}\,X_\epsilon'(t).
$$
This identity does not require division by the derivative of the phase. It gives strict monotonicity on each side of $t=0$ because each phase is strictly monotone. At $t=0$ the zero-free branch gives $X_0=0$ and $V=1$. The one-zero branch gives $X_1=x_c$ and $V=\exp(-g(r_c)/k)$. These are the unique maximum and minimum per period. The variations agree through the two joins, giving strict monotonicity between consecutive extrema. Indeed (11) as a function of phase is continuously differentiable at each interior point by the integral form of the derivative identity and continuity of the inverse parameter. The one-sided derivatives at each join agree as well.

For arbitrary errors tending to zero choose $e_N\le\delta<e_{N-1}$. Then $\log(\delta/(d_0 e_N))$ stays bounded for all large $N$. Uniformity in (1) bounds all subsequential limits by the two extrema, and every intermediate value occurs as a limit on a fixed phase. This proves (2) and identifies the complete cluster set.


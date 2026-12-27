# Uniform prism counts with obtuse angles and curved walls

The new geometric result is [Theorem (A2) and its proof](extension.md). It treats multiple separated free segments and curved ends, with a uniform two-term estimate. We include the argument for acute triangles below because the extension uses its equations and estimates.

[Submission #10618 by Y. Sultan Abylkairov](https://github.com/OpenRSI-Foundation/physics-commons/issues/10618) already states the formula asked for in PC-91138, including the remainder, and covers straight ends with angles up to a right angle in a simply connected section. We make no claim to priority for that conclusion. See [the scope comparison](log.md). The alternate derivation below leads to a uniform family of local models where the angle can vary with the counting threshold.

# The two-term sloshing count for arbitrary acute shores

[PC-91138, issue 10064](https://github.com/OpenRSI-Foundation/physics-commons/issues/10064)

## 1. Result and method

**The formula holds.** For the triangular prism in the question, counting strictly below $T$ with multiplicities and including the zero mode, we obtain
$$
 N(T)=\frac{LM}{4\pi}T^2+
 \left[\frac{L}{2\pi}+\frac M\pi(C(\alpha)+C(\beta))\right]T
 +O_{\Sigma,M}(T^{2/3}),\qquad
 C(\theta)=\frac1{2\pi}\int_0^\infty
 \frac{p\coth(pu)-\coth u}{\sinh u}\,du,\quad p=\pi/\theta .
 \tag{1}
$$

[Mayrand, Senécal and St-Amant](https://doi.org/10.1017/S0305004121000712) constructed reflected waves for special slopes. Zhang and Cui's [pinned note](https://github.com/DelicateNorman/prism-waves/blob/c3a597187d8ebf2445ebddb3ba8c9b1a81acc5f8/proof.md) proposes (1) and proves it for $\theta=\pi/(2q)$ at both ends with integers $q\ge2$. We use their fixed-threshold index formulation (§4), lattice estimates (§§13–15), and local Neumann wedge integral (§§17–18).

The new steps are as follows. At fixed longitudinal frequency the scaled tank has just one transverse mode capable of propagating across its middle. An exact index reduction, up to arbitrarily small shifts of the spectral parameter, replaces the ends by two scalar boundary conditions and two integer counts. We bound the variation and curvature of the resulting phase away from a small exceptional set. This gives a sharp lattice estimate with an as yet unknown phase integral. We determine that integral by varying the length in a separate family of tanks and using a positive trace difference. No averaging is performed on the count asserted in (1).

Write $\Delta_\ell$ for the triangle of top length $\ell$ with the prescribed angles and take depth $y$ positive downwards. For $t\ge0$ let $Q_\ell(t)$ be the strictly negative index of
$$
 \mathfrak a_t[u]=\int_{\Delta_\ell}(|\nabla u|^2+t^2|u|^2)
                         -\int_{\rm top}|u|^2,\qquad u\in H^1(\Delta_\ell).
$$
The same notation for the form on another domain will always refer to the indicated top and natural Neumann boundary elsewhere unless constraints are specified. Set
$$
 X=MT/\pi,\qquad t_n=n/X,\qquad k(t)=\sqrt{(1-t^2)_+}.
$$
Expansion in longitudinal Neumann cosines followed by planar dilation by $T$ gives
$$
 N(T)=\sum_{n\ge0} Q_{LT}(t_n).
 \tag{2}
$$
Indeed the negative index of the energy minus $T$ times the squared free trace is the sloshing count, by harmonic minimization for the trace, and both terms separate. For comparison an infinitely deep strip of width $\ell$ with Neumann sides has count for $0<t<1$
$$
 Q_\ell^0(t)=\#\{j\ge0:j<\ell k(t)/\pi\}
$$
by horizontal cosines and exponential decay in depth. It has count zero for $t\ge1$.

## 2. Coarse estimates and truncation in depth

All implicit constants can depend on the fixed geometry. Uniformly for $\ell\ge1$,
$$
 Q_\ell(t)=\ell k(t)/\pi+O(\log(2+\ell)),\qquad Q_\ell(t)=0\quad(t\ge B)
 \tag{3}
$$
for a fixed $B>2$. The same estimates hold for a triangle with the same type of slope at one end and a vertical side at the other, with either Neumann or Dirichlet condition there.

Here are details. On a triangle of this shape the top trace satisfies
$$
 \|u\|_{\rm top}^2\le C(\|u\|_2\|\nabla u\|_2+\ell^{-1}\|u\|_2^2)
$$
by the divergence theorem applied to the position vector relative to the bottom vertex times $|u|^2$. This proves the vanishing assertion. A rough bound $O(1+\ell)$ follows by cutting at a small constant depth and freeing the cuts. This gives two fixed end triangles, or one at a vertical termination, and a rectangle. The lower region has nonnegative form. Fixed bounded pieces have bounded count by compact trace. The vertical form on $(0,h)$ with Robin coefficient one at zero and Neumann bottom has just one negative eigenvalue $-\rho^2$, with $\rho\tanh(\rho h)=1$. For Dirichlet bottom and $h>1$ the equation is $\rho\coth(\rho h)=1$. Uniqueness follows also by imposing zero trace at the top, a single condition. For large $h$ both roots satisfy $|\rho-1|\le Ce^{-c h}$ by their equations.

Now cut at depth $h=C_0\log(2+\ell)$ for large $\ell$. For an upper bound free the horizontal cut and the two vertical cuts at the lower endpoints of the slopes in the truncated tank. The end pieces cost $O(h)$ by the rough estimate. For a lower bound use just the middle rectangle with zero values on its bottom and vertical sides, extending by zero. The width in both tests is $\ell-O(h)$. Each rectangular count is its width times $\sqrt{(\rho^2-t^2)_+}/\pi+O(1)$. Taking $C_0$ large proves (3), including near $t=1$.

From now on take
$$
 \epsilon=T^{-2/5},\qquad \epsilon\le t\le B,\qquad
 c_0T\le \ell\le C_0' T^2 ,
 \tag{4}
$$
with fixed constants accommodating $\ell=LT$ and $\ell=R/t$ for $T\le R\le2T$. Partition the $t$ range into dyadic bands $\tau\le t\le2\tau$, starting at $\epsilon$ and clipping the last band. Choose at every band a **fixed** depth
$$
 H=A\log T/\tau,\qquad
 a_\theta=H\cot\theta,\qquad d=\ell-a_\alpha-a_\beta,
$$
where $A$ is sufficiently large. Thus $d\asymp\ell$. Cutting the tank at $H$ gives a trapezoid consisting of a middle rectangle of width $d$ and two right triangles of top widths $a_\theta$. Let $Q^{\rm cap}_\ell(t)$ use this trapezoid with Neumann bottom. With $\eta=T^{-20}$,
$$
 Q^{\rm cap}_\ell(t+\eta)\le Q_\ell(t)\le Q^{\rm cap}_\ell(t).
 \tag{5}
$$
The upper bound is Neumann splitting. To prove the lower bound note that the cap has the uniform trace estimate with $H^{-1}$ in place of $\ell^{-1}$ by splitting it into its three pieces and using the one-dimensional trace bound in the rectangle. Its count is $O(\ell)$ by the same splitting.

A normalized negative eigenfunction $v$ on the cap at $s=t+\eta$ satisfies the unshifted eigenvalue equation at $-\mu^2$ with $\mu\ge s$. Its gradient and top trace are bounded by the trace estimate. Testing with $e^{2cy}v$ gives
$$
 \|\nabla(e^{cy}v)\|_2^2+(\mu^2-c^2)\|e^{cy}v\|_2^2
       =\|v\|_{\rm top}^2,\qquad c=\tau/4 .
$$
Thus the $H^1$ norm in $H-1<y<H$ is $O((1+\tau^{-1})e^{-c(H-1)})$. On the entire negative subspace the same estimate costs at most $O(\sqrt\ell)$ extra by Cauchy–Schwarz. A fixed smooth cutoff to zero in that last layer and extension by zero now change the form on unit vectors by $O(T^{-40})$ if $A$ is sufficiently large. The margin $s^2-t^2$ is larger. The cutoffs are injective on this subspace, proving (5).

## 3. Reduction to one mode and two auxiliary end problems

Use the vertical orthonormal eigenbasis $e_j$ of the middle rectangle, with eigenvalues $\nu_0=-\rho^2$, $\nu_j\ge0$ for $j\ge1$, at depth $H$ and Neumann bottom. In particular $|\rho-1|\le T^{-60}$ on increasing $A$. We work away from $|t-1|\le 2\epsilon$.

For $t<1-2\epsilon$ keep the coefficient of $e_0$ on the whole middle interval. All other coefficients can be minimized for their prescribed two end values. For $t>1+2\epsilon$ minimize all of them. For each minimized coefficient, with $\kappa_j=\sqrt{t^2+\nu_j}$, the resulting two-end matrix is
$$
 \kappa_j\begin{pmatrix}\coth(\kappa_j d)&-\operatorname{csch}(\kappa_j d)\\
                  -\operatorname{csch}(\kappa_j d)&\coth(\kappa_j d)\end{pmatrix}.
 \tag{6}
$$
This follows by solving $-u''+\kappa_j^2 u=0$ on the interval. The eliminated zero-end functions give a positive form, so the index is preserved. All operations hold on the energy domain by orthogonal expansion. In particular the admissible endpoint data of the minimized modes are the sequences with finite sum of $\kappa_j$ times the squared end values, by (6) and the energy of the minimizing extensions. Equivalently this follows by adding a constant to the vertical form to make its norm equivalent to $H^1$ and using the corresponding product form on the rectangle.

In a comparison model replace (6) by $\kappa_j I$ for each minimized mode. This amounts to attaching an independent infinite half-strip of height $H$ to each end triangle, in the minimized modes alone, and minimizing there. The eigenvalues of (6) are $\kappa_j\tanh(\kappa_j d/2)$ and $\kappa_j\coth(\kappa_j d/2)$. Their squares differ from $\kappa_j^2$ by at most $C\kappa_j^2 e^{-\kappa_j d}$, uniformly $O(T^{-60})$ since $\kappa_j\ge c\epsilon$ and $d\gtrsim T$. Thus replacing $t$ by $t-\eta$ or $t+\eta$ in the comparison model bounds the cap form from below or above, including the side triangles and the retained coefficient, which vary monotonically. With $\mathcal Q_\ell$ denoting the model index, (5) gives
$$
 \mathcal Q_\ell(t+2\eta)\le Q_\ell(t)\le\mathcal Q_\ell(t-\eta).
 \tag{7}
$$
The same $H$ and choice of modes are used in these comparisons.

We describe the model precisely. At an end let $V$ be the space of pairs of $H^1$ functions on its triangle and its half-strip. In the range below $1$ the strip function is orthogonal to $e_0$ on almost every vertical slice. At the joint its trace equals the projection of the triangle trace onto the modes $j\ge1$. Write $c(u)$ for the remaining scalar coefficient of that trace along $e_0$. In the range above $1$ all modes are included and the traces match fully. Use the sum of the volume energies minus squared top traces on the two pieces, shifted by $s=t^2$ times their total squared volume norm. Denote this form by $a_s$. Below $1$ also use the restricted domain $V_D=\{u\in V:c(u)=0\}$. In the model the two ends below $1$ are coupled only through the remaining interval function with its endpoint values $c(u)$.

These are closed semibounded forms on the corresponding direct sums of volume spaces, with the indicated transverse subspace in the strip. This follows from the trace bounds and closed matching conditions. Density follows using functions supported away from the joint, with finite transverse sums on the strip. The functional $c$ is onto, for one can extend the smooth trace $e_0$ from the vertical side into the triangle. The map can for instance be taken constant along horizontal lines from that side. The strip energy at the relevant shifts is positive. Hence the end indices, for both domains when applicable, lie between the triangle indices with Dirichlet and Neumann vertical joint, by extension by zero and by freeing the joint. This comparison is valid also for $s$ in a small neighborhood of the evaluation point, so any spectrum near zero there consists of isolated eigenvalues of finite multiplicity. Indeed the spectral subspace up to a slightly positive level is finite dimensional by the comparison at a slightly smaller shift.

It follows from (3) that each end index is
$$
 a_\theta k(t)/\pi+O(\log T).
 \tag{8}
$$
Each is nonincreasing in $t$ for fixed $H$. On a band below $1-2\epsilon$ the number of points of noninvertibility, counted with multiplicity, is $O(\log T)$. Indeed the decrease of $k$ over a small band is $O(\tau^2)$ and $a_\theta=O(\log T/\tau)$. On bands bounded away from zero use $O(1)$ for the decrease. Above $1+2\epsilon$ the leading term is zero. This reasoning covers endpoints of bands as well, by enlarging each band slightly while staying on its side of the transverse threshold, or by using one-sided limits.

## 4. The two end phases

Remove from $[0,B]$ the interval $[0,\epsilon]$, the interval $|t-1|\le2\epsilon$, and the $\epsilon$-neighborhoods of band endpoints, these interval endpoints and all points of noninvertibility just counted on their respective bands. Denote the remaining set by $G$, with subsets $G_-$ below $1$ and $G_+$ above $1$. Its complement has length $O(\epsilon\log^2 T)$ and consists of $O(\log^2 T)$ intervals. The same number bounds the components of $G$. Choices at finitely many endpoints are immaterial with the corresponding $O(\log^2 T)$ point costs in sums.

For $t\in G_-$ the restricted end form has an invertible operator $D+s$ at $s=t^2$, where $D$ denotes its operator at shift zero. There is a unique $w_s\in V$ such that
$$
 c(w_s)=1,\qquad a_s(w_s,v)=0\quad(v\in V_D).
$$
To see this, start with any lift and correct on $V_D$ by the inverse of the form there. This inverse between the form space dual and the form space is bounded by the spectral theorem, since $(1+|x|)/|x+s|$ is bounded on the spectrum of $D$. Define the real scalar $m_\theta(s)=a_s[w_s]$. Splitting $u=c(u)w_s+u_D$ gives an orthogonal sum for the form. In particular a zero of $m_\theta$ would imply a kernel on $V$. The functions depend smoothly on $s$ between the exceptional points by the resolvent identity.

Here are bounds independent of the possible sizes of these scalars. Suppress $\theta$. Differentiating on the restricted space gives
$$
 w_s'=-(D+s)^{-1}w_s,\qquad
 m'(s)=\|w_s\|_2^2,\qquad
 m''(s)=-2\langle w_s,(D+s)^{-1}w_s\rangle.
$$
For $t\in G_-$ a shift interval of radius $c t\epsilon$ around $s$ stays a distance at least $c t\epsilon$ from the singular shifts for either domain, by the definition of $G$ and $t\ge\epsilon$. This includes the spectral bound from the positive strip modes, since $s=t^2$. With $h=c t\epsilon$ small enough, $|m''|\le 2m'/h$ on that interval. Thus $m'$ stays comparable to its central value there. By monotonicity and absence of a zero, integrating towards smaller absolute values of $m$ gives
$$
 |m'/m|\le C/h,\qquad |m''/m|\le C/h^2
$$
at the center. The same reasoning works with half the removed distance. Changing variable to $t$ gives first and second derivatives of $\log |m(t^2)|$ bounded by $C/\epsilon$ and $C/\epsilon^2$. These estimates hold also for $\log k_H(t)$, where $k_H(t)=\sqrt{\rho^2-t^2}$. It follows that
$$
 \phi_\theta(t)=\operatorname{arccot}\big(m_\theta(t^2)/k_H(t)\big)\in(0,\pi),
 \qquad
 |\phi_\theta'|\le C/\epsilon,\qquad |\phi_\theta''|\le C/\epsilon^2 .
 \tag{9}
$$
Indeed $\operatorname{arccot}(\pm e^u)$ has bounded first and second derivatives as a function of $u$. These bounds do not require lower estimates on spectral gaps between successive end eigenvalues.

Let $J_\theta(t)$ be the restricted end index below $1$, and the full end index above $1$. Above $1$ the model index is their sum. Below $1$ the remaining interval form is
$$
 \int_0^d (|v'|^2-k_H^2|v|^2)
  +m_\alpha |v(0)|^2+m_\beta |v(d)|^2.
$$
Its negative index is the number of positive integers strictly below
$(d k_H+\phi_\alpha+\phi_\beta)/\pi$. To verify the integer convention, a kernel is present precisely when this quantity is an integer, by solving with $\sin(k_H x+\phi_\alpha)$. It is simple. Beginning at equal large positive end coefficients and decreasing them to their respective values increases the index by one at each crossing. Strict crossing follows from nonvanishing boundary values and the derivative of the form. The initial count follows by the Dirichlet limit, with a Dirichlet zero counted as negative for sufficiently large finite positive coefficients. Indeed the ordered eigenvalues increase to the Dirichlet values by compactness on the interval and are strictly increasing for finite coefficients by the same boundary derivative formula. This proves the convention even at an endpoint crossing.

On $G$ define a piecewise smooth function $P(t)$ independent of $\ell$ by
$$
 P(t)=\begin{cases}
 J_\alpha+J_\beta+
 (\phi_\alpha+\phi_\beta-(a_\alpha+a_\beta)k_H)/\pi,&t\in G_-,\\
 J_\alpha+J_\beta,&t\in G_+ .
 \end{cases}
$$
By (8) and the approximation to $\rho$, $|P|\le C\log T$. On each component of $G_-$ it has first derivative bounded by $C\epsilon^{-1}\log T$. Moreover, for $\ell=LT$,
$$
 F(t)=\ell k(t)/\pi+P(t),\qquad
 -F''(t)\asymp T(1-t^2)^{-3/2}.
 \tag{10}
$$
For the derivative bound use $a_\theta=O(\log T/\tau)$ and $|k_H'|=t/k_H$. For (10) use $k''=-(1-t^2)^{-3/2}$, the analogous formula for $k_H$ with numerator $\rho^2$, $a_\theta=o(T)$, and $\epsilon^{-2}=o(T)$ in (9).

For all lengths (4), put $F_\ell(t)=\ell k(t)/\pi+P(t)$ on $G_-$. The same band formulas hold at $t\pm 2\eta$ for $t\in G$, with the same integer indices. The estimates above give
$$
 \begin{array}{ll}
 Q_\ell(t)=\lfloor F_\ell(t)\rfloor+
    O\big(\mathbf 1_{\operatorname{dist}(F_\ell(t),\mathbb Z)\le T^{-10}}\big),
                 & t\in G_-,\\
 Q_\ell(t)=P(t),& t\in G_+ .
 \end{array}                                                       \tag{11}
$$
In fact (7) bounds the count by the model with shifted parameters. Replacing $k_H$ by $k$ in the bulk term costs $O(T^{-50})$, and the shift changes the phase including the bulk by $o(T^{-10})$ since $\ell=O(T^2)$. The interval count is of order at least $T\sqrt{\epsilon}$ on $G_-$, so no lower cutoff at zero is involved. Equation (11) allows strict inequalities and all exact ties.

## 5. Sharp summation on the prescribed length

The following function isolates the difference from an infinitely deep vertical strip after averaging the fractional part:
$$
 Z(t)=\begin{cases}
 P(t)-1,&t\in G_-,\\
 P(t),&t\in G_+,\\
 0,&\text{otherwise}.
 \end{cases}                                                       \tag{12}
$$
It is bounded by $C\log T$ and has variation $O(\epsilon^{-1}\log^3 T)$ by (9) and the number of components. It depends on the large parameter $T$.

We claim
$$
 N(T)=\frac{LM}{4\pi}T^2+\frac{L}{2\pi}T+
   X\left(\frac12+\int_0^B Z(t)\,dt\right)+O(T^{2/3}).
 \tag{13}
$$
We include details of the oscillatory estimate because bad sets with a logarithmically growing number of components must be handled without a logarithmic loss in the remainder. For positive integers $h$ put
$$
 S_h=\sum_{t_n\in G_-}\exp(2\pi i h F(t_n)).
$$
On dyadic ranges $D\le X-n\le 2D$ the phase $h F(n/X)$ has absolute second derivative comparable to $h\sqrt{T}\,D^{-3/2}$ by (10). With $\Lambda$ this latter value, the second derivative estimate on an interval of length $l$ costs $O(l\sqrt{\Lambda}+1/\sqrt{\Lambda}+1)$. For completeness, when $\Lambda$ is small remove points where the first derivative lies within $\sqrt\Lambda$ of an integer. Monotonicity gives $O(l\Lambda+1)$ intervals each of length $O(1/\sqrt\Lambda)$. On the remaining intervals consecutive phase differences stay in a single unit interval away from integers by $\sqrt\Lambda$. They are monotone, so summation by parts with $(e^{2\pi i x}-1)^{-1}$ costs $O(1/\sqrt\Lambda)$ per interval by the variation of the cotangent. Endpoints have the same allowance. For $\Lambda$ bounded below use the trivial estimate.

The first costs sum using the **total length** in each dyadic range. The other costs allow $O(\log^2 T)$ pieces per range. Summing the geometric series gives
$$
 |S_h|\le C\big(\sqrt{Th}+\sqrt{T/h}\log^2 T+\log^3 T\big).
$$
For $H_0=\lfloor T^{1/3}\rfloor$, the Erdős–Turán discrepancy bound therefore gives
$$
 O\left(T/H_0+\sum_{1\le h\le H_0}|S_h|/h\right)=O(T^{2/3}).
$$
This bounds both the number of threshold exceptions in (11) and the sum of $\{F(t_n)\}-1/2$ by integration over arcs. The same conclusion follows from the Fejér and squared Fejér kernels of §§13–14 of the pinned note.

On $[0,B]\setminus G$ use (3). The total cost of replacing the count there by the bulk alone is
$O((T\epsilon+1)\log^3 T)=o(T^{2/3})$. Thus (11)–(12) give the bulk sum plus $X/2+\sum_n Z(t_n)+O(T^{2/3})$. Replacing the $Z$ sum by $X$ times its integral costs at most its variation and a bounded endpoint allowance of order $\log T$. Finally
$$
 \sum_{n=0}^{\lfloor X\rfloor}k(n/X)
     =\pi X/4+1/2+O(X^{-1/2}).
$$
Indeed the trapezoidal error through the penultimate mesh point is bounded by a constant times the integrated absolute second derivative in the mesh coordinate, which is $O(X^{-1/2})$ there. The omitted endpoint terms have the same size. Multiplying by $LT/\pi$ proves (13).

## 6. Determining the phase integral by a different length experiment

For $R\ge1$ let $K_R$ take prescribed top Neumann flux to the top value of the solution of $(-\Delta+1)u=0$ on $\Delta_R$, with zero flux elsewhere. Define $K_R^0$ similarly on the infinitely deep strip of width $R$. Both are compact positive operators on $L^2(0,R)$ by the weak energy formulation and compact trace near the top. Write $n(K;t)$ for the count of eigenvalues strictly greater than $t>0$. Then
$$
 K_R\ge K_R^0,\qquad
 n(K_R;t)=Q_{R/t}(t),\qquad n(K_R^0;t)=Q^0_{R/t}(t).
 \tag{14}
$$
The order follows from maximizing twice the flux pairing minus the volume energy, since any strip trial function restricts to the triangle with the same top trace. For the index, let $J$ denote the trace from the volume space with the $H^1$ energy inner product. Then $K=JJ^*$, and the count is the negative index of the volume energy minus $1/t$ times the squared top norm. Dilating the planar domain by $1/t$ gives (14).

We prove in §§7–8 that $K_R-K_R^0$ is trace class and
$$
 \operatorname{Tr}(K_R-K_R^0)
      = C(\alpha)+C(\beta)-1/2+O(e^{-cR}).
 \tag{15}
$$
The trace equals the integral over $0<t<\infty$ of the difference of counts in (14). Indeed the ordered eigenvalues of the two operators are ordered pairwise. The sum of the first $j$ differences is bounded above by the trace and below by its compression to the first $j$ eigenvectors of $K_R^0$, by the variational principle for sums of eigenvalues. These are a complete cosine basis, so the lower bound tends to the trace. Integration of the nonnegative differences of corresponding indicator functions proves the assertion.

Average (14) in $T\le R\le 2T$ with normalized Lebesgue measure. For $t\in G_-$ the leading phase of the count is $R k(t)/(\pi t)$ in both domains. As $R$ varies it runs at constant speed over a length at least $cT\sqrt\epsilon$. Thus the average fractional part differs from $1/2$ by $O((T\sqrt\epsilon)^{-1})$, uniformly with or without the shift $P(t)$. The average threshold exception in (11) is $O(T^{-10}+(T\sqrt\epsilon)^{-1})$. The strip count is the unshifted floor plus one almost everywhere. Consequently the average difference is $Z(t)+O((T\sqrt\epsilon)^{-1})$ there and equals $Z(t)$ on $G_+$.

On the omitted set in $(0,B]$ the absolute difference is at most $C\log(2+2T/t)$ by (3). Its integral is $O(\epsilon\log^3 T)$, including $t\downarrow0$. For $t>B$ both operators have zero count for sufficiently large $T$. Indeed the trace inequality at length $R$ implies a uniform bound on $\|K_R\|$ for $R\ge1$, and we take $B$ larger if needed. Equations (14)–(15) now imply
$$
 \int_0^B Z(t)\,dt=C(\alpha)+C(\beta)-1/2+
 O\big(\epsilon\log^3 T+(T\sqrt\epsilon)^{-1}\big).
 \tag{16}
$$
This error is $o(T^{-1/3})$. Substitution in (13) gives (1) once (15) is justified.

## 7. Localizing the positive trace difference

For an infinite sector of opening $\theta\le\pi$ let $K_\theta^{\rm w}$ be the same flux-to-value operator for $-\Delta+1$ on the upper ray, with Neumann condition on the other ray. At $\theta=\pi$ the two rays form the boundary of a half-plane. All these operators on $L^2(0,\infty)$ are bounded by the trace theorem. The operator
$$
 D_\theta=K_\theta^{\rm w}-K_\pi^{\rm w}
$$
is positive by restriction in the variational principle. We show in §8 that
$$
 \operatorname{Tr}D_\theta=C(\theta),\qquad C(\pi/2)=1/4.
 \tag{17}
$$

We give details of the locality needed for (15) because the individual operators on the top need not have finite trace. Use the triangles and strips of width $R\ge1$ and the fixed sectors, including the half-plane. For flux $h$ supported on part of their top, the corresponding solution satisfies
$$
 \|u\|_2\le C\|h\|_{L^1}
 \tag{18}
$$
for $h$ in both $L^1$ and $L^2$. In fact the Neumann resolvent of $-\Delta+1$ maps $L^2$ volume data into $L^\infty$ uniformly. To see this, first note the uniform $H^1$ to $L^6$ embedding. For sectors use Lipschitz extension. For triangles scale the fixed-domain inequality
$\|v\|_6\le C\|v\|_2^{1/3}(\|\nabla v\|_2+\|v\|_2)^{2/3}$
from unit width, obtained by extension and planar interpolation. The resulting coefficient of $\|v\|_2$ inside the parentheses is $R^{-1}$. The same bound on the strip follows by reflection with cutoffs at distance of order one from its boundaries.

For the volume equation with source $f$ of norm one in $L^2$, the solution $v$ has $H^1$ norm at most one. Testing a real solution with its signed truncation above modulus $k$ gives
$$
 \|(|v|-k)_+\|_6\le C|\{|v|>k\}|^{1/3}.
$$
Indeed the squared $H^1$ norm of the truncation is bounded by its $L^2$ norm, which is at most its $L^6$ norm times the measure factor. Thus for $j>k$ the level measures satisfy $Y_j\le C(j-k)^{-6}Y_k^2$. Starting at $k=1$, $Y_1\le1$, and choosing $k_n=1+A_0(1-2^{-n})$ with $A_0$ large gives $Y_{k_n}\le2^{-6n}$ by induction. This proves the resolvent bound. Traces preserve the essential bound by truncation. Testing the volume and flux equations against one another proves (18) by duality.

At distance at least $r\ge2$ from the flux support, the $H^1$ norm of $u$ is at most $Ce^{-cr}\|h\|_1$. Indeed test with $\zeta^2 u$ where $\zeta$ is zero near the flux and equals the exponential of half the distance beyond distance one, initially truncated at large height. The identity
$$
 \|\zeta u\|_{H^1}^2=\int |\nabla\zeta|^2|u|^2
$$
bounds the left side by a constant times $\|u\|_2^2$ after absorption. Removing the truncation proves the assertion.

If two domains agree in a distance $r$ neighborhood of the support, their flux quadratic forms differ by at most $Ce^{-cr}\|h\|_1^2$. Choose a cutoff equal to one near the support and zero beyond distance $2r/3$, with bounded derivative supported past $r/3$. Test each weak equation by the cutoff times the other solution, and subtract. Only the derivative of the cutoff contributes, giving the bound by the preceding decay estimate. This argument uses no normal derivative of the cutoff on a wall.

For a positive bounded operator $D$ on a finite interval $I$, its possibly infinite trace is the limit of
$$
 \sum_{J\in\mathcal P}\frac{1}{|J|}\langle \mathbf1_J,D\mathbf1_J\rangle
 \tag{19}
$$
for successive dyadic refinements $\mathcal P$ of $I$, by the increasing dense family of step-function spaces. Thus a comparison as above with bound $Ce^{-cr}\|h\|_1^2$ costs at most $C|I|e^{-cr}$ in these traces. This reasoning applies to differences of two comparisons by the triangle inequality.

On the left half of the top the triangle agrees to distance $cR$ with the infinite sector at the left, and the strip with the right-angle sector. Indeed the opposite supporting line is at distance at least $(R/2)\sin\beta$ for the triangle. Therefore for that half the trace of $K_R-K_R^0$ equals the trace of the compression of $D_\alpha-D_{\pi/2}$ to $(0,R/2)$ up to $O(R e^{-cR})$. Apply (19) term by term, using (17) for finiteness. The sector comparison with the half-plane on each ray interval $(j,j+1)$ at large $j$ costs $O(e^{-cj})$ by the same argument, since the nearest other wall is at distance at least $c j$. This bounds the trace tail of $D_\theta$. Thus the left half contributes $C(\alpha)-1/4+O(e^{-c'R})$, and the right half contributes $C(\beta)-1/4+O(e^{-c'R})$. The trace of a positive operator is the sum of the traces on the two complementary subspaces. This proves (15) given (17).

## 8. Computing the sector trace

We connect the local integral of §§17–18 in the pinned note to an actual positive operator trace. For $p=\pi/\theta$ put
$$
 P_p(v)=p\left(I_0(v)+2\sum_{j\ge1}I_{jp}(v)\right),\qquad
 D_p^{\rm heat}(v)=e^{-v}(P_p(v)-P_1(v)).
$$
Here $I_\nu$ is the modified Bessel function. The volume Neumann heat kernel on two points of the upper ray, at radii $x,z>0$, has boundary value
$$
 \frac{1}{2\pi s}e^{-(x-z)^2/(4s)}e^{-v}P_p(v),\qquad
 v=xz/(2s),\quad s>0 .
 \tag{20}
$$
This is the sector expansion of [Nursultanov, Rowlett and Sher, §2](https://doi.org/10.1007/s40316-024-00237-4). Indeed the normalized Neumann cosine modes give endpoint weights $1/\theta,2/\theta,\ldots$. The radial heat kernel in measure $z\,dz$ for order $\nu$ is $e^{-(x^2+z^2)/(4s)}I_\nu(xz/(2s))/(2s)$ by the Hankel transform and [Weber's integral](https://dlmf.nist.gov/10.22.E67). At $\theta=\pi$, $P_1(v)=e^v$ by reflection in the line or the Bessel generating function.

For the angles here $D_p^{\rm heat}(v)\ge0$. To check the sign, start with a smooth radially decreasing nonnegative approximation to a point source at a point of the upper ray, supported in a ball avoiding the other wall and normalized in the half-plane. The half-plane evolution is the restriction of the radial nonincreasing whole-plane heat evolution about that point, by reflection. Radial monotonicity follows for example by convolution of radial nonincreasing functions using the layer-cake formula and ball intersections. On restriction to the sector its outward normal derivative on the other wall is nonpositive by convexity. It has the same initial data as the sector evolution. Their difference, sector minus restriction, has nonnegative flux and zero initial data, hence is nonnegative by the negative-part test. At positive time one may pass to the point-source limit and the top boundary by continuity of the heat kernels there, giving the claimed sign by (20).

For clarity, the integral needed at the diagonal is finite without any regularization. For $a=\cosh w>1$,
$$
 \int_0^\infty e^{-av} I_\nu(v)\,dv=e^{-\nu w}/\sinh w,\qquad \nu\ge0 .
$$
This follows as in the pinned note by the Bessel equation. The transform $F(a)$ satisfies $(a^2-1)F''+3aF'+(1-\nu^2)F=0$ by integration by parts. Then $F(\cosh w)\sinh w$ solves $Y''=\nu^2Y$, and $F(a)\sim 2^{-\nu}a^{-1-\nu}$ at infinity selects the displayed branch, including $\nu=0$. Using the sign just proved, the Laplace integral for $v^{-1/2}$, and summing the two positive series separately at each $a>1$, we obtain
$$
 \begin{aligned}
 I&=\int_0^\infty v^{-1/2}D_p^{\rm heat}(v)\,dv\\
 &=\frac1{\sqrt\pi}\int_1^\infty
 \frac{p\coth(pw/2)-\coth(w/2)}{\sqrt{a-1}\sinh w}\,da\\
 &=\sqrt{\frac2\pi}\int_0^\infty\frac{p\coth(pu)-\coth u}{\sinh u}\,du .
 \end{aligned}
 \tag{21}
$$
The last integral converges by expansion at zero and exponential decay at infinity.

The kernel of the trace difference $D_\theta$ on compact subintervals of the open ray is
$$
 d_\theta(x,z)=\frac1{2\pi}\int_0^\infty
 e^{-s-(x-z)^2/(4s)}D_p^{\rm heat}(xz/(2s))\,\frac{ds}{s}.
 \tag{22}
$$
Here is a justification of the boundary resolvent identity. For a smooth flux $h$ supported on such a subinterval the boundary distribution is continuous on $H^1$ and can be approximated in its dual by averaging the same flux through a layer of thickness $\delta$ inside the domain. The error is at most $C\sqrt\delta\|h\|_2$ by integration along normals. For the Neumann Laplacian the resolvent quadratic form on this dual is the integral of the heat quadratic forms with weight $e^{-s}$ by the spectral theorem, using the square of the $L^2$ norm after heat evolution for time $s/2$. For each fixed $s>0$ the heat operator maps the dual continuously to the form domain. Thus the heat quadratic form of the boundary distribution uses precisely the boundary kernel (20), by the layer approximation and continuity at positive time. Subtracting the two integrals gives (22). To justify exchanging the integrations and continuity of the difference kernel, set $v=xz/(2s)$. On a compact positive interval the resulting integrand is bounded by $C e^{-c/v}D_p^{\rm heat}(v)/v$, integrable by (21). The identity extends by density.

By (19) for a continuous kernel, the trace on a compact positive interval is the ordinary integral of its diagonal. Exhausting the open ray by such intervals and using positivity of $D_\theta$ gives
$$
 \operatorname{Tr} D_\theta
 =\int_0^\infty d_\theta(x,x)\,dx
 =\frac{I}{2\sqrt{2\pi}}=C(\theta).
$$
For the middle equality substitute $v=x^2/(2s)$ and integrate $e^{-s}s^{-1/2}$, using nonnegativity. For $p=2$ the numerator $2\coth(2u)-\coth u$ equals $\tanh u$ and hence $C(\pi/2)=1/4$. This proves (17), finishes (15)–(16), and establishes the ordinary count (1).

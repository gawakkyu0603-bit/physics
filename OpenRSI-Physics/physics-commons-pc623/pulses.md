# Large, short pulses on a slowly varying background

This consequence uses the propagation bound proved in the main manuscript. The abstract perturbative step is a local $L^2$ Schur argument. Its application allows order-one rapid barrier changes on **every** sufficiently long interval.

Let $V_{\rm b}$ denote a background satisfying the main oscillation condition with uniform slack on an interval $I$, and let $D(t,x)$ be an extra real bounded multiplication potential supported in the same ball $B$. Set $b(t)=\|D(t)\|_\infty$, $B_*=\|b\|_\infty$ and
$$
d_I=\sup_{t\in I}\int_{I\cap(-\infty,t]}w(t-s)b(s)\,ds,\qquad w(u)=(1+u)^{-3/2}.
$$
Write $C$ for the uniform $B$-to-$B$ constant in the background propagator estimate (1). If
$$
C^2 d_I\,B_*\|w\|_1<1,                                                       \tag{3}
$$
the full potential $V_{\rm b}+D$ has the integrated local estimate (2) from the left endpoint of $I$, with constants uniform under a common strict bound below 1. The main window exclusion and full-line-of-future-times scattering therefore apply. The perturbation may always be chosen positive so that the complete drive remains a PC-623 potential.

Indeed, variation of constants relative to the **evolving background** gives, for the local norm, a positive-kernel bound with kernel $Cw(t-s)b(s)\mathbf1_{s\le t}$. Its largest row integral is at most $Cd_I$, and its largest column integral is at most $CB_*\|w\|_1$. Its $L^2(I)$ operator norm is therefore at most the square root in (3). The homogeneous term obeys the background integrated bound (2) even for arbitrary initial data. On each finite interval $I$ absorb the contraction, and on an infinite interval use finite exhaustion. For another observation ball $J$ the forcing term is bounded by Young's convolution inequality using the background $B$-to-$J$ estimate and $b\le B_*$.

For scattering, the free local smoothing map $T h(t)=\chi_B U_0(t)h$ is bounded from $L_x^2$ to $L^2_{t,x}$ by the same $TT^*$ argument using the free localized propagator. Its adjoint therefore gives
$$
\left\|\int_u^v U_0(-t)\big(V_{\rm b}(t)+D(t)\big)\psi(t)\,dt\right\|_2
\le C_B\,\|(\|V_{\rm b}\|_\infty+B_*)\chi_B\psi\|_{L^2([u,v]\times\mathbb R^3)} .
$$
The right side vanishes as $u,v\to\infty$. This proves the strong limit to free data for every datum. The inverse follows as in the main proof by Cook comparison on bounded-support free data.

There is also a criterion that retains the pointwise cutoff bound (1). Write $d_-=d_I$ and $d_+=\sup_{s\in I}\int_{I\cap[s,\infty)}w(t-s)b(t)\,dt$. Suppose
$$
\theta=2^{3/2}C(d_-+d_+)<1. \tag{4}
$$
For $s<t$, split the following integral at $(s+t)/2$. On the first half, $w(t-u)\le2^{3/2}w(t-s)$ and the other factor integrates against $b(u)$ to at most $d_+$. On the second half, $w(u-s)\le2^{3/2}w(t-s)$ and the remaining integral is at most $d_-$. Hence
$$
\int_s^t w(t-u)b(u)w(u-s)\,du\le2^{3/2}(d_-+d_+)w(t-s).
$$
For a fixed input ball $J$ and initial time $s$, apply perturbed Duhamel to the output ball $B$. On a bounded interval the supremum of $\|\chi_B U(t,s)\chi_J\|/w(t-s)$ is finite by unitarity. The last inequality bounds the Duhamel term in this supremum by $\theta$ times the supremum. Absorption gives (1) uniformly in the length of the interval. One further Duhamel comparison gives the estimate for general output $D$ using the background $D,B$ bound. Taking adjoints covers reversed time. The main proof then gives (2) for every initial time and scattering on the half-line. Either (3) or (4) suffices for the window exclusion.

If $D$ has amplitude at most $B_*$ and occupies a set of time measure at most $\delta$ in every interval of unit length, then $d_I\le B_*\delta\sum_{k=0}^\infty(1+k)^{-3/2}$. For any fixed finite amplitude the pulse lengths may thus be taken small enough, with no assumption on the total number of pulses. Pulses of a common small positive width with independently chosen smooth shapes from a fixed bounded collection and separated centers can realize this condition while preserving all uniform derivative bounds. If a pulse of fixed height occurs every integer time, choosing its height large makes the unperturbed time-modulus smallness test fail on every long interval for the total drive. Condition (3) can nevertheless hold by making its width sufficiently small. A nonperiodic sequence of shapes provides examples outside periodic driving.

**An explicit high-amplitude example.** Work in the units of the original equation and let $B$ be the unit ball. Choose any nonnegative smooth bump supported in $B$ with maximum 1. Multiply it by smooth positive pulses centered at the even integers, all of the same width $10^{-8}$, each a scaled copy of one fixed smooth bump of maximum 1, with arbitrary heights in $[500,1000]$. This drive has uniform bounds on every derivative, including for a nonperiodic sequence of heights. For the zero background the free kernel and unitarity give
$$
\|\chi_B U_0(u)\chi_B\|\le\min(1,c u^{-3/2}),\qquad c=|B|/(4\pi)^{3/2}=1/(6\sqrt{\pi}).
$$
The resulting constant multiplying $w$ is at most $(1+c^{2/3})^{3/2}<2$. Every interval of unit length contains at most $10^{-8}$ total active time. Since $\|w\|_1=2$ and $\sum_{k\ge0}w(k)\le3$, the left side of (3) is bounded by $24\cdot1000^2\cdot10^{-8}=0.24$. Dividing time into unit intervals on either side also gives $d_\pm\le3\cdot1000\cdot10^{-8}$, and (4) yields $\theta<0.00034$. Thus (1) holds and every $L^2$ state scatters. On an interval containing a complete pulse, the total-drive modulus is at least 500 for every $u\ge1$. Such intervals fail the main slow-modulus condition because its static cutoff constant is at least one. The pulse conclusion covers this explicit case independently of any unknown barrier-dependent static constant. The numbers specify a mathematical example in the units of the original equation. The sufficient thresholds have not been optimized.

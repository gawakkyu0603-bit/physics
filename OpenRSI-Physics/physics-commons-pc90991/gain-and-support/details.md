# Three limiting steps in the original proof

This section uses the notation and equation numbers of [the original manuscript](https://github.com/gawakkyu0603-bit/physics/blob/d5571c1dde9986eeba5da64c314f788208a586c7/OpenRSI-Physics/physics-commons-pc90991/solution.md). The argument here expands steps in that manuscript. The new bounds use its theorem.

## Abel passage in Section 2

The two limiting series after taking out $\sqrt M$ have analytic forms
$$
 C(w)=-[(1+w)^{-1/2}-1+w/2],\qquad
 E(w)=w^2(1-w)^{-5/2}.
$$
For $w=t e^{-2iU}$, $1/2<t<1$, both Taylor series converge absolutely and start at degree two. Every real monomial average therefore vanishes after integration in $s$, by the Legendre identity (3). For the limit use
$|1\pm t e^{-2iU}|^2=(1-t)^2+t|1\pm e^{-2iU}|^2$.
The resulting bounds are constants times $1+|r\cos\theta|^{-1/2}$ and $|\sin U|^{-5/2}$. In the latter bound the only singularities have $b=\sqrt{1-s}$ and the angular distance $v$ to $0$ or $\pi$ small. There $\sin^2 U=b^2+s\sin^2\theta$ is comparable to $b^2+v^2$ and $|ds|=2b\,db$. The radial integral near each corner is bounded by a constant times $\int_0^\epsilon t^{-1/2}\,dt$. This justifies integration before the Abel limit, without assuming absolute summability at the boundary.

## Interior Riemann sums in (13)

On a compact interior interval let $\nu_n=\sqrt n\,\mu_n$ restricted to that interval. Its masses are bounded by (9). In the variable $u$, the two measures $\nu_n$ and $e^{2inu}\nu_n$ have respective weak limits $2c\,du/x$ and $2ch\,du/x$ along the chosen subsequence. Restriction to the interval is valid because the limiting positive measure has no endpoint atom and dominates the limiting variation. Let $\lambda_n$ put mass $1/\sqrt n$ at $|m|/\sqrt n$ for each integer $m$ of the required parity with $|m|\le A\sqrt n$. Then $\lambda_n$ tends weakly to Lebesgue measure on $[0,A]$. The single zero mode for even $n$ contributes at most $1/\sqrt n$.

Multiplying the two cosines in (11) gives $n q_{j,m}q_{k,m}$ equal, up to a uniform $o(1)$, to
$$
 \frac{4x}{\pi}\left(
 \cos(2(j-k)u)+\Re\left\{e^{2inu}i e^{-iy^2x-2i(j+k)u}\right\}
 \right).
$$
Integrate with $\nu_n\otimes\lambda_n$ and include the factor $p(y)$. After moving the fast phase into the second measure in $u$, all test functions are continuous on a fixed rectangle. Weak convergence of the product integrals follows by uniform approximation by finite sums of separated continuous functions, using the bounded total variations. This gives $8c/\pi$ and the integrand of (13). Only after this interior calculation does one use the separate endpoint estimates for the combinations involving $V$.

## Cutoffs at frequency and position

For the angular series cutoff in (7), the multiplier kernel for a smooth extension of $\alpha(t)=a(t)e^t$ has normalized mean one. Its bound by $C_k n(1+n|\theta|)^{-k}$ follows from summing $k$ finite differences, each bounded by $O(n^{-k})$ and supported on $O(n)$ indices. If the regularized distance to the singularity is $D\ge1/n$, integrating the first derivative bound on $|\theta|<D/2$ costs the size majorant times $O(1/(nD))$. On the complement use the majorant ratio $C(1+n|\theta|)^3$ and take $k\ge6$. Its integral against the kernel bound is $O((1+nD)^{4-k})$. For the change from radius $e^{-1/n}$ to one away from the pole, integrating the same derivative over length at most $1/n$ gives the stated error, with $D=|1-z|+1/n$ on the rim when $n|1-z|\ge1$ and $D=\epsilon+|1+z|$ at the center.

For (19), write $\|F\|_X^2=\int(1+\sqrt{\xi_+})|\widehat F(\xi)|^2\,d\xi$. Translation by $a$ in frequency has operator norm at most $(1+\sqrt{|a|})^{1/2}$ by subadditivity. Consequently the error of multiplication by $\psi(x/R)$ is bounded in $X$ by
$$
 (2\pi)^{-1/2}\int|\widehat\psi(t)|
   \left\|\widehat F(\cdot-t/R)-\widehat F\right\|_{L^2(1+\sqrt{\xi_+})}\,dt.
$$
Here $\psi(0)=1$. The integrand tends to zero by density and has a fixed integrable majorant for $R\ge1$. After smoothing, the part $H$ removed near zero satisfies
$\int\sqrt{\xi_+}|\widehat H|^2\le\|H\|_2^{3/2}\|H'\|_2^{1/2}=O(\sqrt\delta)$
by Hölder. The cutoff near zero is taken after fixing the smooth approximation. This order avoids asking for derivative bounds on the original profile.
